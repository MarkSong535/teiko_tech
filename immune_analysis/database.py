"""Build the trial database and open read-only connections to it."""

import csv
import os
import re
import sqlite3
from contextlib import closing, contextmanager
from ipaddress import ip_address
from pathlib import Path
from tempfile import NamedTemporaryFile

import psycopg
from dotenv import dotenv_values
from psycopg import IsolationLevel, sql

ROOT = Path(__file__).resolve().parents[1]
SOURCE_PATH = ROOT / "cell-count.csv"
DATABASE_PATH = ROOT / "cell-count.db"
ENV_PATH = ROOT / ".env"
TABLES = ("projects", "subjects", "samples", "populations", "cell_counts")
SCHEMA_MARKER = "Loblaw Bio immune cell analysis v1"
POPULATIONS = ("b_cell", "cd8_t_cell", "cd4_t_cell", "nk_cell", "monocyte")
SUBJECT_FIELDS = ("condition", "age", "sex", "treatment", "response")
SOURCE_FIELDS = {
    "project", "subject", "sample", "sample_type", "time_from_treatment_start",
    *SUBJECT_FIELDS, *POPULATIONS,
}

SCHEMA = """
CREATE TABLE projects (
    project TEXT PRIMARY KEY NOT NULL
);

CREATE TABLE subjects (
    project TEXT NOT NULL REFERENCES projects(project),
    subject TEXT NOT NULL,
    condition TEXT NOT NULL,
    age BIGINT NOT NULL CHECK (age >= 0),
    sex TEXT NOT NULL,
    treatment TEXT NOT NULL,
    response TEXT CHECK (response IN ('yes', 'no')),
    PRIMARY KEY (project, subject)
);

CREATE TABLE samples (
    sample TEXT PRIMARY KEY NOT NULL,
    project TEXT NOT NULL,
    subject TEXT NOT NULL,
    sample_type TEXT NOT NULL,
    time_from_treatment_start BIGINT NOT NULL,
    FOREIGN KEY (project, subject) REFERENCES subjects(project, subject)
);

CREATE TABLE populations (
    population TEXT PRIMARY KEY NOT NULL
);

CREATE TABLE cell_counts (
    sample TEXT NOT NULL REFERENCES samples(sample),
    population TEXT NOT NULL REFERENCES populations(population),
    count BIGINT NOT NULL CHECK (count >= 0),
    PRIMARY KEY (sample, population)
);

CREATE INDEX samples_by_subject ON samples (project, subject);
CREATE INDEX subjects_by_cohort ON subjects (condition, treatment);

CREATE VIEW sample_summary AS
WITH totals AS (
    SELECT sample, CAST(SUM(count) AS BIGINT) AS total_count
    FROM cell_counts
    GROUP BY sample
)
SELECT c.sample, t.total_count, c.population, c.count,
       CAST(100.0 AS DOUBLE PRECISION) * c.count / NULLIF(t.total_count, 0) AS percentage
FROM cell_counts AS c
JOIN totals AS t USING (sample);
"""


def database_settings():
    values = dotenv_values(ENV_PATH, interpolate=False)
    values.update(os.environ)
    backend = values.get("DATABASE_BACKEND") or "auto"
    if backend not in {"auto", "sqlite", "postgres"}:
        raise ValueError("DATABASE_BACKEND must be auto, sqlite, or postgres")
    if backend == "sqlite":
        return None

    required = {"host": "POSTGRES_HOST", "dbname": "POSTGRES_DB", "user": "POSTGRES_USER", "password": "POSTGRES_KEY"}
    if backend == "auto" and not any(values.get(key) for key in required.values()):
        return None

    missing = [key for key in required.values() if not values.get(key)]
    if missing:
        raise ValueError(f"Missing PostgreSQL settings in .env: {', '.join(missing)}")

    schema = values.get("POSTGRES_SCHEMA") or "immune_analysis"
    if not re.fullmatch(r"[a-z_][a-z0-9_]{0,62}", schema) or schema.startswith("pg_") or schema in {
        "public", "information_schema",
    }:
        raise ValueError("POSTGRES_SCHEMA must be a dedicated schema named with lowercase letters, numbers, or underscores")

    sslmode = values.get("POSTGRES_SSLMODE") or "verify-full"
    tls_disabled_locally = sslmode == "disable" and is_loopback(values["POSTGRES_HOST"])
    if sslmode not in {"require", "verify-ca", "verify-full"} and not tls_disabled_locally:
        raise ValueError("POSTGRES_SSLMODE must require TLS. The disable setting is available for loopback hosts")

    connection = {
        **{parameter: values[key] for parameter, key in required.items()},
        "port": values.get("POSTGRES_PORT") or 5432,
        "sslmode": sslmode,
        "connect_timeout": values.get("POSTGRES_CONNECT_TIMEOUT") or 10,
    }
    if values.get("POSTGRES_SSLROOTCERT"):
        connection["sslrootcert"] = values["POSTGRES_SSLROOTCERT"]
    elif sslmode == "verify-full":
        connection["sslrootcert"] = "system"
    maintenance_db = values.get("POSTGRES_MAINTENANCE_DB") or (
        "template1" if connection["dbname"] == "postgres" else "postgres"
    )
    return schema, connection, maintenance_db


def is_loopback(host):
    if host == "localhost":
        return True
    try:
        return ip_address(host).is_loopback
    except ValueError:
        return False


def check_postgres_schema(connection, schema, *, allow_missing=False):
    record = connection.execute(
        "SELECT oid, pg_catalog.obj_description(oid, 'pg_namespace') "
        "FROM pg_catalog.pg_namespace WHERE nspname = %s",
        (schema,),
    ).fetchone()
    if record is None:
        if allow_missing:
            return False
        raise FileNotFoundError(f"PostgreSQL schema {schema} is missing. Run make pipeline to initialize it")

    schema_oid, marker = record
    if marker != SCHEMA_MARKER:
        raise ValueError(f"PostgreSQL schema {schema} is not managed by this project. Set POSTGRES_SCHEMA to a different name")
    relations = dict(connection.execute(
        "SELECT relname, relkind FROM pg_catalog.pg_class WHERE relnamespace = %s AND relname = ANY(%s)",
        (schema_oid, [*TABLES, "sample_summary"]),
    ))
    expected = {**dict.fromkeys(TABLES, "r"), "sample_summary": "v"}
    if relations != expected:
        offending = ", ".join(sorted(name for name, kind in expected.items() if relations.get(name) != kind))
        raise ValueError(
            f"PostgreSQL schema {schema} does not have the expected tables and view (offending: {offending}). "
            f"Run DROP SCHEMA {schema} CASCADE, then make pipeline"
        )
    return True


def select_postgres_schema(connection, schema):
    connection.execute(sql.SQL("SET LOCAL search_path TO {}, pg_temp").format(sql.Identifier(schema)))


@contextmanager
def read_sqlite(database_path):
    database_path = Path(database_path)
    if not database_path.is_file():
        raise FileNotFoundError(f"SQLite database {database_path} is missing. Run make pipeline to initialize it")
    uri = database_path.resolve().as_uri() + "?mode=ro"
    with closing(sqlite3.connect(uri, uri=True)) as connection:
        connection.execute("PRAGMA trusted_schema = OFF")
        connection.execute("BEGIN")
        relations = dict(connection.execute(
            "SELECT name, type FROM sqlite_schema WHERE type IN ('table', 'view', 'trigger') "
            "AND name NOT GLOB 'sqlite_*'"
        ))
        expected = {**dict.fromkeys(TABLES, "table"), "sample_summary": "view"}
        if relations != expected:
            offending = ", ".join(sorted(name for name, kind in expected.items() if relations.get(name) != kind))
            raise ValueError(
                f"SQLite database {database_path} does not have the expected tables and view (offending: {offending}). "
                f"Delete that file, then run make pipeline"
            )
        if connection.execute("PRAGMA quick_check(1)").fetchone() != ("ok",):
            raise ValueError(f"SQLite database {database_path} failed its integrity check")
        yield connection


@contextmanager
def read_database(database_path=None):
    """Yield a read-only connection and the placeholder this backend uses."""
    settings = database_settings() if database_path is None else None
    if settings:
        schema, options, _ = settings
        with psycopg.connect(**options) as connection:
            connection.isolation_level = IsolationLevel.REPEATABLE_READ
            connection.read_only = True
            check_postgres_schema(connection, schema)
            select_postgres_schema(connection, schema)
            yield connection, "%s"
        return

    with read_sqlite(database_path or DATABASE_PATH) as connection:
        yield connection, "?"


def import_rows(connection, source_path):
    """Insert every CSV row, and return the number of samples loaded."""
    projects = set()
    subjects = {}
    samples = 0
    with source_path.open(newline="", encoding="utf-8-sig") as source:
        reader = csv.DictReader(source)
        if not reader.fieldnames or set(reader.fieldnames) != SOURCE_FIELDS:
            raise ValueError("Unexpected cell-count CSV columns")

        for row in reader:
            try:
                project, subject, sample = (row[key] for key in ("project", "subject", "sample"))
                subject_key = (project, subject)
                metadata = (
                    row["condition"], int(row["age"]), row["sex"],
                    row["treatment"], row["response"] or None,
                )
                if project not in projects:
                    connection.execute("INSERT INTO projects VALUES (?)", (project,))
                    projects.add(project)
                if subject_key not in subjects:
                    connection.execute(
                        "INSERT INTO subjects VALUES (?, ?, ?, ?, ?, ?, ?)",
                        (*subject_key, *metadata),
                    )
                    subjects[subject_key] = metadata
                elif subjects[subject_key] != metadata:
                    raise ValueError(f"Inconsistent metadata for subject {project}/{subject}")

                connection.execute(
                    "INSERT INTO samples VALUES (?, ?, ?, ?, ?)",
                    (sample, project, subject, row["sample_type"], int(row["time_from_treatment_start"])),
                )
                connection.executemany(
                    "INSERT INTO cell_counts VALUES (?, ?, ?)",
                    ((sample, population, int(row[population])) for population in POPULATIONS),
                )
                samples += 1
            except (ValueError, TypeError, sqlite3.IntegrityError) as error:
                raise ValueError(f"CSV line {reader.line_num}: {error}") from error
    return samples


def verify_import(connection):
    """Fail unless the loaded tables hang together, and return their row counts.

    The primary key rules out duplicate populations within a sample, and the foreign
    keys rule out unknown samples and populations, so samples times populations is
    enough to prove no sample is short a count.
    """
    counts = {table: connection.execute(f"SELECT COUNT(*) FROM {table}").fetchone()[0] for table in TABLES}
    if counts["populations"] != len(POPULATIONS):
        raise ValueError(f"Expected {len(POPULATIONS)} populations, loaded {counts['populations']}")
    expected = counts["samples"] * len(POPULATIONS)
    if counts["cell_counts"] != expected:
        raise ValueError(
            f"Loaded {counts['cell_counts']} cell counts for {counts['samples']} samples, expected {expected}"
        )
    return counts


def create_database(connection, source_path):
    """Create the schema, load the CSV, and commit.

    The commit belongs here: a load that raises leaves nothing readable behind,
    and a caller that forgets to commit still gets a complete database.
    """
    source_path = Path(source_path)
    connection.execute("PRAGMA foreign_keys = ON")
    connection.executescript(SCHEMA)
    connection.executemany(
        "INSERT INTO populations VALUES (?)",
        ((population,) for population in POPULATIONS),
    )
    if not import_rows(connection, source_path):
        raise ValueError(f"{source_path} has no data rows")
    verify_import(connection)
    connection.commit()


def clear_postgres_tables(cursor):
    tables = sql.SQL(", ").join(map(sql.Identifier, TABLES))
    cursor.execute(sql.SQL("LOCK TABLE {} IN SHARE ROW EXCLUSIVE MODE").format(tables))
    cursor.execute(
        """
        WITH managed AS (
            SELECT oid FROM pg_catalog.pg_class
            WHERE relnamespace = pg_catalog.current_schema()::regnamespace AND relname = ANY(%s)
        )
        SELECT EXISTS (
            SELECT FROM pg_catalog.pg_constraint
            WHERE contype = 'f' AND confrelid IN (SELECT oid FROM managed)
              AND conrelid NOT IN (SELECT oid FROM managed)
        ) OR EXISTS (
            SELECT FROM pg_catalog.pg_trigger
            WHERE tgrelid IN (SELECT oid FROM managed) AND NOT tgisinternal
        )
        """,
        (list(TABLES),),
    )
    if cursor.fetchone()[0]:
        raise ValueError("PostgreSQL refresh requires tables without external foreign keys or custom triggers")
    for table in reversed(TABLES):
        cursor.execute(sql.SQL("DELETE FROM {}").format(sql.Identifier(table)))


def postgres_database_exists(connection, name):
    return connection.execute(
        "SELECT EXISTS (SELECT FROM pg_catalog.pg_database WHERE datname::text = %s)",
        (name,),
    ).fetchone()[0]


def create_postgres_database(connection, name):
    if postgres_database_exists(connection, name):
        return
    fits_identifier = connection.execute(
        "SELECT pg_catalog.octet_length(%s::text) <= "
        "pg_catalog.current_setting('max_identifier_length')::int",
        (name,),
    ).fetchone()[0]
    if not fits_identifier:
        raise ValueError("POSTGRES_DB exceeds the server's maximum identifier length")
    try:
        connection.execute(sql.SQL("CREATE DATABASE {}").format(sql.Identifier(name)))
    except (psycopg.errors.DuplicateDatabase, psycopg.errors.UniqueViolation):
        if not postgres_database_exists(connection, name):
            raise
    except psycopg.errors.InsufficientPrivilege as error:
        raise PermissionError(
            f"PostgreSQL database {name!r} is missing. The configured role needs CREATEDB, "
            "or an administrator must create the database first."
        ) from error


def connect_postgres_for_import(options, maintenance_db):
    try:
        return psycopg.connect(**options)
    except psycopg.OperationalError as connection_error:
        name = options["dbname"]
        if maintenance_db == name:
            raise
        try:
            maintenance = psycopg.connect(**{**options, "dbname": maintenance_db}, autocommit=True)
        except psycopg.OperationalError:
            raise connection_error from None

        with maintenance:
            create_postgres_database(maintenance, name)
    return psycopg.connect(**options)


def load_postgres(source_path, settings):
    # Import through in-memory SQLite first, so a bad row never reaches PostgreSQL.
    schema, options, maintenance_db = settings
    with closing(sqlite3.connect(":memory:")) as staging:
        create_database(staging, source_path)
        staged = verify_import(staging)
        with connect_postgres_for_import(options, maintenance_db) as connection, connection.cursor() as cursor:
            cursor.execute(
                "SELECT pg_catalog.pg_advisory_xact_lock(pg_catalog.hashtext('teiko.load_database'), pg_catalog.hashtext(%s))",
                (schema,),
            )
            exists = check_postgres_schema(connection, schema, allow_missing=True)
            schema_name = sql.Identifier(schema)
            if not exists:
                cursor.execute(sql.SQL("CREATE SCHEMA {}").format(schema_name))
                cursor.execute(sql.SQL("COMMENT ON SCHEMA {} IS {}").format(schema_name, sql.Literal(SCHEMA_MARKER)))
            select_postgres_schema(connection, schema)
            if not exists:
                cursor.execute(SCHEMA)
            else:
                clear_postgres_tables(cursor)

            for table in TABLES:
                with cursor.copy(sql.SQL("COPY {} FROM STDIN").format(sql.Identifier(table))) as copy:
                    for row in staging.execute(f"SELECT * FROM {table}"):
                        copy.write_row(row)

            # COPY writes positionally, so check the counts before the transaction commits.
            loaded = verify_import(cursor)
            if loaded != staged:
                raise ValueError(f"PostgreSQL received {loaded}, staging held {staged}")


def load_database(source_path=SOURCE_PATH, database_path=None):
    """Rebuild the database in place. A failed import leaves the previous one untouched."""
    source_path = Path(source_path)
    database_path = Path(database_path) if database_path else None
    if not source_path.is_file():
        raise FileNotFoundError(f"{source_path} is missing. Put the source CSV in the repository root")
    settings = database_settings() if database_path is None else None
    if settings:
        load_postgres(source_path, settings)
        return "PostgreSQL"

    database_path = database_path or DATABASE_PATH
    if database_path.is_symlink():
        raise ValueError(f"Refusing to replace the SQLite database symlink {database_path}")
    if database_path.exists():
        with read_sqlite(database_path):
            pass
    with NamedTemporaryFile(dir=database_path.parent, prefix=f".{database_path.name}.", delete=False) as staging:
        staged_path = Path(staging.name)

    try:
        with closing(sqlite3.connect(staged_path)) as connection, connection:
            create_database(connection, source_path)
        os.replace(staged_path, database_path)
    finally:
        staged_path.unlink(missing_ok=True)
    return database_path.name
