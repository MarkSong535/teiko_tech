"""Build the trial database and open read-only connections to it."""

import csv
import os
import sqlite3
from contextlib import closing, contextmanager
from pathlib import Path
from tempfile import NamedTemporaryFile

ROOT = Path(__file__).resolve().parents[1]
SOURCE_PATH = ROOT / "cell-count.csv"
DATABASE_PATH = ROOT / "cell-count.db"
TABLES = ("projects", "subjects", "samples", "populations", "cell_counts")
APPLICATION_ID = 0x4C42494F  # LBIO, stored in the SQLite database header.
MAX_SQLITE_INTEGER = 2**63 - 1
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


@contextmanager
def read_sqlite(database_path=DATABASE_PATH):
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
            offending = ", ".join(sorted(name for name in expected.keys() | relations.keys()
                                         if expected.get(name) != relations.get(name)))
            raise ValueError(
                f"SQLite database {database_path} does not have the expected tables and view (offending: {offending}). "
                "Move it to a different path before running make pipeline"
            )
        if connection.execute("PRAGMA application_id").fetchone() != (APPLICATION_ID,):
            raise ValueError(
                f"SQLite database {database_path} lacks the Loblaw Bio application marker. "
                "Move it to a different path before running make pipeline"
            )
        if connection.execute("PRAGMA quick_check(1)").fetchone() != ("ok",):
            raise ValueError(f"SQLite database {database_path} failed its integrity check")
        yield connection


def import_rows(connection, source_path):
    """Insert every CSV row, and return the number of samples loaded."""
    projects = set()
    subjects = {}
    samples = 0
    with source_path.open(newline="", encoding="utf-8-sig") as source:
        reader = csv.DictReader(source)
        fields = reader.fieldnames or []
        if len(fields) != len(SOURCE_FIELDS) or set(fields) != SOURCE_FIELDS:
            raise ValueError("Unexpected cell-count CSV columns")

        for row in reader:
            try:
                if None in row or None in row.values():
                    raise ValueError("Expected one value for each CSV column")
                project, subject, sample = (row[key] for key in ("project", "subject", "sample"))
                if not all(value.strip() for value in (project, subject, sample)):
                    raise ValueError("Project, subject, and sample identifiers must be present")
                counts = [int(row[population]) for population in POPULATIONS]
                if any(count < 0 for count in counts) or sum(counts) > MAX_SQLITE_INTEGER:
                    raise ValueError("Cell counts must be nonnegative and the sample total must fit a 64-bit integer")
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
                    ((sample, population, count) for population, count in zip(POPULATIONS, counts)),
                )
                samples += 1
            except (ValueError, OverflowError, sqlite3.IntegrityError) as error:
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
    with connection:
        connection.executescript("BEGIN;\n" + SCHEMA)
        connection.executemany(
            "INSERT INTO populations VALUES (?)",
            ((population,) for population in POPULATIONS),
        )
        if not import_rows(connection, source_path):
            raise ValueError(f"{source_path} has no data rows")
        verify_import(connection)
        connection.execute(f"PRAGMA application_id = {APPLICATION_ID}")


def load_database(source_path=SOURCE_PATH, database_path=DATABASE_PATH):
    """Publish a complete SQLite database in one filesystem operation."""
    source_path = Path(source_path)
    database_path = Path(database_path)
    if not source_path.is_file():
        raise FileNotFoundError(f"{source_path} is missing. Put the source CSV in the repository root")
    with NamedTemporaryFile(dir=database_path.parent, prefix=f".{database_path.name}.", delete=False) as staging:
        staged_path = Path(staging.name)

    try:
        with closing(sqlite3.connect(staged_path)) as connection:
            create_database(connection, source_path)
        for suffix in ("-journal", "-wal", "-shm"):
            sidecar = database_path.with_name(database_path.name + suffix)
            if sidecar.exists() or sidecar.is_symlink():
                raise ValueError(f"Refusing to replace {database_path} while SQLite sidecar {sidecar.name} exists")
        try:
            # A concurrent first import or an unrelated file must not be clobbered.
            os.link(staged_path, database_path)
        except FileExistsError:
            if database_path.is_symlink():
                raise ValueError(f"Refusing to replace the SQLite database symlink {database_path}")
            with read_sqlite(database_path):
                pass
            os.replace(staged_path, database_path)
    finally:
        staged_path.unlink(missing_ok=True)
    return database_path.name
