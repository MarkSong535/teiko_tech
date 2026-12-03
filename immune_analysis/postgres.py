"""Optionally mirror the validated trial CSV into a dedicated PostgreSQL schema."""

import os
import re
import sqlite3
import sys
from contextlib import closing
from ipaddress import ip_address

import psycopg
from dotenv import dotenv_values
from psycopg import sql

from .database import ROOT, SCHEMA, SOURCE_PATH, TABLES, create_database, verify_import

ENV_PATH = ROOT / ".env"
SCHEMA_MARKER = "Loblaw Bio immune cell analysis v1"


def postgres_settings():
    values = dotenv_values(ENV_PATH, interpolate=False)
    values.update(os.environ)
    required = {"host": "POSTGRES_HOST", "dbname": "POSTGRES_DB", "user": "POSTGRES_USER", "password": "POSTGRES_KEY"}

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
    return schema, connection


def is_loopback(host):
    if host == "localhost":
        return True
    try:
        return ip_address(host).is_loopback
    except ValueError:
        return False


def check_postgres_schema(connection, schema):
    record = connection.execute(
        "SELECT oid, pg_catalog.obj_description(oid, 'pg_namespace') "
        "FROM pg_catalog.pg_namespace WHERE nspname = %s",
        (schema,),
    ).fetchone()
    if record is None:
        return False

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
            "Use a new POSTGRES_SCHEMA or have its administrator inspect the existing schema"
        )
    return True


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


def load_postgres(source_path=SOURCE_PATH):
    # Import through in-memory SQLite first, so a bad row never reaches PostgreSQL.
    schema, options = postgres_settings()
    with closing(sqlite3.connect(":memory:")) as staging:
        create_database(staging, source_path)
        staged = verify_import(staging)
        with psycopg.connect(**options) as connection, connection.cursor() as cursor:
            cursor.execute(
                "SELECT pg_catalog.pg_advisory_xact_lock(pg_catalog.hashtext('teiko.load_database'), pg_catalog.hashtext(%s))",
                (schema,),
            )
            exists = check_postgres_schema(connection, schema)
            schema_name = sql.Identifier(schema)
            if not exists:
                cursor.execute(sql.SQL("CREATE SCHEMA {}").format(schema_name))
                cursor.execute(sql.SQL("COMMENT ON SCHEMA {} IS {}").format(schema_name, sql.Literal(SCHEMA_MARKER)))
            cursor.execute(sql.SQL("SET LOCAL search_path TO {}, pg_temp").format(schema_name))
            if not exists:
                cursor.execute(SCHEMA)
            else:
                clear_postgres_tables(cursor)

            for table in TABLES:
                rows = staging.execute(f"SELECT * FROM {table}")
                columns = sql.SQL(", ").join(sql.Identifier(column[0]) for column in rows.description)
                statement = sql.SQL("COPY {} ({}) FROM STDIN").format(sql.Identifier(table), columns)
                with cursor.copy(statement) as copy:
                    for row in rows:
                        copy.write_row(row)

            loaded = verify_import(cursor)
            if loaded != staged:
                raise ValueError(f"PostgreSQL received {loaded}, staging held {staged}")


def main():
    try:
        load_postgres()
    except (OSError, ValueError, sqlite3.Error) as error:
        print(f"PostgreSQL import: {error}", file=sys.stderr)
        return 1
    except psycopg.Error as error:
        code = f" (SQLSTATE {error.sqlstate})" if error.sqlstate else ""
        print(f"PostgreSQL import failed{code}. Check the configured database, credentials, and schema privileges.",
              file=sys.stderr)
        return 1
    print("Loaded PostgreSQL mirror")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
