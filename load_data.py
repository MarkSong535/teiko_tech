"""Load cell-count.csv into the repository's SQLite database."""

import sqlite3
import sys

from immune_analysis.database import load_database


def main():
    try:
        print(f"Loaded {load_database()}")
    except (OSError, ValueError, sqlite3.Error) as error:
        print(f"load_data.py: {error}", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
