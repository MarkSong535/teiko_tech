"""Load cell-count.csv into SQLite or PostgreSQL, whichever .env selects."""

import os
import sys
from importlib.util import find_spec
from pathlib import Path

ROOT = Path(__file__).resolve().parent

if find_spec("psycopg") is None:
    # Dependencies land in .venv. Re-exec there so `python load_data.py` works
    # whether or not the caller activated the virtualenv.
    for interpreter in (ROOT / ".venv" / "bin" / "python", ROOT / ".venv" / "Scripts" / "python.exe"):
        if interpreter.is_file():
            os.execv(str(interpreter), [str(interpreter), *sys.argv])
            break

import psycopg

from immune_analysis.database import load_database


def main():
    try:
        print(f"Loaded {load_database()}")
    except (FileNotFoundError, ValueError, PermissionError) as error:
        # These carry the fix in the message, so skip the traceback.
        print(f"load_data.py: {error}", file=sys.stderr)
        return 1
    except psycopg.OperationalError as error:
        print("load_data.py: could not connect to PostgreSQL. Check the settings in .env", file=sys.stderr)
        print(f"  {error}", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
