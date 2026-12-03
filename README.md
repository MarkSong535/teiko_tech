# Loblaw Bio immune cell analysis

Immune cell counts from the Loblaw Bio trial. The pipeline loads `cell-count.csv` into a database, compares relative frequencies between miraclib responders and non-responders in the melanoma PBMC cohort, and writes the tables and plots that the Streamlit dashboard reads.

## Quickstart

Put `cell-count.csv` in the repository root, next to `Makefile`. Git ignores the CSV, so every fresh checkout or Codespace needs its own copy.

The default SQLite setup works without a `.env` file. To use PostgreSQL, copy `.env.example` to `.env`, set `DATABASE_BACKEND=postgres`, and fill in `POSTGRES_HOST`, `POSTGRES_DB`, `POSTGRES_USER`, and `POSTGRES_KEY` before running the pipeline. [PostgreSQL setup](#use-postgresql)

Run these commands from the repository root with `make` and Python 3.11. If `python3` points to another version, use `make setup PYTHON=python3.11` for the first command.

```sh
make setup
make pipeline
make dashboard
```

While the server is running, open the dashboard at [localhost:8501](http://localhost:8501). A different port: `make dashboard PORT=8502`.

`make setup` installs the dependencies into `.venv`, and every other target uses that interpreter. `make pipeline` loads the CSV and writes the reports to `outputs/`; with the default settings it creates `cell-count.db` in the repository root. For the bare commands instead, run `source .venv/bin/activate` first, then `python load_data.py` and `python -m immune_analysis.report`. Run `python load_data.py` without activating and it re-executes into `.venv`.

## Run in GitHub Codespaces

Open the repository in a Codespace and follow the Quickstart, including uploading `cell-count.csv` to the repository root. The dev container provides Python 3.11 and forwards port 8501. Once the server is running, open **Ports → Dashboard (8501) → Open in Browser** to use the URL assigned to your Codespace. [GitHub Codespaces port forwarding](https://docs.github.com/en/codespaces/developing-in-a-codespace/forwarding-ports-in-your-codespace)

## Use PostgreSQL

The data is loaded from 'cell-count.csv' in the repository root. It is either parsed and stored into PostgreSQL or SQLite, depending on the configuration (`.env` file). The connection uses SSL when `POSTGRES_SSLMODE` is set to `verify-full`, or no SSL verification (for development tests) when it is set to `disable`. With SSL enabled, `POSTGRES_SSLROOTCERT` can point at a CA bundle file to verify the server's identity.

When `POSTGRES_DB` is missing on the server, `load_data.py` tries to create it before importing the CSV. The configured role needs `CREATEDB` and access to an existing database for this step. The loader uses `postgres` for that connection, or `template1` when `POSTGRES_DB` is `postgres`. Set `POSTGRES_MAINTENANCE_DB` to use a different existing database.

## Outputs

| File under `outputs/` | Contents |
| --- | --- |
| `sample_summary.csv` | Sample ID, total count, population, count, and percentage for every sample and population |
| `response_comparison.csv` | Group sizes, median percentages, raw and adjusted p-values, and significance by population |
| `response_boxplots.html` | Five interactive boxplots in one standalone file |
| `baseline_samples_by_project.csv` | Number of matching baseline samples per project |
| `baseline_subjects_by_response.csv` | Number of distinct baseline subjects by response |
| `baseline_subjects_by_sex.csv` | Number of distinct baseline subjects by sex |
| `baseline_population_associations.csv` | Pairwise Spearman ρ for counts and percentages, plus log-ratio σ, overall and by response |
| `baseline_response_ratios.csv` | Group medians, rank-biserial effects, and p-values for three baseline immune-cell ratios |

`result.md` also reports covariate-adjusted regressions, joint log-ratio tests, total-count comparisons, and held-out prediction models. Those ran outside this pipeline, so `make pipeline` does not regenerate them. Everything above comes from the pipeline.

The database stores projects, subjects, samples, populations, and cell counts in separate tables. The `sample_summary` view divides each population count by the sample's total across all five populations. Samples whose counts sum to zero retain their count rows with an undefined percentage.

The dashboard's **Sample overview** shows one row per sample by default. Turn on **One row per cell type** to see and download the five-column summary.

## Deploying the dashboard

In SQLite mode, the dashboard builds `cell-count.db` from the CSV on first start if the file is missing. In PostgreSQL mode, run `make pipeline` to initialize the schema before starting the dashboard. For a hosted deployment, use `dashboard.py` as the entry point with Python 3.11.

## Troubleshooting

`make pipeline` will not write into a database it did not build. If it reports that the expected tables and view are missing, the name is taken by something else or an earlier run stopped halfway. The message names the object and the command that clears it: `DROP SCHEMA <POSTGRES_SCHEMA> CASCADE` for PostgreSQL, `rm cell-count.db` for SQLite. Run `make pipeline` afterwards.

`make clean` removes `outputs/`, `cell-count.db`, and the `__pycache__` directories, and leaves the source CSV, `.env`, and `.venv` alone.

A fresh checkout needs `cell-count.csv` in the repository root before `make pipeline` will run, since the CSV is not in Git.

## Verification

Run `make test` after `make pipeline`. The suite re-reads `cell-count.csv`, rebuilds databases in temporary directories, and checks the files in `outputs/` against freshly computed results.
