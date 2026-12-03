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

The data is loaded from 'cell-count.csv' in the repository root. It is either parsed and stored into PostgreSQL or SQLite, depending on the configuration (`.env` file). The connection uses SSL when `POSTGRES_SSLMODE` is set to `verify-full`, the default, or no SSL verification when it is set to `disable`, which is accepted only for a loopback host. With SSL enabled, `POSTGRES_SSLROOTCERT` can point at a CA bundle file to verify the server's identity.

When `POSTGRES_DB` is missing on the server, `load_data.py` tries to create it before importing the CSV. The configured role needs `CREATEDB` and access to an existing database for this step. The loader uses `postgres` for that connection, or `template1` when `POSTGRES_DB` is `postgres`. Set `POSTGRES_MAINTENANCE_DB` to use a different existing database.

## Outputs

After `make pipeline`, open [the generated report](outputs/report.md): the required analyses, the exploratory checks, and links to every supporting table. [result.md](result.md) is the narrative findings.

| File under `outputs/` | Contents |
| --- | --- |
| `sample_summary.csv` | Sample ID, total count, population, count, and percentage for every sample and population |
| `response_comparison.csv` | Group sizes, median percentages, raw and adjusted p-values, and significance by population |
| `adjusted_frequency_comparison.csv` | Exploratory differences in mean cell-type percentages at baseline and across visits, adjusted for project, age, and sex |
| `response_boxplots.html` | Five interactive boxplots in one standalone file |
| `baseline_samples_by_project.csv` | Number of matching baseline samples per project |
| `baseline_subjects_by_response.csv` | Number of distinct baseline subjects by response |
| `baseline_subjects_by_sex.csv` | Number of distinct baseline subjects by sex |
| `baseline_population_associations.csv` | Pairwise Spearman ρ for counts and percentages, plus log-ratio σ, overall and by response |
| `baseline_response_ratios.csv` | Group medians, rank-biserial effects, and p-values for three baseline immune-cell ratios |
| `total_count_comparison.csv` | Exploratory differences in total measured cells for the three visits and two paired changes, adjusted for project, age, and sex |
| `data_audit.csv`, `baseline_project_details.csv` | Source fingerprint, count cross-check, cohort counts, and response rates by project |
| `frequency_sensitivity.csv`, `composition_tests.csv` | Visit-specific, paired-change, within-project, and joint composition tests |
| `baseline_count_checks.csv`, `total_count_correlations.csv` | Counts by cell type and cohort, plus between-visit correlations |
| `permutation_checks.csv` | Residual permutation results for percentages and baseline counts |
| `baseline_prediction.csv`, `prediction_contrasts.csv` | Held-out project scores, pooled confidence intervals, and paired AUROC differences |

### Repeatability

The exports are reproducible from the same `cell-count.csv`, code, and pinned environment. Input rows are ordered, permutations (50,000 draws) and bootstrap intervals (4,000 draws) use fixed seeds, the standalone HTML uses a fixed div id, and `data_audit.csv` records the input's SHA-256. The dashboard opens the database read-only and computes its tables with the same analysis functions.

The database stores projects, subjects, samples, populations, and cell counts in separate tables. The `sample_summary` view divides each population count by the sample's total across all five populations. Samples whose counts sum to zero retain their count rows with an undefined percentage.

The dashboard has four tabs. **Sample overview** shows one row per sample by default; turn on **One row per cell type** to see and download the five-column summary. **Miraclib response** holds the required rank test, boxplots, and the adjusted percentage comparisons. **Baseline cohort** shows the melanoma PBMC breakdowns by project, response, and sex, plus baseline total-cell counts. **Immune correlations** plots a Spearman ρ or log-ratio σ heatmap for the selected response group.

## Deploying the dashboard

In SQLite mode, the dashboard builds `cell-count.db` from the CSV on first start if the file is missing. In PostgreSQL mode, run `make pipeline` to initialize the schema before starting the dashboard. For a hosted deployment, use `dashboard.py` as the entry point with Python 3.11.

## Troubleshooting

`make pipeline` will not write into a database it did not build. If it reports that the expected tables and view are missing, the name is taken by something else or an earlier run stopped halfway. The message names the object and the command that clears it: `DROP SCHEMA <POSTGRES_SCHEMA> CASCADE` for PostgreSQL, `rm cell-count.db` for SQLite. Run `make pipeline` afterwards.

`make clean` removes `outputs/`, `cell-count.db`, and the `__pycache__` directories, and leaves the source CSV, `.env`, and `.venv` alone.

A fresh checkout needs `cell-count.csv` in the repository root before `make pipeline` will run, since the CSV is not in Git.

## Verification

Run `make test` after `make pipeline`. The suite re-reads `cell-count.csv`, rebuilds databases in temporary directories, and checks the files in `outputs/` against freshly computed results.
