# Loblaw Bio immune cell analysis

The pipeline loads `cell-count.csv` into SQLite, compares relative frequencies between miraclib responders and non-responders in the melanoma PBMC cohort, and writes analysis tables and plots. The Streamlit dashboard reads the same SQLite database and uses the same analysis functions.

## Quickstart

Put the assignment's `cell-count.csv` in the repository root, next to `Makefile`. Each fresh checkout needs its own copy of this file. The SQLite workflow needs no credentials or `.env` file.

Run these commands from the repository root with `make` and Python 3.11. If `python3` points to another version, use `make setup PYTHON=python3.11` for the first command.

```sh
make setup
make pipeline
make dashboard
```

While the server is running, open the [dashboard on localhost](http://localhost:8501). To use port 8502, run `make dashboard PORT=8502`.

`make setup` installs the pinned dependencies into `.venv`. `make pipeline` builds `cell-count.db` in the repository root and writes the analysis to `outputs/`. The assignment's `python load_data.py` command also builds the database on its own using Python 3.11's standard library. To regenerate the report separately, run `.venv/bin/python -m immune_analysis.report`.

## Run in GitHub Codespaces

Open the repository in a Codespace and follow the Quickstart, including uploading `cell-count.csv` to the repository root. The dev container provides Python 3.11 and forwards port 8501. Once the server is running, open **Ports → Dashboard (8501) → Open in Browser**. Keep the forwarded port private when using trial data. [GitHub Codespaces port forwarding](https://docs.github.com/en/codespaces/developing-in-a-codespace/forwarding-ports-in-your-codespace)

## Optional PostgreSQL mirror

Use the mirror when collaborators need to query the validated trial tables from a shared PostgreSQL database. Provision the database first. For the first import, give the import role permission to create a schema in that database and choose an unused schema name in `POSTGRES_SCHEMA`.

Copy `.env.example` to `.env` and set `POSTGRES_HOST`, `POSTGRES_DB`, `POSTGRES_USER`, and `POSTGRES_KEY`, or supply them through the shell environment. The default `verify-full` setting verifies the server and its hostname. `POSTGRES_SSLROOTCERT` can point to the CA bundle for your server. Local tests can use `POSTGRES_SSLMODE=disable` on a loopback host.

```sh
.venv/bin/python -m pip install -r requirements-postgres.txt
.venv/bin/python -m immune_analysis.postgres
```

The mirror validates the CSV in memory before connecting. It serializes refreshes within the schema and writes the replacement rows using `COPY` in one transaction. The loader, pipeline, and dashboard in the Quickstart always use SQLite.

## Outputs

After `make pipeline`, open the generated report for the required analyses, exploratory checks, and links to supporting tables. [Generated report](outputs/report.md) · [Narrative findings](result.md)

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
| `visit_trends.csv`, `visit_consistency.csv`, `replicate_prediction.csv` | Exploratory changes by visit, within-subject consistency, and held-out project scores for repeated draws |

### Repeatability

The exports are reproducible from the same `cell-count.csv`, code, and pinned environment. Input rows are ordered, permutations (50,000 draws) and bootstrap intervals (4,000 draws) use fixed seeds, the standalone HTML uses a fixed div id, and `data_audit.csv` records the input's SHA-256. The dashboard opens the database read-only and computes its tables with the same analysis functions.

The database stores projects, subjects, samples, populations, and cell counts in separate tables. The `sample_summary` view divides each population count by the sample's total across all five populations. Samples whose counts sum to zero retain their count rows with an undefined percentage.

The first three dashboard tabs follow the assignment. **Sample overview** shows one row per sample by default. Turn on **One row per cell type** for the five-column summary and download. **Miraclib response** contains five boxplots and the subject-level rank tests. **Baseline cohort** presents the melanoma PBMC breakdowns by project, response, and sex. **Response prediction** scores each project held out, including the comparison of one, two, and three draws from the same subject. **Change over visits** follows those subjects across the treatment period. **Immune correlations** plots the baseline relationships between cell types.

## Deploying the dashboard

Build `cell-count.db` with `make pipeline` before launching the dashboard. For a hosted deployment, supply the generated database beside `dashboard.py`, use Python 3.11, and restrict dashboard access to authorized viewers.

## Troubleshooting

The loader checks the SQLite application marker before replacing a file. If a previous version of this project created an unmarked `cell-count.db`, move it to a backup path and run `make pipeline` to build a marked replacement. SQLite readers that have already opened the database keep their original snapshot during a successful rebuild on Codespaces and other Unix systems.

`make clean` removes `outputs/`, `cell-count.db`, and Python bytecode caches. Git excludes local credentials, the virtual environment, the trial CSV, and generated databases and reports. For a source-only submission archive, use `git archive` on the submitted commit.

## Verification

Run `make test` after `make pipeline`. The suite checks the loaded data, rebuild and overwrite behavior, report reproducibility, and dashboard interactions. It uses the assignment CSV for checks against the reported cohort counts.

The primary result uses subject-level Mann-Whitney tests and Holm adjustment. Exploratory adjusted models use statsmodels for least-squares inference with HC3 or subject-clustered standard errors. Exploratory prediction uses scikit-learn's L2-penalized logistic regression and fits the scaler within each training fold. Using library implementations reduces the numerical code the project maintains while keeping the model and validation design explicit.
