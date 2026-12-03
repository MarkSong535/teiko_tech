"""Check the built database and the published reports against cell-count.csv."""

import csv
import os
import sqlite3
import subprocess
import unittest
from contextlib import closing
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest.mock import MagicMock, Mock, call, patch

import numpy as np
import pandas as pd
import psycopg

from immune_analysis.analysis import (
    compare_adjusted_frequencies, compare_responses, compare_total_counts, holm_adjust, read_trial_data,
    subject_frequencies, subject_visit_totals,
)
from immune_analysis.correlations import (
    LOG_RATIO_SD, baseline_counts, compare_baseline_ratios, population_associations,
)
from immune_analysis.database import (
    POPULATIONS, ROOT, SCHEMA_MARKER, SOURCE_PATH, check_postgres_schema, connect_postgres_for_import,
    create_database, load_database, read_database, read_sqlite, verify_import,
)
from immune_analysis.report import OUTPUT_PATH, write_reports


class _FakeResult:
    """Stand in for a psycopg cursor result, without the keys attribute Mock adds."""

    def __init__(self, rows=(), record=None):
        self.rows, self.record = rows, record

    def fetchone(self):
        return self.record

    def __iter__(self):
        return iter(self.rows)


class _FakeConnection:
    def __init__(self, results):
        self.results = list(results)

    def execute(self, statement, params=None):
        return self.results.pop(0)


class PostgresProvisioningTests(unittest.TestCase):
    @patch("immune_analysis.database.psycopg.connect")
    def test_loader_creates_only_missing_database(self, connect):
        options = {"dbname": 'trial"data', "host": "localhost"}
        for exists in (False, True):
            with self.subTest(exists=exists):
                connect.reset_mock()
                maintenance = MagicMock()
                target = Mock()
                maintenance.execute.return_value.fetchone.side_effect = [(exists,), (True,)]
                connect.side_effect = [psycopg.OperationalError(), maintenance, target]

                self.assertIs(connect_postgres_for_import(options, "postgres"), target)
                self.assertEqual(connect.call_args_list, [
                    call(**options), call(dbname="postgres", host="localhost", autocommit=True), call(**options),
                ])
                self.assertEqual(maintenance.execute.call_count, 1 if exists else 3)
                if not exists:
                    statement = maintenance.execute.call_args.args[0]
                    self.assertEqual(statement.as_string(), 'CREATE DATABASE "trial""data"')

    def test_schema_guard_names_the_fix(self):
        relations = [
            ("projects", "r"), ("subjects", "r"), ("samples", "r"),
            ("populations", "r"), ("cell_counts", "r"), ("sample_summary", "r"),
        ]
        connection = _FakeConnection([_FakeResult(record=(7, SCHEMA_MARKER)), _FakeResult(relations)])

        with self.assertRaises(ValueError) as caught:
            check_postgres_schema(connection, "immune_analysis")
        message = str(caught.exception)
        self.assertIn("offending: sample_summary", message)
        self.assertIn("DROP SCHEMA immune_analysis CASCADE", message)


class PipelineTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.data = read_trial_data(include_samples=True)

    def test_database_covers_every_input_sample(self):
        with SOURCE_PATH.open(newline="") as source:
            input_samples = {row["sample"] for row in csv.DictReader(source)}
        with read_database() as (connection, placeholder):
            stored_samples = {row[0] for row in connection.execute("SELECT sample FROM samples")}
            self.assertEqual(stored_samples, input_samples)
            if placeholder == "?":
                self.assertEqual(connection.execute("PRAGMA foreign_key_check").fetchall(), [])

        self.assertEqual(set(self.data.summary.columns), {"sample", "total_count", "population", "count", "percentage"})
        self.assertEqual(len(self.data.summary), 5 * len(input_samples))
        for _, sample in self.data.summary.groupby("sample"):
            self.assertEqual(set(sample["population"]), set(POPULATIONS))
            self.assertTrue(sample["total_count"].eq(sample["count"].sum()).all())
        np.testing.assert_allclose(self.data.summary.groupby("sample")["percentage"].sum(), 100)

    def test_create_database_commits_its_own_work(self):
        with TemporaryDirectory() as directory:
            root = Path(directory)
            database = root / "trial.db"
            with closing(sqlite3.connect(database)) as connection:
                create_database(connection, SOURCE_PATH)   # the caller never commits

            expected = {
                "projects": 3, "subjects": 3_500, "samples": 10_500,
                "populations": 5, "cell_counts": 52_500,
            }
            with read_sqlite(database) as connection:
                self.assertEqual(verify_import(connection), expected)

            with closing(sqlite3.connect(database)) as connection:
                connection.execute("DELETE FROM cell_counts WHERE population = 'nk_cell'")
                with self.assertRaisesRegex(ValueError, "expected 52500"):
                    verify_import(connection)

    def test_direct_run_works_without_activating_the_virtualenv(self):
        # The task wording is `python load_data.py`, no arguments and no -m, so an
        # interpreter that never saw requirements.txt still has to load the data.
        for interpreter in ("python3", "python"):
            probe = subprocess.run([interpreter, "-c", "import psycopg"], capture_output=True)
            if probe.returncode:
                break
        else:
            self.skipTest("every interpreter on PATH already has the dependencies")

        env = {**os.environ, "DATABASE_BACKEND": "sqlite"}
        loaded = subprocess.run([interpreter, "load_data.py"], cwd=ROOT, env=env, capture_output=True, text=True)
        self.assertEqual(loaded.returncode, 0, loaded.stderr)
        self.assertIn("Loaded cell-count.db", loaded.stdout)

    def test_loader_rejects_a_header_only_csv(self):
        with TemporaryDirectory() as directory:
            root = Path(directory)
            empty = root / "empty.csv"
            empty.write_text(f"{SOURCE_PATH.read_text().splitlines()[0]}\n")
            with self.assertRaisesRegex(ValueError, "no data rows"):
                load_database(empty, root / "empty.db")
            self.assertFalse((root / "empty.db").exists())

    def test_failed_import_preserves_database(self):
        with TemporaryDirectory() as directory:
            root = Path(directory)
            database = root / "trial.db"
            load_database(SOURCE_PATH, database)
            before = database.read_bytes()

            invalid_csv = root / "invalid.csv"
            header, first, *_ = SOURCE_PATH.read_text().splitlines()
            invalid_csv.write_text(f"{header}\n{first}\n{first}\n")
            with self.assertRaisesRegex(ValueError, "CSV line 3"):
                load_database(invalid_csv, database)
            self.assertEqual(database.read_bytes(), before)

    def test_guards_explain_how_to_recover(self):
        with TemporaryDirectory() as directory:
            root = Path(directory)
            foreign = root / "foreign.db"
            with closing(sqlite3.connect(foreign)) as connection:
                connection.execute("CREATE TABLE sample_summary (value TEXT)")
            with self.assertRaisesRegex(ValueError, "expected tables") as caught:
                load_database(SOURCE_PATH, foreign)
            message = str(caught.exception)
            self.assertIn("offending: cell_counts", message)
            self.assertIn("Delete that file", message)
            self.assertIn("make pipeline", message)

            with self.assertRaisesRegex(FileNotFoundError, "repository root") as caught:
                load_database(root / "absent.csv", root / "fresh.db")
            self.assertIn("absent.csv", str(caught.exception))
            self.assertFalse((root / "fresh.db").exists())

    def test_sqlite_access_requires_an_existing_trial_database(self):
        with TemporaryDirectory() as directory:
            database = Path(directory) / "unrelated.db"
            with self.assertRaises(FileNotFoundError), read_database(database):
                pass
            self.assertFalse(database.exists())

            with closing(sqlite3.connect(database)) as connection:
                connection.execute("CREATE TABLE unrelated (value TEXT)")
            before = database.read_bytes()
            with self.assertRaisesRegex(ValueError, "expected tables"), read_database(database):
                pass
            with self.assertRaisesRegex(ValueError, "expected tables"):
                load_database(SOURCE_PATH, database)
            self.assertEqual(database.read_bytes(), before)

    def test_response_analysis_uses_one_value_per_subject(self):
        frequencies = subject_frequencies(self.data.responses)
        self.assertEqual(len(frequencies), 5 * (331 + 325))
        results = compare_responses(frequencies)
        self.assertTrue(results["responders"].eq(331).all())
        self.assertTrue(results["nonresponders"].eq(325).all())
        self.assertFalse(results["significant"].any())
        cd4 = results.set_index("population").loc["cd4_t_cell"]
        self.assertAlmostEqual(cd4["holm_p_value"], 0.062111, places=5)

    def test_holm_correction_preserves_order_and_caps_at_one(self):
        np.testing.assert_allclose(holm_adjust([0.03, 0.01, 0.95, 0.02]), [0.06, 0.04, 0.95, 0.06])
        np.testing.assert_allclose(holm_adjust([0.60, 0.70]), [1.0, 1.0])

    def test_adjusted_frequencies_distinguish_baseline_from_averaged_visits(self):
        adjusted = compare_adjusted_frequencies(self.data.responses)
        self.assertEqual(len(adjusted), 10)
        self.assertTrue(adjusted["responders"].eq(331).all())
        self.assertTrue(adjusted["nonresponders"].eq(325).all())
        significant = adjusted.loc[adjusted["holm_p_value"].lt(0.05)]
        self.assertEqual(significant[["time_window", "population"]].values.tolist(), [["Across visits", "cd4_t_cell"]])
        cd4 = significant.iloc[0]
        self.assertAlmostEqual(cd4["adjusted_difference"], 0.65399, places=5)
        self.assertAlmostEqual(cd4["holm_p_value"], 0.03560, places=5)

    def test_baseline_breakdown(self):
        expected = {
            "samples_by_project": {"prj1": 384, "prj3": 272},
            "subjects_by_response": {"yes": 331, "no": 325},
            "subjects_by_sex": {"M": 344, "F": 312},
        }
        for table, counts in expected.items():
            with self.subTest(table=table):
                rows = self.data.baseline[table].itertuples(index=False, name=None)
                self.assertEqual(dict(rows), counts)
        self.assertNotIn("quintazide", self.data.treatments)

    def test_baseline_relationships_use_subject_counts_and_omit_undefined_ratios(self):
        counts = baseline_counts(self.data.responses)
        self.assertEqual(counts.shape, (656, 5))
        self.assertTrue(counts.index.is_unique)
        associations = population_associations(counts)
        self.assertEqual(len(associations), 90)
        pair = associations.query(
            "response == 'all' and population_1 == 'cd8_t_cell' and population_2 == 'cd4_t_cell' "
            "and metric == @LOG_RATIO_SD"
        ).iloc[0]
        self.assertAlmostEqual(pair["value"], 0.3067, places=4)
        self.assertEqual(pair["subjects"], 656)

        ratios = compare_baseline_ratios(counts)
        self.assertAlmostEqual(ratios.iloc[0]["responder_median"], 1.227863, places=5)
        self.assertTrue(ratios["holm_p_value"].gt(0.05).all())
        zero_denominator = counts.assign(cd8_t_cell=0)
        self.assertTrue(compare_baseline_ratios(zero_denominator).iloc[:2]["holm_p_value"].isna().all())

    def test_total_count_comparisons_reproduce_the_reported_effects(self):
        totals = subject_visit_totals(self.data.responses)
        self.assertEqual(totals.shape, (656, 3))
        self.assertTrue(totals.index.is_unique)
        comparisons = compare_total_counts(totals)
        baseline = comparisons.iloc[0]
        self.assertEqual((baseline["responders"], baseline["nonresponders"]), (331, 325))
        np.testing.assert_allclose(
            baseline[["adjusted_difference", "ci_lower", "ci_upper"]].to_numpy(dtype=float),
            [3626.65, 2700.76, 4552.54], atol=0.01,
        )
        self.assertAlmostEqual(baseline["holm_p_value"] / 2.7e-13, 1, places=3)
        self.assertTrue(comparisons.iloc[3:]["holm_p_value"].eq(1).all())

        totals[7] = np.nan
        missing_visit = compare_total_counts(totals)
        self.assertTrue(missing_visit.loc[[1, 3], "holm_p_value"].isna().all())

    def test_report_exports(self):
        summary = pd.read_csv(OUTPUT_PATH / "sample_summary.csv")
        pd.testing.assert_frame_equal(summary, self.data.summary)
        frequencies = subject_frequencies(self.data.responses)
        comparisons = pd.read_csv(OUTPUT_PATH / "response_comparison.csv")
        pd.testing.assert_frame_equal(comparisons, compare_responses(frequencies), check_dtype=False)
        pd.testing.assert_frame_equal(
            pd.read_csv(OUTPUT_PATH / "adjusted_frequency_comparison.csv"), compare_adjusted_frequencies(self.data.responses),
        )
        html = (OUTPUT_PATH / "response_boxplots.html").read_text()
        self.assertIn("Plotly.newPlot", html)
        for name, table in self.data.baseline.items():
            pd.testing.assert_frame_equal(pd.read_csv(OUTPUT_PATH / f"baseline_{name}.csv"), table)
        counts = baseline_counts(self.data.responses)
        pd.testing.assert_frame_equal(
            pd.read_csv(OUTPUT_PATH / "baseline_population_associations.csv", keep_default_na=False),
            population_associations(counts),
        )
        pd.testing.assert_frame_equal(
            pd.read_csv(OUTPUT_PATH / "baseline_response_ratios.csv"), compare_baseline_ratios(counts),
        )
        pd.testing.assert_frame_equal(
            pd.read_csv(OUTPUT_PATH / "total_count_comparison.csv"),
            compare_total_counts(subject_visit_totals(self.data.responses)),
        )

    def test_full_report_rerun_matches_existing_exports(self):
        with TemporaryDirectory() as directory:
            destination = Path(directory)
            tables = write_reports(self.data, destination)
            self.assertTrue(tables["data_audit"].iloc[0]["counts_match_source"])
            self.assertAlmostEqual(tables["composition_tests"].iloc[0]["p_value"], 0.631494, places=5)
            total = tables["baseline_prediction"].query("predictors == 'Total count' and held_out_project == 'Pooled'")
            self.assertAlmostEqual(total.iloc[0]["auroc"], 0.662338, places=5)
            self.assertEqual(len(tables["permutation_checks"]), 16)
            report = (destination / "report.md").read_text(encoding="utf-8")
            self.assertIn("**No cell type** met the Holm-adjusted threshold", report)
            self.assertIn("[Prediction results by project](baseline_prediction.csv)", report)
            for artifact in sorted(destination.iterdir()):
                with self.subTest(file=artifact.name):
                    self.assertEqual(artifact.read_bytes(), (OUTPUT_PATH / artifact.name).read_bytes())
