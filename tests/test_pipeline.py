"""Check the built database and the published reports against cell-count.csv."""

import csv
import os
import sqlite3
import subprocess
import sys
import unittest
from contextlib import closing
from functools import partial
from importlib.util import find_spec
from pathlib import Path
from shutil import copyfile
from tempfile import TemporaryDirectory
from unittest.mock import patch

import numpy as np
import pandas as pd

from immune_analysis.analysis import (
    ALPHA, VISITS, compare_adjusted_frequencies, compare_responses, compare_total_counts, holm_adjust,
    read_trial_data, subject_frequencies, subject_visit_totals,
)
from immune_analysis.correlations import (
    LOG_RATIO_SD, baseline_counts, compare_baseline_ratios, population_associations,
)
from immune_analysis.database import (
    APPLICATION_ID, POPULATIONS, ROOT, SCHEMA, SOURCE_PATH,
    create_database, load_database, read_sqlite, verify_import,
)
from immune_analysis.report import OUTPUT_PATH, write_reports
from immune_analysis.report_text import dataset_audit
from immune_analysis.timecourse import (
    AVERAGE_ALL, AVERAGE_TWO, INTERACTION_FAMILY, MODEL_TWO, TOTAL_CHANGE_ALL, TREND_FAMILY,
    evaluate_replicate_prediction, subject_visit_panel, visit_consistency, visit_trends,
)


class _FakeResult:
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


@unittest.skipUnless(find_spec("psycopg") and find_spec("dotenv"), "PostgreSQL mirror dependencies are optional")
class PostgresSchemaTests(unittest.TestCase):
    def test_schema_guard_names_the_fix(self):
        from immune_analysis.postgres import SCHEMA_MARKER, check_postgres_schema

        relations = [
            ("projects", "r"), ("subjects", "r"), ("samples", "r"),
            ("populations", "r"), ("cell_counts", "r"), ("sample_summary", "r"),
        ]
        connection = _FakeConnection([_FakeResult(record=(7, SCHEMA_MARKER)), _FakeResult(relations)])

        with self.assertRaises(ValueError) as caught:
            check_postgres_schema(connection, "immune_analysis")
        message = str(caught.exception)
        self.assertIn("offending: sample_summary", message)
        self.assertIn("Use a new POSTGRES_SCHEMA", message)


class PipelineTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.data = read_trial_data(include_samples=True)

    def test_database_covers_every_input_sample(self):
        with SOURCE_PATH.open(newline="") as source:
            input_samples = {row["sample"] for row in csv.DictReader(source)}
        with read_sqlite() as connection:
            stored_samples = {row[0] for row in connection.execute("SELECT sample FROM samples")}
            self.assertEqual(stored_samples, input_samples)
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

    def test_direct_run_uses_sqlite_with_only_standard_library_and_postgres_settings(self):
        with TemporaryDirectory() as directory:
            root = Path(directory)
            copyfile(ROOT / "load_data.py", root / "load_data.py")
            (root / "immune_analysis").mkdir()
            copyfile(ROOT / "immune_analysis" / "database.py", root / "immune_analysis" / "database.py")
            with SOURCE_PATH.open() as source:
                (root / SOURCE_PATH.name).write_text(next(source) + next(source))
            (root / ".env").write_text("DATABASE_BACKEND=postgres\nPOSTGRES_HOST=invalid.example\n")
            env = {**os.environ, "DATABASE_BACKEND": "postgres"}
            loaded = subprocess.run(
                [sys.executable, "-S", "load_data.py"], cwd=root, env=env, capture_output=True, text=True,
            )
            self.assertEqual(loaded.returncode, 0, loaded.stderr)
            self.assertIn("Loaded cell-count.db", loaded.stdout)
            with read_sqlite(root / "cell-count.db") as connection:
                self.assertEqual(verify_import(connection)["samples"], 1)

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
            self.assertIn("Move it to a different path", message)
            self.assertIn("make pipeline", message)

            with self.assertRaisesRegex(FileNotFoundError, "repository root") as caught:
                load_database(root / "absent.csv", root / "fresh.db")
            self.assertIn("absent.csv", str(caught.exception))
            self.assertFalse((root / "fresh.db").exists())

    def test_sqlite_access_requires_an_existing_trial_database(self):
        with TemporaryDirectory() as directory:
            database = Path(directory) / "unrelated.db"
            with self.assertRaises(FileNotFoundError), read_sqlite(database):
                pass
            self.assertFalse(database.exists())

            with closing(sqlite3.connect(database)) as connection:
                connection.execute("CREATE TABLE unrelated (value TEXT)")
            before = database.read_bytes()
            with self.assertRaisesRegex(ValueError, "expected tables"), read_sqlite(database):
                pass
            with self.assertRaisesRegex(ValueError, "expected tables"):
                load_database(SOURCE_PATH, database)
            self.assertEqual(database.read_bytes(), before)

    def test_loader_refuses_unmarked_database_with_the_exact_schema(self):
        with TemporaryDirectory() as directory:
            database = Path(directory) / "lookalike.db"
            with closing(sqlite3.connect(database)) as connection, connection:
                connection.executescript(SCHEMA)
                connection.execute("INSERT INTO projects VALUES ('unrelated')")
            before = database.read_bytes()
            with self.assertRaisesRegex(ValueError, "application marker"):
                load_database(SOURCE_PATH, database)
            self.assertEqual(database.read_bytes(), before)

    def test_reader_keeps_its_snapshot_during_a_rebuild(self):
        with TemporaryDirectory() as directory:
            root = Path(directory)
            database = root / "trial.db"
            source = root / "samples.csv"
            with SOURCE_PATH.open() as original:
                header, first, second = next(original), next(original), next(original)
            source.write_text(header + first)
            load_database(source, database)
            with read_sqlite(database) as previous:
                self.assertEqual(previous.execute("PRAGMA application_id").fetchone(), (APPLICATION_ID,))
                source.write_text(header + first + second)
                load_database(source, database)
                self.assertEqual(verify_import(previous)["samples"], 1)
                with read_sqlite(database) as current:
                    self.assertEqual(verify_import(current)["samples"], 2)

    def test_visit_analyses_reproduce_the_reported_estimates(self):
        panel = subject_visit_panel(self.data.responses)
        self.assertEqual(len(panel), 656 * len(VISITS))
        self.assertFalse(panel.duplicated(["project", "subject", "time_from_treatment_start"]).any())

        trends = visit_trends(panel).set_index(["contrast", "outcome"])
        self.assertEqual(len(trends), 2 * 6)
        cd4 = trends.loc[(TREND_FAMILY, "cd4_t_cell")]
        self.assertAlmostEqual(cd4["slope_per_14_days"], 0.625039, places=5)
        self.assertAlmostEqual(cd4["holm_p_value"], 0.142740, places=5)
        b_cell = trends.loc[(INTERACTION_FAMILY, "b_cell")]
        self.assertAlmostEqual(b_cell["slope_per_14_days"], -0.859407, places=5)
        self.assertAlmostEqual(b_cell["holm_p_value"], 0.101315, places=5)
        self.assertTrue(trends["holm_p_value"].ge(ALPHA).all())

        consistency = visit_consistency(panel).set_index("outcome")
        self.assertTrue(consistency["intraclass_correlation"].eq(0).all())
        total = consistency.loc["total_count"]
        self.assertAlmostEqual(total["subject_sd"], 0.0, places=3)
        self.assertAlmostEqual(total["subject_sd_upper_95"], 882.47, places=1)
        self.assertLess(total["subject_sd_upper_95"], total["within_visit_sd"])
        self.assertAlmostEqual(total["within_visit_sd"], 5971.80, places=1)

        replicates = evaluate_replicate_prediction(self.data.responses)
        pooled = replicates.loc[replicates["held_out_project"].eq("Pooled")].set_index("predictors")
        self.assertAlmostEqual(pooled.loc["Baseline total count", "auroc"], 0.662338, places=5)
        self.assertAlmostEqual(pooled.loc[AVERAGE_ALL, "auroc"], 0.758805, places=5)
        self.assertAlmostEqual(pooled.loc[AVERAGE_ALL, "gain_vs_baseline_auroc"], 0.096468, places=5)
        self.assertGreater(pooled.loc[AVERAGE_ALL, "gain_ci_lower"], 0)
        self.assertAlmostEqual(
            pooled.loc[MODEL_TWO, "auroc"] - pooled.loc[AVERAGE_TWO, "auroc"], 0.0, delta=0.001,
        )
        self.assertLess(pooled.loc[TOTAL_CHANGE_ALL, "auroc"], 0.5)

    def test_response_analysis_uses_one_value_per_subject(self):
        frequencies = subject_frequencies(self.data.responses)
        self.assertEqual(len(frequencies), 5 * (331 + 325))
        results = compare_responses(frequencies)
        self.assertTrue(results["responders"].eq(331).all())
        self.assertTrue(results["nonresponders"].eq(325).all())
        self.assertFalse(results["significant"].any())
        cd4 = results.set_index("population").loc["cd4_t_cell"]
        self.assertAlmostEqual(cd4["holm_p_value"], 0.062111, places=5)

    def test_report_handles_an_empty_response_cohort(self):
        with TemporaryDirectory() as directory, SOURCE_PATH.open(newline="") as source:
            root = Path(directory)
            source_path = root / "input.csv"
            reader = csv.DictReader(source)
            row = next(reader)
            with source_path.open("w", newline="") as fixture:
                writer = csv.DictWriter(fixture, fieldnames=reader.fieldnames)
                writer.writeheader()
                writer.writerow({**row, "sample_type": "whole blood"})

            database = root / "trial.db"
            load_database(source_path, database)
            data = read_trial_data(database, include_samples=True)
            with patch("immune_analysis.report.dataset_audit", partial(dataset_audit, source_path=source_path)):
                tables = write_reports(data, root)
            self.assertEqual(len(tables["sample_summary"]), 5)
            self.assertTrue(tables["response_comparison"]["p_value"].isna().all())
            self.assertTrue(tables["visit_trends"]["slope_per_14_days"].isna().all())
            report = (root / "report.md").read_text(encoding="utf-8")
            self.assertIn("rank tests require usable percentages from both response groups", report)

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
        panel = subject_visit_panel(self.data.responses)
        for name, table in (
            ("visit_trends", visit_trends(panel)),
            ("visit_consistency", visit_consistency(panel)),
            ("replicate_prediction", evaluate_replicate_prediction(self.data.responses)),
        ):
            with self.subTest(table=name):
                pd.testing.assert_frame_equal(pd.read_csv(OUTPUT_PATH / f"{name}.csv"), table, check_dtype=False)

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
            self.assertIn("[Replicate prediction](replicate_prediction.csv)", report)
            for name in ("visit_trends", "visit_consistency", "replicate_prediction"):
                self.assertTrue((destination / f"{name}.csv").is_file())
            for artifact in sorted(destination.iterdir()):
                with self.subTest(file=artifact.name):
                    self.assertEqual(artifact.read_bytes(), (OUTPUT_PATH / artifact.name).read_bytes())
