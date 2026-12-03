"""Run dashboard.py against the database from make pipeline and check what it renders."""

import base64
import json
import unittest

import numpy as np
from streamlit.testing.v1 import AppTest

from immune_analysis.database import ROOT


def plotted(trace, field):
    """Read a plotly series, which arrives base64-encoded when it holds numpy values."""
    series = trace[field]
    if isinstance(series, dict):
        return np.frombuffer(base64.b64decode(series["bdata"]), dtype=series["dtype"]).tolist()
    return list(series)


class DashboardTests(unittest.TestCase):
    def test_tabs_filters_and_plots(self):
        app = AppTest.from_file(str(ROOT / "dashboard.py"), default_timeout=20).run()
        self.assertFalse(app.exception)
        self.assertEqual([tab.label for tab in app.tabs], [
            "Sample overview", "Miraclib response", "Baseline cohort", "Response prediction", "Change over visits",
            "Immune correlations",
        ])
        overview = app.dataframe[0].value
        self.assertEqual(overview.shape, (10_500, 12))
        self.assertTrue(overview["sample"].is_unique)
        self.assertEqual(overview.columns.tolist(), [
            "sample", "total_count",
            "b_cell_count", "b_cell_percentage",
            "cd8_t_cell_count", "cd8_t_cell_percentage",
            "cd4_t_cell_count", "cd4_t_cell_percentage",
            "nk_cell_count", "nk_cell_percentage",
            "monocyte_count", "monocyte_percentage",
        ])
        chart = app.tabs[1].get("plotly_chart")[0]
        traces = json.loads(chart.proto.spec)["data"]
        self.assertEqual(len(traces), 10)
        self.assertTrue(all(trace["type"] == "box" for trace in traces))
        baseline_tables = {
            ("project", "samples"): ("Baseline samples", {"prj1": 384, "prj3": 272}),
            ("response", "subjects"): ("Subjects by response", {"Responder": 331, "Non-responder": 325}),
            ("sex", "subjects"): ("Subjects by sex", {"Female": 312, "Male": 344}),
        }
        for columns, (label, counts) in baseline_tables.items():
            table = next(table.value for table in app.dataframe if tuple(table.value.columns) == columns)
            self.assertEqual(dict(table.itertuples(index=False, name=None)), counts)
            self.assertTrue(any(item.value == f"**{label}**" for item in app.markdown))
        baseline_chart = json.loads(app.tabs[2].get("plotly_chart")[0].proto.spec)["data"]
        self.assertEqual([trace["name"] for trace in baseline_chart], ["Responder", "Non-responder"])
        self.assertTrue(any("Adjusted difference +3,627 cells" in item.value for item in app.markdown))
        self.assertTrue(any("CD4 T cell (across visits)" in item.value for item in app.markdown))

        app.text_input[0].set_value("sample00000")
        app.multiselect[0].set_value(["b_cell"]).run()
        self.assertFalse(app.exception)
        filtered = app.dataframe[0].value
        self.assertEqual(filtered.columns.tolist(), ["sample", "total_count", "b_cell_count", "b_cell_percentage"])
        self.assertEqual(len(filtered), 1)
        self.assertEqual(
            filtered.iloc[0][["sample", "total_count", "b_cell_count"]].tolist(),
            ["sample00000", 93214, 10908],
        )
        self.assertAlmostEqual(filtered.iloc[0]["b_cell_percentage"], 100 * 10908 / 93214)

        app.toggle(key="overview_by_population").set_value(True).run()
        self.assertFalse(app.exception)
        detail = app.dataframe[0].value
        self.assertEqual(detail.columns.tolist(), ["sample", "total_count", "population", "count", "percentage"])
        self.assertEqual(detail[["sample", "population", "count"]].values.tolist(), [["sample00000", "b_cell", 10908]])

        app.toggle(key="overview_by_population").set_value(False)
        app.text_input[0].set_value("no matching sample").run()
        self.assertFalse(app.exception)
        self.assertTrue(app.dataframe[0].value.empty)

    def test_prediction_and_timecourse_tabs(self):
        app = AppTest.from_file(str(ROOT / "dashboard.py"), default_timeout=20).run()
        self.assertFalse(app.exception)
        metrics = {metric.label: metric.value for metric in app.tabs[3].get("metric")}
        self.assertEqual(metrics["Total count AUROC"], "0.662")
        self.assertEqual(metrics["Age and sex"], "0.529")
        tables = [table.value for table in app.tabs[3].get("arrow_data_frame")]
        self.assertEqual([len(table) for table in tables], [7, 2, 11])
        self.assertAlmostEqual(tables[2].query("predictors == 'Mean of visits 0, 7, and 14'").auroc.iloc[0], 0.758805, places=5)

        traces = json.loads(app.tabs[4].get("plotly_chart")[0].proto.spec)["data"]
        self.assertEqual([trace["name"] for trace in traces], ["Responder", "Non-responder"])
        self.assertEqual([sorted(plotted(trace, "x")) for trace in traces], [[0, 7, 14]] * 2)
        self.assertEqual([len(plotted(trace, "y")) for trace in traces], [3, 3])
        consistency = app.tabs[4].get("arrow_data_frame")[-1].value
        self.assertEqual(len(consistency), 6)
        self.assertTrue(consistency["intraclass_correlation"].eq(0).all())
        total = consistency.loc[consistency["outcome"] == "Total measured cells"].iloc[0]
        self.assertLess(total["subject_sd_upper_95"], total["within_visit_sd"])
        self.assertAlmostEqual(total["subject_sd_upper_95"], 882.47, places=1)

    def test_correlation_filters_and_ratio_table(self):
        app = AppTest.from_file(str(ROOT / "dashboard.py"), default_timeout=20).run()
        self.assertFalse(app.exception)
        chart = app.tabs[-1].get("plotly_chart")[0]
        self.assertEqual(json.loads(chart.proto.spec)["data"][0]["type"], "heatmap")
        ratios = app.dataframe[-1].value
        self.assertEqual(len(ratios), 3)
        self.assertTrue(ratios["holm_p_value"].gt(0.05).all())

        app.selectbox(key="association_measure").select("Spearman ρ of percentages")
        app.selectbox(key="association_response").select("yes").run()
        self.assertFalse(app.exception)
        heatmap = json.loads(app.tabs[-1].get("plotly_chart")[0].proto.spec)["data"][0]
        self.assertEqual(heatmap["zmin"], -1)
        self.assertEqual(heatmap["colorbar"]["title"]["text"], "Spearman ρ")
        self.assertTrue(app.dataframe[-1].value.equals(ratios))
