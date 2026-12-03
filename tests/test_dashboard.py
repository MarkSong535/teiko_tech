"""Run dashboard.py against the database from make pipeline and check what it renders."""

import json
import unittest

from streamlit.testing.v1 import AppTest

from immune_analysis.database import ROOT


class DashboardTests(unittest.TestCase):
    def test_tabs_filters_and_plots(self):
        app = AppTest.from_file(str(ROOT / "dashboard.py"), default_timeout=20).run()
        self.assertFalse(app.exception)
        self.assertEqual([tab.label for tab in app.tabs], [
            "Sample overview", "Miraclib response", "Baseline cohort", "Immune correlations",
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
        chart = app.get("plotly_chart")[0]
        traces = json.loads(chart.proto.spec)["data"]
        self.assertEqual(len(traces), 10)
        self.assertTrue(all(trace["type"] == "box" for trace in traces))
        self.assertFalse(app.metric)
        baseline_tables = {
            ("project", "samples"): ("Baseline samples", {"prj1": 384, "prj3": 272}),
            ("response", "subjects"): ("Subjects by response", {"Responder": 331, "Non-responder": 325}),
            ("sex", "subjects"): ("Subjects by sex", {"Female": 312, "Male": 344}),
        }
        for columns, (label, counts) in baseline_tables.items():
            table = next(table.value for table in app.dataframe if tuple(table.value.columns) == columns)
            self.assertEqual(dict(table.itertuples(index=False, name=None)), counts)
            self.assertTrue(any(item.value == f"**{label}**" for item in app.markdown))
        baseline_chart = json.loads(app.get("plotly_chart")[1].proto.spec)["data"]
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

    def test_correlation_filters_and_ratio_table(self):
        app = AppTest.from_file(str(ROOT / "dashboard.py"), default_timeout=20).run()
        charts = app.get("plotly_chart")
        self.assertEqual(json.loads(charts[2].proto.spec)["data"][0]["type"], "heatmap")
        ratios = app.dataframe[-1].value
        self.assertEqual(len(ratios), 3)
        self.assertTrue(ratios["holm_p_value"].gt(0.05).all())

        app.selectbox[0].select("Spearman ρ of percentages")
        app.selectbox[1].select("yes").run()
        self.assertFalse(app.exception)
        heatmap = json.loads(app.get("plotly_chart")[2].proto.spec)["data"][0]
        self.assertEqual(heatmap["zmin"], -1)
        self.assertEqual(heatmap["colorbar"]["title"]["text"], "Spearman ρ")
        self.assertTrue(app.dataframe[-1].value.equals(ratios))
