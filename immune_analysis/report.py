"""Write the analysis tables and plots to outputs/."""

from math import isfinite

from .analysis import (
    ALPHA, compare_adjusted_frequencies, compare_responses, compare_total_counts, quintazide_note, read_trial_data,
    subject_frequencies, subject_visit_totals,
)
from .correlations import baseline_counts, compare_baseline_ratios, population_associations
from .database import ROOT
from .exploratory import (
    baseline_count_checks, composition_tests, frequency_sensitivity, permutation_checks, total_count_correlations,
    visit_profiles,
)
from .plots import response_boxplots
from .prediction import evaluate_baseline_prediction
from .report_text import baseline_project_details, dataset_audit, render_report
from .timecourse import evaluate_replicate_prediction, subject_visit_panel, visit_consistency, visit_trends

OUTPUT_PATH = ROOT / "outputs"


def report_tables(data, frequencies):
    counts = baseline_counts(data.responses)
    totals = subject_visit_totals(data.responses)
    percentage_profiles = visit_profiles(data.responses, "percentage")
    count_profiles = visit_profiles(data.responses, "count")
    predictions, prediction_contrasts = evaluate_baseline_prediction(count_profiles[0])
    panel = subject_visit_panel(data.responses)
    return {
        "data_audit": dataset_audit(data),
        "sample_summary": data.summary,
        "response_comparison": compare_responses(frequencies),
        "adjusted_frequency_comparison": compare_adjusted_frequencies(data.responses),
        **{f"baseline_{name}": table for name, table in data.baseline.items()},
        "baseline_project_details": baseline_project_details(data.samples),
        "baseline_population_associations": population_associations(counts),
        "baseline_response_ratios": compare_baseline_ratios(counts),
        "total_count_comparison": compare_total_counts(totals),
        "frequency_sensitivity": frequency_sensitivity(percentage_profiles),
        "composition_tests": composition_tests(count_profiles),
        "baseline_count_checks": baseline_count_checks(count_profiles, data.samples, data.summary),
        "total_count_correlations": total_count_correlations(totals),
        "permutation_checks": permutation_checks(percentage_profiles, count_profiles),
        "baseline_prediction": predictions,
        "prediction_contrasts": prediction_contrasts,
        "visit_trends": visit_trends(panel),
        "visit_consistency": visit_consistency(panel),
        "replicate_prediction": evaluate_replicate_prediction(data.responses),
    }


def write_reports(data, output_path=OUTPUT_PATH):
    frequencies = subject_frequencies(data.responses)
    tables = report_tables(data, frequencies)
    report_text = render_report(data, tables)
    output_path.mkdir(parents=True, exist_ok=True)
    for name, table in tables.items():
        table.to_csv(output_path / f"{name}.csv", index=False, lineterminator="\n")
    response_boxplots(frequencies).write_html(
        output_path / "response_boxplots.html", include_plotlyjs=True, auto_open=False, div_id="response-boxplots"
    )
    (output_path / "report.md").write_text(report_text, encoding="utf-8", newline="\n")
    return tables


def main():
    data = read_trial_data(include_samples=True)
    tables = write_reports(data)
    comparisons = tables["response_comparison"]
    total_counts = tables["total_count_comparison"]

    significant = ", ".join(comparisons.loc[comparisons["significant"].fillna(False), "population"])
    print(f"Wrote {len(data.summary):,} frequency rows for {data.summary['sample'].nunique():,} samples.")
    print(f"Significant populations at Holm-adjusted p < {ALPHA:g}: {significant or 'none'}")
    print(f"Baseline samples: {data.baseline['samples_by_project']['samples'].sum():,}.")
    baseline_total = total_counts.iloc[0]
    if isfinite(baseline_total["holm_p_value"]):
        print(
            f"Exploratory adjusted baseline difference (responders minus non-responders) was "
            f"{baseline_total['adjusted_difference']:+,.0f} measured cells "
            f"(Holm-adjusted p = {baseline_total['holm_p_value']:.3g})."
        )
    print(quintazide_note(data.treatments))
    print(f"Reports saved in {OUTPUT_PATH}")


if __name__ == "__main__":
    main()
