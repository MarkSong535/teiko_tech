"""Write the analysis tables and plots to outputs/."""

from .analysis import ALPHA, compare_responses, quintazide_note, read_trial_data, subject_frequencies
from .correlations import baseline_counts, compare_baseline_ratios, population_associations
from .database import ROOT
from .plots import response_boxplots

OUTPUT_PATH = ROOT / "outputs"


def main():
    data = read_trial_data()
    frequencies = subject_frequencies(data.responses)
    comparisons = compare_responses(frequencies)

    OUTPUT_PATH.mkdir(exist_ok=True)
    data.summary.to_csv(OUTPUT_PATH / "sample_summary.csv", index=False)
    comparisons.to_csv(OUTPUT_PATH / "response_comparison.csv", index=False)
    response_boxplots(frequencies).write_html(
        OUTPUT_PATH / "response_boxplots.html", include_plotlyjs=True, auto_open=False
    )
    for name, table in data.baseline.items():
        table.to_csv(OUTPUT_PATH / f"baseline_{name}.csv", index=False)
    counts = baseline_counts(data.responses)
    population_associations(counts).to_csv(OUTPUT_PATH / "baseline_population_associations.csv", index=False)
    compare_baseline_ratios(counts).to_csv(OUTPUT_PATH / "baseline_response_ratios.csv", index=False)

    significant = ", ".join(comparisons.loc[comparisons["significant"].fillna(False), "population"])
    print(f"Wrote {len(data.summary):,} frequency rows for {data.summary['sample'].nunique():,} samples.")
    print(f"Significant populations at Holm-adjusted p < {ALPHA:g}: {significant or 'none'}")
    print(f"Baseline samples: {data.baseline['samples_by_project']['samples'].sum():,}.")
    print(quintazide_note(data.treatments))
    print(f"Reports saved in {OUTPUT_PATH}")


if __name__ == "__main__":
    main()
