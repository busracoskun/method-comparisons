"""Draw the manuscript figures from the saved results in results/.

Run from the repository root. Without arguments, every figure that the saved results support is
drawn; --figure 6 or --figure s4 draws a single figure (repeat --figure for several).

The UMAP figures (5, 8, S5, S8, S9) plot patient-level coordinates, which are not shared. They
are drawn only when --coordinate-archive points to the authorized private archive. Figures are
written as PNG and PDF to build/figures/ by default; the copies in figures/ are never overwritten.
"""

import argparse
from functools import partial
from pathlib import Path

import aggregate
import embeddings
from observed_figures import clinical_data, clinical_figure, clinical_limits

# Folders holding the saved results that the figures are drawn from
ROOT = Path(__file__).resolve().parents[2]
OBSERVED = ROOT / "results/observed_data"
RECOVERY = ROOT / "results/semi_synthetic"
DIAGNOSTICS = ROOT / "results/diagnostics"

# What each main and supplementary figure shows. Files are named by number only: fig2 to fig9
# for the main figures and supp2 to supp10 for the supplementary figures (PNG and PDF).
MAIN = {
    "2": "observed_modality_missingness",
    "3": "adni_clinical_alignment", "4": "tcga_clinical_alignment", "5": "observed_umap",
    "6": "adni_semi_synthetic_recovery", "7": "tcga_semi_synthetic_recovery",
    "8": "semi_synthetic_umap", "9": "observed_runtime"
}
SUPPLEMENTARY = {
    "s2": "adjusted_rand_index", "s3": "fitting_reliability", "s4": "semi_synthetic_runtime",
    "s5": "observed_umap", "s6": "feature_recovery", "s7": "patient_feature_recovery",
    "s8": "adni_recovery_umap", "s9": "tcga_recovery_umap", "s10": "intnmf_sensitivity",
}

# UMAP figures, which need the private patient-level coordinate archive
PRIVATE = {
    "5": embeddings.observed, "8": embeddings.recovery,
    "s5": partial(embeddings.observed, supplemental=True),
    "s8": partial(embeddings.recovery, dataset="ADNI"),
    "s9": partial(embeddings.recovery, dataset="TCGA"),
}

# Figures drawn directly from one aggregate table
AGGREGATE = {
    "s3": (DIAGNOSTICS / "fitting_reliability_plotted_values.csv", aggregate.reliability),
    "s4": (DIAGNOSTICS / "semisynthetic_runtime_summary.csv", aggregate.runtime),
    "s6": (RECOVERY / "feature_recovery_plotted_values.csv", aggregate.feature),
    "s7": (RECOVERY / "patient_feature_recovery_plotted_values.csv", aggregate.patient_feature),
    "s10": (RECOVERY / "intnmf_recovery_plotted_values.csv", aggregate.sensitivity),
    "9": (DIAGNOSTICS / "observed_runtime_summary.csv", partial(aggregate.runtime, observed=True)),
}


def render(number, output, archive):
    """Draw one figure, given its number ("2" to "9" or "s2" to "s10"), into the output folder."""
    if number in MAIN:
        target = output / "main" / f"fig{number}"
    else:
        target = output / "supplementary" / f"supp{number[1:]}"

    # Dispatch to the plotting function for this figure.
    if number in PRIVATE:
        PRIVATE[number](target, archive)
    elif number in AGGREGATE:
        source, draw = AGGREGATE[number]
        draw(aggregate.read(source), target)
    elif number == "2":
        data = aggregate.read(OBSERVED / "missingness_by_group.csv")
        aggregate.missingness(data, target, hatch=False)
    elif number in {"3", "4"}:
        data, reference = clinical_data()
        cohort = "ADNI" if number == "3" else "TCGA"
        clinical_figure(
            data[data.dataset.eq(cohort)], reference, clinical_limits(data, reference), cohort,
            target
        )
    elif number in {"6", "7"}:
        data = aggregate.read(RECOVERY / "recovery_full_metric_summary.csv")
        aggregate.recovery(data, "ADNI" if number == "6" else "TCGA", target)
    elif number == "s2":
        data = aggregate.read(OBSERVED / "adjusted_rand_plotted_values.csv")
        reliability = aggregate.read(DIAGNOSTICS / "fitting_reliability_plotted_values.csv")
        data.dataset = data.dataset.str.upper()
        reliability.dataset = reliability.dataset.str.upper()
        aggregate.clinical(
            data, None, target, reliability=reliability.set_index(["dataset", "model", "style"])
        )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    all_figures = [*MAIN, *SUPPLEMENTARY]
    parser.add_argument(
        "--figure", type=str.lower, choices=all_figures, action="append",
        help="Select a figure by number. Repeat for several figures."
    )
    parser.add_argument("--output", type=Path, default=ROOT / "build/figures")
    parser.add_argument(
        "--coordinate-archive", type=Path,
        help="Root of the authorized historical coordinate archive."
    )

    # Check the arguments and output location, then render
    args = parser.parse_args()
    if (
        args.figure
        and not args.coordinate_archive
        and any(number in PRIVATE for number in args.figure)
    ):
        parser.error("UMAP figures require --coordinate-archive.")
    output = args.output.resolve()
    if output.is_relative_to(ROOT / "figures") or output.is_relative_to(ROOT / "results"):
        parser.error("Choose an output directory outside the archived figures and results.")

    selected = args.figure or [
        n for n in all_figures if args.coordinate_archive or n not in PRIVATE
    ]
    for number in selected:
        render(number, output, args.coordinate_archive)
    print(f"Rendered {len(selected)} figures in {output}")


if __name__ == "__main__":
    main()
