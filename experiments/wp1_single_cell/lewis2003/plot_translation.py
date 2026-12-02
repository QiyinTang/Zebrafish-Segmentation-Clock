import argparse
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

if not __package__:
    from project_paths import enable_direct_execution

    enable_direct_execution()

from experiments.wp1_single_cell.lewis2003.scan_archive import DEFAULT_REFERENCE_TRANSLATION_RATE, find_scan_summary, load_scan_reference
from src.single_cell.dde_theory import translation_hopf, translation_theory


def plot_translation(csv_path):
    """Plot a translation scan and its theoretical equilibrium and Hopf point."""
    csv_path = Path(csv_path)
    df = pd.read_csv(csv_path)
    is_chain = "model" in df.columns and df["model"].eq("chain").any()
    if "tau" in df.columns:
        raise ValueError("choose a one-dimensional translation scan for this plot")
    required_columns = {"alpha", "maximum", "minimum", "amplitude", "period", "mean"}
    missing_columns = required_columns.difference(df.columns)
    if missing_columns:
        raise ValueError(f"missing CSV columns {', '.join(sorted(missing_columns))}")
    if df.empty:
        raise ValueError("the scan summary has no rows")

    alpha = df["alpha"]
    if not np.isfinite(alpha).all() or np.any(alpha <= 0):
        raise ValueError("alpha must be finite and positive")

    fallback_a0 = df["a"].iloc[0] / alpha.iloc[0] if "a" in df else DEFAULT_REFERENCE_TRANSLATION_RATE
    a0, parameters = load_scan_reference(csv_path, fallback_a0=fallback_a0)
    theory_alpha = np.geomspace(alpha.min(), alpha.max(), 400)
    theory_rows = translation_theory(theory_alpha, a0, parameters)
    hopf = translation_hopf(alpha.min(), alpha.max(), a0, parameters)
    theory_color = "#d62728"

    fig, ax = plt.subplots(2, 2, figsize=(10, 8), sharex=True)
    if is_chain:
        fig.suptitle("Reaction-chain scan")
    ax[0, 0].set_xscale("log")

    # 1. Bifurcation diagram
    ax[0, 0].scatter(alpha, df["maximum"], s=10, label="Maximum")
    ax[0, 0].scatter(alpha, df["minimum"], s=10, label="Minimum")
    ax[0, 0].plot(theory_alpha, [row["p_star"] for row in theory_rows], color=theory_color,
                  linewidth=1.5, label="Protein equilibrium")
    ax[0, 0].set_ylabel("Protein expression")
    ax[0, 0].set_title("Bifurcation diagram")

    # 2. Amplitude
    ax[0, 1].plot(alpha, df["amplitude"], ".-")
    ax[0, 1].set_ylabel("Amplitude")
    ax[0, 1].set_title("Oscillation amplitude")

    # 3. Period
    ax[1, 0].plot(alpha, df["period"], ".-")
    ax[1, 0].set_ylabel("Period (min)")
    ax[1, 0].set_title("Oscillation period")

    # 4. Mean expression
    ax[1, 1].plot(alpha, df["mean"], ".-")
    ax[1, 1].set_ylabel("Mean expression")
    ax[1, 1].set_title("Mean protein expression")

    if hopf is not None:
        alpha_h, period_h = hopf
        hopf_label = "DDE Hopf reference" if is_chain else "Hopf bifurcation"
        period_label = "DDE critical period" if is_chain else "Critical period"
        for axis in ax.flat:
            axis.axvline(alpha_h, color=theory_color, linestyle="--", linewidth=1.6,
                         label=hopf_label)
        ax[1, 0].plot(alpha_h, period_h, marker="D", linestyle="none", color=theory_color,
                      label=period_label, zorder=5)
        ax[1, 0].legend()

    ax[0, 0].legend(fontsize="small")
    for axis in ax.flat:
        axis.grid(alpha=0.2)
    for axis in ax[-1, :]:
        axis.set_xlabel(r"$a/a_0$")

    fig.tight_layout()
    return fig


def main():
    parser = argparse.ArgumentParser(description="Plot a one-dimensional translation scan.")
    parser.add_argument("source", nargs="?", type=Path, help="scan directory or results CSV")
    parser.add_argument("--output", type=Path, help="save the figure instead of displaying it")
    parser.add_argument("--model", choices=("dde", "chain"), default="dde", help="model for automatic archive selection")
    args = parser.parse_args()
    prefix = "chain_" if args.model == "chain" else ""
    csv_path = find_scan_summary(args.source, f"{prefix}translation_alpha_scan", f"{prefix}translation_scan.csv")
    try:
        fig = plot_translation(csv_path)
        if args.output is not None:
            args.output.parent.mkdir(parents=True, exist_ok=True)
            fig.savefig(args.output, dpi=180)
    except (OSError, ValueError) as error:
        parser.error(str(error))
    print(f"Plotting {csv_path}")
    if args.output is None:
        plt.show()
    else:
        print(f"Wrote {args.output}")


if __name__ == "__main__":
    main()
