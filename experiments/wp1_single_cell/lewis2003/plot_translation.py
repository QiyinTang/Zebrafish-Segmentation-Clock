import argparse
from pathlib import Path

import pandas as pd
import matplotlib.pyplot as plt

if __package__:
    from .project_paths import latest_scan_summary
else:
    from project_paths import latest_scan_summary


def main():
    # Load simulation results
    parser = argparse.ArgumentParser(description="Plot a one-dimensional translation scan.")
    parser.add_argument("source", nargs="?", type=Path, help="scan directory or results CSV")
    parser.add_argument("--output", type=Path, help="save a figure instead of opening a window")
    args = parser.parse_args()
    csv_path = args.source

    if csv_path is None:
        csv_path = latest_scan_summary("translation_alpha_scan")
        if csv_path is None:
            parser.error("no completed scan summary; pass an explicit CSV path")
    elif csv_path.is_dir():
        csv_path = csv_path / "summary.csv"

    if not csv_path.is_file():
        parser.error(f"no completed scan summary at {csv_path}")
    df = pd.read_csv(csv_path)
    if "tau" in df.columns:
        parser.error("choose a one-dimensional translation scan for this plot")
    required_columns = {"alpha", "maximum", "minimum", "amplitude", "period", "mean"}
    missing_columns = required_columns.difference(df.columns)
    if missing_columns:
        parser.error(f"missing CSV columns {', '.join(sorted(missing_columns))}")
    print(f"Plotting {csv_path}")

    alpha = df["alpha"]

    fig, ax = plt.subplots(2, 2, figsize=(10, 8))

    # 1. Bifurcation diagram
    ax[0, 0].scatter(alpha, df["maximum"], s=10,
                     label="Maximum")
    ax[0, 0].scatter(alpha, df["minimum"], s=10,
                     label="Minimum")
    ax[0, 0].set_ylabel("Protein expression")
    ax[0, 0].set_title("Bifurcation diagram")
    ax[0, 0].legend()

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

    # Common settings
    for axis in ax.flat:
        axis.set_xscale("log")
        axis.set_xlabel(r"$a/a_0$")
        axis.grid(alpha=0.2)

    plt.tight_layout()
    if args.output is None:
        plt.show()
    else:
        args.output.parent.mkdir(parents=True, exist_ok=True)
        fig.savefig(args.output, dpi=100)


if __name__ == "__main__":
    main()
