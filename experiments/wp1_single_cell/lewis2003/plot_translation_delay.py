import argparse
from pathlib import Path

import matplotlib.pyplot as plt
from matplotlib.colors import BoundaryNorm, LinearSegmentedColormap, ListedColormap, PowerNorm
from matplotlib.patches import Patch
from matplotlib.ticker import FuncFormatter, MaxNLocator
import numpy as np
import pandas as pd

if not __package__:
    from project_paths import enable_direct_execution

    enable_direct_execution()

from experiments.wp1_single_cell.lewis2003.scan_archive import find_scan_summary, load_scan_reference
from src.single_cell.dde_theory import translation_theory


def cell_edges(centers):
    """Place cell boundaries halfway between adjacent scan points."""
    if len(centers) == 1:
        return centers[0] + np.array([-0.5, 0.5])
    midpoints = (centers[:-1] + centers[1:]) / 2
    return np.r_[2 * centers[0] - midpoints[0], midpoints, 2 * centers[-1] - midpoints[-1]]


def plot_translation_delay(csv_path):
    """Plot the translation and delay scan with its first Hopf boundary."""
    csv_path = Path(csv_path)
    df = pd.read_csv(csv_path)
    is_chain = "model" in df.columns and df["model"].eq("chain").any()
    required_columns = {"alpha", "tau", "state", "period", "amplitude", "mean"}
    missing_columns = required_columns.difference(df.columns)
    if missing_columns:
        raise ValueError(f"missing CSV columns {', '.join(sorted(missing_columns))}")
    if df.empty:
        raise ValueError("the scan summary has no rows")
    if df.duplicated(["alpha", "tau"]).any():
        raise ValueError("the CSV has more than one row for the same alpha and tau")

    alpha = np.sort(df["alpha"].unique())
    tau = np.sort(df["tau"].unique())
    if not np.isfinite(alpha).all() or np.any(alpha <= 0) or not np.isfinite(tau).all():
        raise ValueError("alpha must be finite and positive, and tau must be finite")

    def grid(column):
        values = df.pivot(index="tau", columns="alpha", values=column)
        return np.ma.masked_invalid(values.reindex(index=tau, columns=alpha).to_numpy(dtype=float))


    # The alpha grid is logarithmic, so place its boundaries in log space.
    alpha_edges = np.exp(cell_edges(np.log(alpha)))
    tau_edges = cell_edges(tau)
    if tau[0] >= 0:
        tau_edges[0] = max(0, tau_edges[0])
    missing_color = "#dbe1e9"
    asymptotic_metrics = "observed_amplitude" in df.columns

    fig, ax = plt.subplots(2, 2, figsize=(11.5, 8), sharex=True, sharey=True, layout="constrained")
    if is_chain:
        fig.suptitle("Reaction-chain scan")
    fig.get_layout_engine().set(w_pad=0.09, h_pad=0.08)

    # 1. Dynamical state
    state_styles = {
        "steady_candidate": ("Steady candidate", "#4477aa"),
        "periodic_candidate": ("Periodic candidate", "#e38a45"),
        "undetermined": ("Undetermined", "#777b88"),
        "decaying": ("Decaying (legacy)", "#8e64a5"),
        "growing": ("Growing (legacy)", "#539c86"),
    }
    present_states = set(df["state"].dropna())
    unknown_states = present_states.difference(state_styles)
    if unknown_states:
        raise ValueError(f"unrecognized dynamical states: {', '.join(sorted(unknown_states))}")
    if not present_states:
        raise ValueError("the scan summary has no dynamical states")
    states = [state for state in state_styles if state in present_states]
    state_codes = {state: code for code, state in enumerate(states)}
    df["state_code"] = df["state"].map(state_codes)
    state_cmap = ListedColormap([state_styles[state][1] for state in states])
    state_cmap.set_bad(missing_color)
    state_norm = BoundaryNorm(np.arange(len(states) + 1) - 0.5, state_cmap.N)
    state_map = ax[0, 0].pcolormesh(alpha_edges, tau_edges, grid("state_code"), cmap=state_cmap, norm=state_norm)
    ax[0, 0].set_title("Dynamical state", loc="left", fontweight="bold")
    state_bar = fig.colorbar(state_map, ax=ax[0, 0], ticks=list(state_codes.values()), pad=0.025)
    state_bar.set_ticklabels([state_styles[state][0] for state in states])
    state_bar.ax.tick_params(length=0, labelsize=9)
    state_bar.minorticks_off()
    state_bar.outline.set_visible(False)

    # 2–4. Give small amplitude and expression values more room in the color scales.
    amplitude_title = "Asymptotic amplitude" if asymptotic_metrics else "Oscillation amplitude"
    has_missing_values = False
    tick_format = FuncFormatter(lambda value, _: f"{value:,.0f}" if abs(value) >= 1000 else f"{value:.3g}")
    for axis, column, title, unit, colors in (
        (ax[0, 1], "period", "Oscillation period", "min",
         ["#a8e0d8", "#58b7b3", "#24858e", "#225768", "#133643"]),
        (ax[1, 0], "amplitude", amplitude_title, "Protein molecules",
         ["#fff3d8", "#ffd38c", "#f39a51", "#d86634", "#982e22"]),
        (ax[1, 1], "mean", "Mean protein level", "Protein molecules",
         ["#e7f3fb", "#b1d9ee", "#70b4d8", "#347fad", "#154b76"]),
    ):
        values = grid(column)
        cmap = LinearSegmentedColormap.from_list(column, colors).with_extremes(bad=missing_color)
        scale = None
        if column in ("amplitude", "mean"):
            scale = PowerNorm(gamma=0.5, vmin=0 if column == "amplitude" else None)
        all_zero = column == "amplitude" and values.count() > 0 and values.max() == 0
        if all_zero:
            scale.vmax = 1
        heatmap = axis.pcolormesh(alpha_edges, tau_edges, values, cmap=cmap, norm=scale)
        axis.set_title(title, loc="left", fontweight="bold")
        if values.count():
            label = f"{unit} (√ color scale)" if scale is not None else unit
            ticks = MaxNLocator(nbins=8)
            if all_zero:
                ticks = [0]
            elif scale is not None and scale.vmin < scale.vmax:
                ticks = scale.inverse(np.linspace(0, 1, 6))
            colorbar = fig.colorbar(heatmap, ax=axis, label=label, pad=0.025, ticks=ticks, format=tick_format)
            colorbar.outline.set_visible(False)
            colorbar.ax.tick_params(labelsize=9)
        has_missing_values |= np.ma.is_masked(values)

    if has_missing_values:
        fig.legend(
            handles=[Patch(facecolor=missing_color, edgecolor="#a8b2c0", label="No estimate available")],
            loc="outside lower center", frameon=False, fontsize=9,
        )

    # Overlay the continuous first Hopf boundary on the numerical heatmaps.
    a0, parameters = load_scan_reference(csv_path)
    theory_alpha = np.geomspace(alpha_edges[0], alpha_edges[-1], 500)
    theory_rows = translation_theory(theory_alpha, a0, parameters)
    tau_h = np.array([row["tau_h"] for row in theory_rows])
    tau_h[~np.isfinite(tau_h)] = np.nan
    finite_tau_h = tau_h[np.isfinite(tau_h)]
    if finite_tau_h.size and finite_tau_h.min() <= tau_edges[-1] and finite_tau_h.max() >= tau_edges[0]:
        hopf_label = "DDE Hopf reference" if is_chain else "Hopf bifurcation"
        for axis in ax.flat:
            axis.plot(
                theory_alpha, tau_h, color="#d62728", linewidth=1.8,
                linestyle="--" if is_chain else "-", label=hopf_label,
            )
        ax[0, 0].legend(loc="upper right")

    # Common axes
    for axis in ax.flat:
        axis.set_xscale("log")
        axis.set_xlim(alpha_edges[0], alpha_edges[-1])
        axis.set_ylim(tau_edges[0], tau_edges[-1])
        axis.tick_params(labelsize=10)
        for spine in axis.spines.values():
            spine.set_color("#64748b")
    for axis in ax[-1, :]:
        axis.set_xlabel(r"$\alpha = a/a_0$")
    for axis in ax[:, 0]:
        axis.set_ylabel(r"$\tau$ (min)")
    return fig


def main():
    parser = argparse.ArgumentParser(description="Plot a two-dimensional translation and delay scan.")
    parser.add_argument("source", nargs="?", type=Path, help="scan directory or results CSV")
    parser.add_argument("--output", type=Path, help="save the figure instead of displaying it")
    parser.add_argument("--model", choices=("dde", "chain"), default="dde", help="model for automatic archive selection")
    args = parser.parse_args()
    prefix = "chain_" if args.model == "chain" else ""
    csv_path = find_scan_summary(args.source, f"{prefix}translation_delay_scan", f"{prefix}translation_delay_scan.csv")
    try:
        fig = plot_translation_delay(csv_path)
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
