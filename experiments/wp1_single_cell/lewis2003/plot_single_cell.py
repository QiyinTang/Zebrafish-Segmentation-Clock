"""Plot time series and phase trajectories for single-cell simulations."""

import matplotlib.pyplot as plt


def plot_time_series(*, a, time, mrna, protein, transient=0.0, duration=None, title_prefix=""):
    """Draw separate mRNA and protein time series with a shared time axis."""
    fig, (mrna_axis, protein_axis) = plt.subplots(2, 1, figsize=(10, 5), sharex=True, layout="constrained")
    fig.suptitle(rf"{title_prefix}$a = {a:g}\ \mathrm{{min}}^{{-1}}$", fontsize=15)
    mrna_axis.plot(time, mrna)
    mrna_axis.set_ylabel("mRNA molecules")
    protein_axis.plot(time, protein)
    visible_end = time[-1] if duration is None else duration
    protein_axis.set(xlim=(time[0], visible_end), xlabel="Time (min)", ylabel="Protein molecules")
    if transient > 0:
        protein_axis.axvline(transient, color="#64748b", linestyle="--", linewidth=1, label="Analysis start")
        protein_axis.legend()
    return fig


def plot_single_cell(
    *, a, time, mrna, protein, stable_point, cycle, transient=0.0, duration=None, title_prefix="",
):
    """Draw one simulation in two panels."""
    fig, (time_axis, phase_axis) = plt.subplots(
        1, 2, figsize=(12.6, 4.6), width_ratios=(1.5, 1), layout="constrained",
    )
    fig.suptitle(rf"{title_prefix}$a = {a:g}\ \mathrm{{min}}^{{-1}}$", fontsize=15)

    time_axis.plot(time, protein, color="#2166ac", linewidth=1, label="Protein ($p$)")
    time_axis.plot(time, mrna, color="#a65f00", linewidth=1, label="mRNA ($m$)")
    if transient > 0:
        time_axis.axvline(transient, color="#64748b", linestyle="--", linewidth=1, label="Analysis start")
    visible_end = time[-1] if duration is None else duration
    time_axis.set(xlim=(time[0], visible_end), xlabel="Time (min)", ylabel="Molecules")
    time_axis.set_title("Time series", loc="left")
    time_axis.legend(loc="upper right")

    highlight = "#d62728"
    phase_axis.plot(protein, mrna, color="#8b99aa", linewidth=0.9, label="Trajectory")
    if stable_point is not None:
        m_star, p_star = stable_point
        phase_axis.scatter(
            p_star, m_star, color=highlight, edgecolor="white", linewidth=0.9,
            s=65, zorder=4, label="Stable equilibrium",
        )
    elif cycle is not None:
        phase_axis.plot(
            protein[cycle], mrna[cycle], color=highlight, linewidth=2.2,
            zorder=3, label="Last complete cycle",
        )
    phase_axis.set(xlabel="Protein $p$ (molecules)", ylabel="mRNA $m$ (molecules)")
    phase_axis.set_title("Phase trajectory", loc="left")
    phase_axis.legend(loc="best")

    for axis in (time_axis, phase_axis):
        axis.set_axisbelow(True)
        axis.grid(alpha=0.2)
    return fig


def save_single_cell_figures(
    trace, *, output_dir, transient=0.0, show=True, name_prefix="", title_prefix="",
    time_series_path=None,
):
    """Save the requested views of the simulation, then optionally display them."""
    time_series = plot_time_series(
        a=trace["a"], time=trace["time"], mrna=trace["mrna"], protein=trace["protein"],
        duration=trace["duration"], transient=transient, title_prefix=title_prefix,
    )
    if time_series_path is None:
        time_phase = plot_single_cell(**trace, transient=transient, title_prefix=title_prefix)
        stem = f"{name_prefix}a_{trace['a']:.15g}"
        figures = (
            (output_dir / f"{stem}_time_series.png", time_series),
            (output_dir / f"{stem}_time_phase.png", time_phase),
        )
    else:
        figures = ((time_series_path, time_series),)

    for output, figure in figures:
        output.parent.mkdir(parents=True, exist_ok=True)
        figure.savefig(output, dpi=180)
        print(f"Wrote {output}")
        if not show:
            plt.close(figure)
    if show:
        plt.show()
