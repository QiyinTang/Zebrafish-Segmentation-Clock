"""Simulate one parameter set and produce both single-cell figures."""

import argparse
from dataclasses import replace
from pathlib import Path

if not __package__:
    from project_paths import enable_direct_execution

    enable_direct_execution()

from src.single_cell.dde import DEFAULT_T_MAX, ModelParameters, equilibrium, simulate
from src.single_cell.reaction_chain import ChainSettings
from experiments.wp1_single_cell.lewis2003.project_paths import RESULTS_DIR
from experiments.wp1_single_cell.lewis2003.plot_single_cell import save_single_cell_figures
from experiments.wp1_single_cell.lewis2003.scan import add_model_arguments, chain_settings_from_args, simulate_adaptively, simulator_for


model_type = "dde"
chain_defaults = ChainSettings(n_m=4, n_p=4, history="empty")

parameters = ModelParameters(
    a=4.5,  # mRNA translation rate (min^-1)
    b=0.23,  # protein degradation rate (min^-1)
    c=0.23,  # mRNA degradation rate (min^-1)
    k=33.0,  # maximum transcription rate (min^-1)
    n=2.0,  # Hill coefficient
    p0=40.0,  # half-maximal protein level
    tau_m=12.0,  # transcription delay (min)
    tau_p=2.8,  # translation delay (min)
)

t_max = DEFAULT_T_MAX  # min shown in both panels
max_analysis_time = 16000.0  # min
dt = 0.01  # min
m_init = 0  # constant mRNA history
p_init = 0  # constant protein history
transient = 0.0  # min to discard before analysis
output_dir = RESULTS_DIR / "figures"


def simulate_case(parameters, duration, *, simulator=simulate):
    """Simulate and classify a case using this script's settings."""
    return _simulate_case(
        parameters, duration, simulator=simulator, dt=dt,
        max_analysis_time=max_analysis_time, m_init=m_init, p_init=p_init, transient=transient,
    )


def _simulate_case(
    parameters, duration, *, simulator, dt, max_analysis_time, m_init, p_init, transient,
):
    """Return the visible trace and the classification from the full simulation."""
    steady_levels = equilibrium(parameters) if min(parameters.b, parameters.c) > 0 else (None, None)
    time, mrna, protein, features, metrics = simulate_adaptively(
        parameters, dt=dt, min_time=duration, max_time=max(duration, max_analysis_time),
        m_init=m_init, p_init=p_init, transient=transient, steady_levels=steady_levels,
        simulator=simulator,
    )

    stable_point = None
    cycle = None
    if metrics["state"] == "steady_candidate" and steady_levels[0] is not None:
        stable_point = steady_levels
    elif metrics["state"] == "periodic_candidate" and metrics["attempts"] == 1:
        start, end = features["protein"]["peak_times"][-2:]
        cycle = slice(time.searchsorted(start), time.searchsorted(end, side="right"))

    shown = slice(0, time.searchsorted(duration))
    trace = {
        "a": parameters.a, "duration": duration, "time": time[shown].copy(),
        "mrna": mrna[shown].copy(), "protein": protein[shown].copy(),
        "stable_point": stable_point, "cycle": cycle,
    }
    return trace, metrics


def run_case(
    parameters, duration, *, dt, max_analysis_time, m_init, p_init, transient,
    output_dir, show, chain_settings=None, time_series_path=None,
):
    """Classify one simulation, print its metrics, and save its figures."""
    trace, metrics = _simulate_case(
        parameters, duration, simulator=simulator_for(chain_settings), dt=dt,
        max_analysis_time=max_analysis_time, m_init=m_init, p_init=p_init, transient=transient,
    )
    name_prefix = title_prefix = ""
    if chain_settings is not None:
        n_m, n_p, history = chain_settings.n_m, chain_settings.n_p, chain_settings.history
        print(f"Reaction chain: n_m={n_m}, n_p={n_p}, history={history}")
        name_prefix = f"chain_nm{n_m}_np{n_p}_{history}_"
        title_prefix = f"Reaction chain ({n_m}, {n_p}) · "
    print(f"a = {parameters.a:g} min^-1")
    print(f"Simulation time    {metrics['simulation_time']:g} min")
    for name in ("state", "trend", "reason", "amplitude", "observed_amplitude", "period", "mean"):
        print(f"{name:<18} {metrics[name]}")
    save_single_cell_figures(
        trace, transient=transient, output_dir=output_dir, show=show,
        name_prefix=name_prefix, title_prefix=title_prefix, time_series_path=time_series_path,
    )


def add_case_arguments(parser, *, duration, sample_step):
    parser.add_argument("--a", type=float, help="override the translation rate in min^-1")
    parser.add_argument("--t-max", type=float, default=duration, help="time shown and initial simulation length (min)")
    parser.add_argument("--dt", type=float, default=sample_step, help="sample interval (min), also the DDE Euler step")
    outputs = parser.add_mutually_exclusive_group()
    outputs.add_argument("--output-dir", type=Path, help="save both figures to this directory without displaying them")
    outputs.add_argument("--output", type=Path, help="save only the time-series figure to this path")


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    add_case_arguments(parser, duration=t_max, sample_step=dt)
    add_model_arguments(parser, default_model=model_type, chain_defaults=chain_defaults)
    args = parser.parse_args(argv)

    try:
        case_parameters = parameters if args.a is None else replace(parameters, a=args.a)
        run_case(
            case_parameters, args.t_max, dt=args.dt, max_analysis_time=max_analysis_time,
            m_init=m_init, p_init=p_init, transient=transient,
            output_dir=args.output_dir or output_dir,
            show=args.output_dir is None and args.output is None,
            chain_settings=chain_settings_from_args(args), time_series_path=args.output,
        )
    except (ValueError, RuntimeError, OSError) as error:
        parser.error(str(error))


if __name__ == "__main__":
    main()
