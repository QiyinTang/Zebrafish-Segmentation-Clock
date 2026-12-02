"""Scan one or more model parameters over a Cartesian grid."""

import argparse
import csv
from dataclasses import asdict, replace
from functools import partial
from itertools import product
from pathlib import Path

import numpy as np

if not __package__:
    from project_paths import enable_direct_execution

    enable_direct_execution()

from src.single_cell import dde_analysis as analysis
from src.single_cell.dde_analysis import DEFAULT_TRANSIENT, analyze_oscillation
from src.single_cell.dde import DEFAULT_DT, DEFAULT_PARAMETERS, DEFAULT_T_MAX, PARAMETER_NAMES, equilibrium, simulate
from src.single_cell.reaction_chain import CHAIN_PARAMETER_NAMES, DEFAULT_CHAIN_SETTINGS, ChainSettings, simulate_chain


def simulator_for(chain_settings=None):
    """Return a solver with the common trajectory interface."""
    if chain_settings is None:
        return simulate
    return partial(simulate_chain, settings=chain_settings)


def add_model_arguments(parser, *, default_model="dde", chain_defaults=DEFAULT_CHAIN_SETTINGS):
    parser.add_argument("--model", choices=("dde", "chain"), default=default_model, help="simulation model")
    parser.add_argument("--n-m", type=int, default=chain_defaults.n_m, help="number of transcription stages (chain)")
    parser.add_argument("--n-p", type=int, default=chain_defaults.n_p, help="number of translation stages (chain)")
    parser.add_argument(
        "--chain-history", choices=("empty", "constant"), default=chain_defaults.history,
        help="initial intermediate pools (chain)",
    )


def chain_settings_from_args(args):
    if args.model == "chain":
        return ChainSettings(n_m=args.n_m, n_p=args.n_p, history=args.chain_history)
    if args.model == "dde":
        return None
    raise ValueError(f"unknown simulation model {args.model!r}")


def simulate_adaptively(
    parameters, *, dt, min_time, max_time, initial_cycles=None, transient=DEFAULT_TRANSIENT,
    m_init=0, p_init=0, steady_levels=None, simulator=simulate,
):
    """Double the horizon of unresolved simulations up to the configured cap.

    When initial_cycles is omitted, start at min_time exactly. The selected
    simulator returns (time, mRNA, protein) on a common output grid. Callers
    may supply the steady levels to use for both traces.
    """
    if not np.isfinite([min_time, max_time, transient]).all() or not 0 <= transient < min_time <= max_time:
        raise ValueError("adaptive simulation requires finite times with 0 <= transient < min_time <= max_time")

    tau = parameters.tau_m + parameters.tau_p
    duration = min_time
    if initial_cycles is not None:
        if not np.isfinite(initial_cycles) or initial_cycles <= 0:
            raise ValueError("initial_cycles must be finite and positive")
        estimated_time = round(initial_cycles * (2 * tau + 20), 9)
        duration = min(max_time, max(min_time, estimated_time))

    if steady_levels is None:
        steady_levels = equilibrium(parameters)
    tail_time = max(analysis.DEFAULT_TAIL_TIME, analysis.TAIL_DELAY_FACTOR * tau)
    attempts = 0
    while True:
        attempts += 1
        t, m, p = simulator(t_max=duration, dt=dt, m_init=m_init, p_init=p_init, parameters=parameters)
        features = analysis.extract_simulation_features(
            t, m, p, steady_levels=steady_levels, tail_time=tail_time, transient=transient,
        )
        metrics = analysis.classify_oscillation(features["protein"], mrna_features=features["mrna"])
        if metrics["state"] != "undetermined" or duration >= max_time:
            metrics.update(simulation_time=duration, attempts=attempts)
            return t, m, p, features, metrics
        duration = min(max_time, 2 * duration)


def scan_parameters(
    parameter_grid,
    *,
    parameters=DEFAULT_PARAMETERS,
    t_max=DEFAULT_T_MAX,
    dt=DEFAULT_DT,
    transient=DEFAULT_TRANSIENT,
    chain_settings=None,
):
    """Return one row per combination of values in a mapping from parameter names to iterables.

    Use parameters as the baseline for unscanned coefficients. Pass chain_settings
    to use the reaction chain and enable integer stage counts as scan axes.
    Preserve the mapping and iterable order, with the last axis varying fastest.
    """
    if not parameter_grid:
        raise ValueError("at least one model parameter is required")
    supported_names = PARAMETER_NAMES
    if chain_settings is not None:
        supported_names += CHAIN_PARAMETER_NAMES
    unknown = parameter_grid.keys() - supported_names
    if unknown:
        raise ValueError(f"unknown model parameters {', '.join(sorted(unknown))}")
    if not np.isfinite(transient) or not 0 <= transient < t_max:
        raise ValueError("transient must satisfy 0 <= transient < t_max")

    rows = []
    for values in product(*parameter_grid.values()):
        overrides = {
            name: value if name in CHAIN_PARAMETER_NAMES else float(value)
            for name, value in zip(parameter_grid, values)
        }
        row = overrides.copy()
        try:
            point = replace(parameters, **{name: value for name, value in overrides.items() if name in PARAMETER_NAMES})
            settings = chain_settings
            if settings is not None:
                stage_counts = {name: value for name, value in overrides.items() if name in CHAIN_PARAMETER_NAMES}
                settings = replace(settings, **stage_counts)
                row.update(model="chain", **asdict(settings))
            t, m, p = simulator_for(settings)(t_max, dt, parameters=point)
            for name, series in (("mrna", m), ("protein", p)):
                metrics = analyze_oscillation(t, series, transient=transient)
                row.update({f"{name}_{key}": value for key, value in metrics.items()})
        except (ValueError, RuntimeError) as error:
            raise type(error)(f"scan point {overrides}: {error}") from error
        rows.append(row)
    return rows


def add_scan_arguments(parser, *, default_output=None):
    parser.add_argument("--t-max", type=float, default=DEFAULT_T_MAX,
                        help="simulation end time in minutes")
    parser.add_argument("--dt", type=float, default=DEFAULT_DT,
                        help="DDE Euler step or chain output sampling interval in minutes")
    parser.add_argument("--transient", type=float, default=DEFAULT_TRANSIENT,
                        help="discard data earlier than this time in minutes")
    parser.add_argument("--output", type=Path, default=default_output,
                        required=default_output is None, help="path to the output CSV")


def write_scan_csv(rows, path):
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as output:
        writer = csv.DictWriter(output, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def main(argv=None):
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.ArgumentDefaultsHelpFormatter
    )
    parser.add_argument(
        "--range", action="append", nargs=4, required=True,
        metavar=("NAME", "START", "STOP", "COUNT"),
        help=f"inclusive linear range for {', '.join(PARAMETER_NAMES)} (plus n_m, n_p for chain).",
    )
    add_scan_arguments(parser)
    add_model_arguments(parser)
    args = parser.parse_args(argv)

    try:
        parameter_grid = {}
        for name, first, last, size in args.range:
            if name in parameter_grid:
                raise ValueError(f"parameter {name} appears in more than one range")
            start, stop, count = float(first), float(last), int(size)
            if not np.isfinite([start, stop]).all():
                raise ValueError(f"range endpoints for {name} must be finite")
            if count == 1 and start == stop:
                parameter_grid[name] = [start]
            elif count >= 2 and start < stop:
                parameter_grid[name] = np.linspace(start, stop, count)
            else:
                raise ValueError(f"{name} requires equal endpoints with COUNT=1 or START < STOP with COUNT>=2")

        rows = scan_parameters(
            parameter_grid, t_max=args.t_max, dt=args.dt, transient=args.transient,
            chain_settings=chain_settings_from_args(args),
        )
        write_scan_csv(rows, args.output)
    except (ValueError, RuntimeError, OSError) as error:
        parser.error(str(error))

    print(f"Wrote {len(rows)} parameter combinations to {args.output}")


if __name__ == "__main__":
    main()
