"""Scan one or more model parameters over a Cartesian grid."""

import argparse
import csv
from dataclasses import replace
from itertools import product
from pathlib import Path

import numpy as np

if not __package__:
    from project_paths import enable_direct_execution

    enable_direct_execution()

from src.single_cell import dde_analysis as analysis
from src.single_cell.dde_analysis import DEFAULT_TRANSIENT, analyze_oscillation
from src.single_cell.dde import DEFAULT_DT, DEFAULT_PARAMETERS, DEFAULT_T_MAX, PARAMETER_NAMES, equilibrium, simulate


def simulate_adaptively(parameters, *, dt, min_time, max_time, initial_cycles, transient=DEFAULT_TRANSIENT):
    """Double the horizon of unresolved simulations up to the configured cap."""
    if not np.isfinite([min_time, max_time, initial_cycles, transient]).all():
        raise ValueError("adaptive scan settings must be finite")
    if not 0 <= transient < min_time <= max_time or initial_cycles <= 0:
        raise ValueError("expected 0 <= transient < min_time <= max_time and positive initial_cycles")

    tau = parameters.tau_m + parameters.tau_p
    estimated_time = round(initial_cycles * (2 * tau + 20), 9)
    duration = min(max_time, max(min_time, estimated_time))
    steady_levels = equilibrium(parameters)
    tail_time = max(analysis.DEFAULT_TAIL_TIME, analysis.TAIL_DELAY_FACTOR * tau)
    attempts = 0
    while True:
        attempts += 1
        t, m, p = simulate(t_max=duration, dt=dt, parameters=parameters)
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
):
    """Return one row per combination of values in a mapping from parameter names to iterables.

    Use parameters as the baseline for unscanned coefficients. Preserve the
    mapping and iterable order in the output, with the last axis varying fastest.
    """
    if not parameter_grid:
        raise ValueError("at least one model parameter is required")
    unknown = parameter_grid.keys() - PARAMETER_NAMES
    if unknown:
        raise ValueError(f"unknown model parameters {', '.join(sorted(unknown))}")
    if not np.isfinite(transient) or not 0 <= transient < t_max:
        raise ValueError("transient must satisfy 0 <= transient < t_max")

    rows = []
    for values in product(*parameter_grid.values()):
        overrides = dict(zip(parameter_grid, map(float, values)))
        row = overrides.copy()
        try:
            point = replace(parameters, **overrides)
            t, m, p = simulate(t_max, dt, parameters=point)
            for name, series in (("mrna", m), ("protein", p)):
                metrics = analyze_oscillation(t, series, transient=transient)
                row.update({f"{name}_{key}": value for key, value in metrics.items()})
        except ValueError as error:
            raise ValueError(f"scan point {overrides}: {error}") from error
        rows.append(row)
    return rows


def add_scan_arguments(parser, *, default_output=None):
    parser.add_argument("--t-max", type=float, default=DEFAULT_T_MAX,
                        help="simulation end time in minutes")
    parser.add_argument("--dt", type=float, default=DEFAULT_DT,
                        help="Euler time step in minutes")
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
        help=f"inclusive linear range for {', '.join(PARAMETER_NAMES)}. Repeat for multiple axes.",
    )
    add_scan_arguments(parser)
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

        rows = scan_parameters(parameter_grid, t_max=args.t_max, dt=args.dt, transient=args.transient)
        write_scan_csv(rows, args.output)
    except (ValueError, OSError) as error:
        parser.error(str(error))

    print(f"Wrote {len(rows)} parameter combinations to {args.output}")


if __name__ == "__main__":
    main()
