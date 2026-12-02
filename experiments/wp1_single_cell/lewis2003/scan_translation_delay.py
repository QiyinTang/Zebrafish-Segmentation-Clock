"""Scan translation rates and total delays for the DDE or reaction-chain model."""

import argparse
from dataclasses import replace

import numpy as np

if not __package__:
    from project_paths import enable_direct_execution

    enable_direct_execution()

from src.single_cell.dde import DEFAULT_PARAMETERS
from src.single_cell.dde_theory import translation_theory
from experiments.wp1_single_cell.lewis2003.scan import (
    add_model_arguments, chain_settings_from_args, simulate_adaptively, simulator_for, write_scan_csv,
)
from experiments.wp1_single_cell.lewis2003.scan_archive import DEFAULT_REFERENCE_TRANSLATION_RATE, ScanArchive


a0 = DEFAULT_REFERENCE_TRANSLATION_RATE
reference_parameters = DEFAULT_PARAMETERS
dt = 0.01
min_time = 1000  # min
max_time = 16000  # min
initial_cycles = 12
transient = 0  # min

alpha_values = np.geomspace(0.01, 1, 100)
tau_values = np.linspace(0, 40, 40)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    add_model_arguments(parser)
    args = parser.parse_args(argv)
    try:
        chain_settings = chain_settings_from_args(args)
    except ValueError as error:
        parser.error(str(error))
    simulator = simulator_for(chain_settings)
    archive_name = "translation_delay_scan" if chain_settings is None else "chain_translation_delay_scan"
    archive = ScanArchive(
        archive_name, {"tau": tau_values, "alpha": alpha_values},
        a0=a0, dt=dt, t_max=max_time, transient=transient, min_time=min_time,
        initial_cycles=initial_cycles, reference_parameters=reference_parameters, chain_settings=chain_settings,
    )
    print(f"Saving scan to {archive.directory}", flush=True)

    for tau in tau_values:
        for alpha in alpha_values:
            parameters = replace(
                reference_parameters,
                a=a0 * alpha,
                tau_m=tau * 12 / 14.8,
                tau_p=tau * 2.8 / 14.8,
            )
            t, m, p, features, metrics = simulate_adaptively(
                parameters, dt=dt, min_time=min_time, max_time=max_time,
                initial_cycles=initial_cycles, transient=transient, simulator=simulator,
            )
            archive.record({"alpha": alpha, "tau": tau}, parameters, t, m, p, features, metrics)

    summary_path = archive.finish()
    print(f"Wrote {summary_path}")
    theory_filename = "theory.csv" if chain_settings is None else "dde_reference_theory.csv"
    theory_path = archive.directory / theory_filename
    write_scan_csv(translation_theory(alpha_values, a0, reference_parameters), theory_path)
    print(f"Wrote {theory_path}")


if __name__ == "__main__":
    main()
