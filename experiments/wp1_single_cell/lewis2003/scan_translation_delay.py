import numpy as np

if not __package__:
    from project_paths import enable_direct_execution

    enable_direct_execution()

from src.single_cell.dde import ModelParameters
from experiments.wp1_single_cell.lewis2003.scan import simulate_adaptively
from experiments.wp1_single_cell.lewis2003.scan_archive import ScanArchive

a0 = 4.5
dt = 0.01
min_time = 1000  # min
max_time = 16000  # min
initial_cycles = 12
transient = 0  # min

# Parameter space
alpha_values = np.geomspace(0.01, 1, 100)
tau_values = np.linspace(0, 40, 40)


def main():
    archive = ScanArchive(
        "translation_delay_scan", {"tau": tau_values, "alpha": alpha_values},
        a0=a0, dt=dt, t_max=max_time, transient=transient, min_time=min_time, initial_cycles=initial_cycles,
    )
    print(f"Saving scan to {archive.directory}", flush=True)

    # Scan over translation rate and total delay
    for tau in tau_values:
        for alpha in alpha_values:

            parameters = ModelParameters(
                a=a0 * alpha,
                tau_m=tau * 12 / 14.8,
                tau_p=tau * 2.8 / 14.8,
            )
            t, m, p, features, metrics = simulate_adaptively(
                parameters, dt=dt, min_time=min_time, max_time=max_time,
                initial_cycles=initial_cycles, transient=transient,
            )
            archive.record({"alpha": alpha, "tau": tau}, parameters, t, m, p, features, metrics)

    print(f"Wrote {archive.finish()}")


if __name__ == "__main__":
    main()
