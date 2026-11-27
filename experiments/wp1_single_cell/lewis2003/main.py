"""Edit the parameters below and run this script to plot one simulation."""

import argparse
from dataclasses import replace
from pathlib import Path

if not __package__:
    from project_paths import enable_direct_execution

    enable_direct_execution()

from src.single_cell import dde_analysis as analysis
from src.single_cell.dde import ModelParameters, equilibrium, simulate


# Model parameters
parameters = ModelParameters(
    a=0.20,  # mRNA translation rate (min^-1)
    b=0.23,  # protein degradation rate (min^-1)
    c=0.23,  # mRNA degradation rate (min^-1)
    k=33.0,  # maximum transcription rate (min^-1)
    n=2.0,  # Hill coefficient
    p0=40.0,  # half-maximal protein level
    tau_m=12.0,  # transcription delay (min)
    tau_p=2.8,  # translation delay (min)
)

# Simulation and analysis settings
t_max = 1000.0  # min
dt = 0.01  # min
m_init = 0  # constant mRNA history
p_init = 0  # constant protein history
transient = 0.0  # min to discard before analysis


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--a", type=float, default=parameters.a, help="translation rate")
    parser.add_argument("--t-max", type=float, default=t_max, help="simulation time in minutes")
    parser.add_argument("--dt", type=float, default=dt, help="Euler step in minutes")
    parser.add_argument("--output", type=Path, help="save a figure instead of opening a window")
    args = parser.parse_args()
    point = replace(parameters, a=args.a)

    import matplotlib.pyplot as plt

    t, m, p = simulate(t_max=args.t_max, dt=args.dt, m_init=m_init, p_init=p_init, parameters=point)
    tau = point.tau_m + point.tau_p
    tail_time = max(analysis.DEFAULT_TAIL_TIME, analysis.TAIL_DELAY_FACTOR * tau)
    steady_levels = equilibrium(point) if min(point.b, point.c) > 0 else (None, None)
    features = analysis.extract_simulation_features(
        t, m, p, steady_levels=steady_levels, tail_time=tail_time, transient=transient,
    )
    metrics = analysis.classify_oscillation(features["protein"], mrna_features=features["mrna"])
    print(f"a = {point.a} min^-1")
    for name in ("state", "trend", "reason", "amplitude", "observed_amplitude", "period", "mean"):
        print(f"{name:<12} {metrics[name]}")

    fig, ax = plt.subplots(2, 1, figsize=(10, 5), sharex=True)
    fig.suptitle(f"a = {point.a:.8g} min$^{{-1}}$ · {metrics['state']}")
    ax[0].plot(t, m)
    ax[0].set_ylabel("mRNA molecules")
    ax[1].plot(t, p)
    if transient > 0:
        ax[1].axvline(transient, color="0.5", linestyle="--", linewidth=1, label="Analysis start")
        ax[1].legend()
    ax[1].set_ylabel("Protein molecules")
    ax[1].set_xlabel("Time (min)")
    fig.tight_layout()
    if args.output is None:
        plt.show()
    else:
        args.output.parent.mkdir(parents=True, exist_ok=True)
        fig.savefig(args.output)


if __name__ == "__main__":
    main()
