"""Simulate one editable reaction-chain case and plot its dynamics."""

import argparse
from dataclasses import replace

if not __package__:
    from project_paths import enable_direct_execution

    enable_direct_execution()

from src.single_cell.dde import ModelParameters
from src.single_cell.reaction_chain import ChainSettings
from experiments.wp1_single_cell.lewis2003.main import add_case_arguments, run_case
from experiments.wp1_single_cell.lewis2003.project_paths import RESULTS_DIR


parameters = ModelParameters(
    a=4.5,  # mRNA translation rate (min^-1)
    b=0.23,  # protein degradation rate (min^-1)
    c=0.23,  # mRNA degradation rate (min^-1)
    k=33.0,  # maximum transcription rate (min^-1)
    n=2.0,  # Hill coefficient
    p0=40.0,  # half-maximal protein level
    tau_m=12.0,  # mean transcription delay (min)
    tau_p=2.8,  # mean translation delay (min)
)
N_m = 10  # number of transcription stages
N_p = 10  # number of translation stages
chain_history = "empty"

t_max = 1000.0  # min shown in both figures
max_analysis_time = 16000.0  # min
dt = 0.01  # output sampling interval (min)
m_init = 0
p_init = 0
transient = 0.0  # min to discard before analysis
output_dir = RESULTS_DIR / "figures"


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    add_case_arguments(parser, duration=t_max, sample_step=dt)
    parser.add_argument("--n-m", type=int, default=N_m, help="number of transcription stages")
    parser.add_argument("--n-p", type=int, default=N_p, help="number of translation stages")
    args = parser.parse_args(argv)

    try:
        case_parameters = parameters if args.a is None else replace(parameters, a=args.a)
        chain_settings = ChainSettings(n_m=args.n_m, n_p=args.n_p, history=chain_history)
        run_case(
            case_parameters, args.t_max, dt=args.dt, max_analysis_time=max_analysis_time,
            m_init=m_init, p_init=p_init, transient=transient,
            output_dir=args.output_dir or output_dir,
            show=args.output_dir is None and args.output is None,
            chain_settings=chain_settings, time_series_path=args.output,
        )
    except (ValueError, RuntimeError, OSError) as error:
        parser.error(str(error))


if __name__ == "__main__":
    main()
