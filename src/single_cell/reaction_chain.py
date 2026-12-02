"""Reusable reaction-chain approximation of the single-cell delay model."""

from dataclasses import dataclass
from math import ceil, isfinite
from numbers import Real

import numpy as np
from scipy.integrate import solve_ivp

from .dde import DEFAULT_DT, DEFAULT_PARAMETERS, DEFAULT_T_MAX


CHAIN_PARAMETER_NAMES = ("n_m", "n_p")
CHAIN_SOLVER_OPTIONS = {"method": "RK45", "rtol": 1e-7, "atol": 1e-9}


@dataclass(frozen=True)
class ChainSettings:
    """Stage counts and initial intermediate pools for the reaction chain."""

    n_m: int = 4
    n_p: int = 4
    history: str = "empty"

    def __post_init__(self):
        for name in CHAIN_PARAMETER_NAMES:
            value = getattr(self, name)
            if (
                isinstance(value, bool) or not isinstance(value, Real)
                or not isfinite(value) or value < 1 or value != int(value)
            ):
                raise ValueError(f"{name} must be a positive integer")
            object.__setattr__(self, name, int(value))
        if self.history not in ("empty", "constant"):
            raise ValueError("chain history must be 'empty' or 'constant'")


DEFAULT_CHAIN_SETTINGS = ChainSettings()


def simulate_chain(
    t_max=DEFAULT_T_MAX,
    dt=DEFAULT_DT,
    m_init=0,
    p_init=0,
    *,
    parameters=DEFAULT_PARAMETERS,
    settings=DEFAULT_CHAIN_SETTINGS,
    return_intermediates=False,
    include_endpoint=False,
):
    """Return (time, mRNA, protein) on the same output grid as the DDE solver.

    The ODE integrator chooses its own steps. A zero-delay leg passes its
    production flux directly to mRNA or protein without intermediate stages.
    With return_intermediates, append the two stage-by-time concentration arrays.
    Use include_endpoint for evenly spaced samples through t_max, with spacing at most dt.
    """
    if not isfinite(t_max) or t_max <= 0:
        raise ValueError("t_max must be finite and positive")
    if not isfinite(dt) or dt <= 0:
        raise ValueError("dt must be finite and positive")
    if not np.isfinite([m_init, p_init]).all() or min(m_init, p_init) < 0:
        raise ValueError("chain initial concentrations must be finite and nonnegative")

    n_m = settings.n_m if parameters.tau_m > 0 else 0
    n_p = settings.n_p if parameters.tau_p > 0 else 0
    k_m = n_m / parameters.tau_m if n_m else 0
    k_p = n_p / parameters.tau_p if n_p else 0
    mrna_stages = slice(0, n_m)
    protein_stages = slice(n_m + 1, n_m + 1 + n_p)

    def transcription_rate(protein):
        # An internal Runge-Kutta stage can undershoot zero near the initial state.
        scaled_protein = max(protein, 0.0) / parameters.p0
        return parameters.k / (1 + scaled_protein**parameters.n)

    initial = np.zeros(n_m + n_p + 2)
    initial[n_m] = m_init
    initial[-1] = p_init
    if settings.history == "constant":
        if n_m:
            initial[mrna_stages] = transcription_rate(p_init) / k_m
        if n_p:
            initial[protein_stages] = parameters.a * m_init / k_p

    def rhs(_time, state):
        mrna, protein = state[n_m], state[-1]
        transcription = transcription_rate(protein)
        translation = parameters.a * mrna
        derivative = np.empty_like(state)

        if n_m:
            stages = state[mrna_stages]
            changes = derivative[mrna_stages]
            changes[0] = transcription - k_m * stages[0]
            changes[1:] = k_m * (stages[:-1] - stages[1:])
            transcription = k_m * stages[-1]

        if n_p:
            stages = state[protein_stages]
            changes = derivative[protein_stages]
            changes[0] = translation - k_p * stages[0]
            changes[1:] = k_p * (stages[:-1] - stages[1:])
            translation = k_p * stages[-1]

        derivative[n_m] = transcription - parameters.c * mrna
        derivative[-1] = translation - parameters.b * protein
        return derivative

    if include_endpoint:
        time = np.linspace(0, t_max, ceil(t_max / dt) + 1)
    else:
        time = np.arange(0, t_max, dt)
    solution = solve_ivp(rhs, (0, t_max), initial, t_eval=time, **CHAIN_SOLVER_OPTIONS)
    if not solution.success:
        raise RuntimeError(solution.message)
    traces = solution.t, solution.y[n_m], solution.y[-1]
    if return_intermediates:
        return (*traces, solution.y[mrna_stages], solution.y[protein_stages])
    return traces
