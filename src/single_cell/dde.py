"""Explicit Euler solver for the single-cell DDE model from Lewis (2003)."""

from dataclasses import dataclass, fields, replace
from math import isfinite

import numpy as np
from scipy.optimize import brentq


DEFAULT_T_MAX = 1000.0  # min
DEFAULT_DT = 0.01  # min


@dataclass(frozen=True)
class ModelParameters:
    """Coefficients and delays of the single-cell DDE."""

    a: float = 0.225  # mRNA translation rate (min^-1)
    b: float = 0.23  # protein degradation rate (min^-1)
    c: float = 0.23  # mRNA degradation rate (min^-1)
    k: float = 33.0  # maximum transcription rate (min^-1)
    n: float = 2.0  # Hill coefficient
    p0: float = 40.0  # half-maximal protein level
    tau_m: float = 12.0  # transcription delay (min)
    tau_p: float = 2.8  # translation delay (min)

    def __post_init__(self):
        for field in fields(self):
            value = getattr(self, field.name)
            if not isfinite(value) or value < 0:
                raise ValueError(f"{field.name} must be finite and nonnegative")
        if self.p0 == 0:
            raise ValueError("p0 must be positive")


DEFAULT_PARAMETERS = ModelParameters()
DEFAULT_TRANSLATION_RATE = DEFAULT_PARAMETERS.a
PARAMETER_NAMES = tuple(field.name for field in fields(ModelParameters))


def equilibrium(parameters=DEFAULT_PARAMETERS):
    """Return the constant mRNA and protein levels for positive degradation rates."""
    a, b, c = parameters.a, parameters.b, parameters.c
    k, n, p0 = parameters.k, parameters.n, parameters.p0
    if b <= 0 or c <= 0:
        raise ValueError("equilibrium requires positive mRNA and protein degradation rates")

    q = a * k / (b * c * p0)
    scaled_protein = 0.0 if q == 0 else brentq(lambda x: x * (1 + x**n) - q, 0, q)
    return k / (c * (1 + scaled_protein**n)), p0 * scaled_protein


def _delayed_value(values, step, delay_steps, history):
    index = step - delay_steps
    if index <= 0:
        return history

    left = int(index)
    fraction = index - left
    if fraction == 0:
        return values[left]
    return values[left] + fraction * (values[left + 1] - values[left])


def simulate(
    t_max=DEFAULT_T_MAX,
    dt=DEFAULT_DT,
    m_init=0,
    p_init=0,
    *,
    parameters=DEFAULT_PARAMETERS,
    a=None,
):
    """Return (time, mRNA, protein) on [0, t_max) with constant initial history.

    Use linear interpolation for delayed times between grid points. The a
    keyword overrides the translation rate in parameters. Times are in minutes.
    """
    if not np.isfinite(t_max) or t_max <= 0:
        raise ValueError("t_max must be finite and positive")
    if not np.isfinite(dt) or dt <= 0:
        raise ValueError("dt must be finite and positive")
    if not np.isfinite([m_init, p_init]).all():
        raise ValueError("initial concentrations must be finite")
    if a is not None:
        parameters = replace(parameters, a=a)

    t = np.arange(0, t_max, dt)
    m = np.empty(len(t))
    p = np.empty(len(t))
    m[0] = m_init
    p[0] = p_init

    transcription_delay_steps = parameters.tau_m / dt
    translation_delay_steps = parameters.tau_p / dt
    for step in range(len(t) - 1):
        p_delayed = _delayed_value(p, step, transcription_delay_steps, p_init)
        m_delayed = _delayed_value(m, step, translation_delay_steps, m_init)
        transcription = parameters.k / (1 + (p_delayed / parameters.p0) ** parameters.n)
        dm = transcription - parameters.c * m[step]
        dp = parameters.a * m_delayed - parameters.b * p[step]
        m[step + 1] = m[step] + dt * dm
        p[step + 1] = p[step] + dt * dp

    return t, m, p
