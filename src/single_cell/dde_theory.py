"""Equilibrium and linear stability of the single-cell DDE."""

from dataclasses import replace

import numpy as np
from scipy.optimize import brentq

from .dde import ModelParameters, equilibrium as model_equilibrium


def equilibrium(a, k=33, b=0.23, c=0.23, p0=40, n=2):
    """Calculate the equilibrium (m*, p*)."""
    return model_equilibrium(ModelParameters(a=a, k=k, b=b, c=c, p0=p0, n=n))


def feedback_gain(a, k=33, b=0.23, c=0.23, p0=40, n=2):
    """Calculate the dimensionless feedback gain G."""
    _, p_star = equilibrium(a, k, b, c, p0, n)
    return _feedback_gain(p_star, p0, n)


def _feedback_gain(p_star, p0, n):
    hill_power = (p_star / p0)**n
    return n * hill_power / (1 + hill_power)


def hopf_point(a, k=33, b=0.23, c=0.23, p0=40, n=2):
    """Return the first critical delay and its period."""
    return _hopf_point(feedback_gain(a, k, b, c, p0, n), b, c)


def _hopf_point(gain, b, c):
    if gain <= 1:
        return np.inf, np.nan

    # Rationalize the difference to retain precision near unit gain.
    rate_sum = b**2 + c**2
    discriminant = np.hypot(b**2 - c**2, 2 * b * c * gain)
    omega_squared = 2 * (b * c)**2 * (gain - 1) * (gain + 1) / (discriminant + rate_sum)
    omega = np.sqrt(omega_squared)
    tau_h = (np.pi - np.arctan(omega / b) - np.arctan(omega / c)) / omega
    return tau_h, 2 * np.pi / omega


def _translation_theory_point(alpha, a0, parameters):
    a = a0 * alpha
    m_star, p_star = model_equilibrium(replace(parameters, a=a))
    gain = _feedback_gain(p_star, parameters.p0, parameters.n)
    tau_h, period_h = _hopf_point(gain, parameters.b, parameters.c)
    return {
        "alpha": alpha, "a": a, "m_star": m_star, "p_star": p_star,
        "feedback_gain": gain, "tau_h": tau_h, "period_h": period_h,
    }


def translation_theory(alpha_values, a0, parameters):
    """Return one equilibrium and first Hopf point per translation rate."""
    return [_translation_theory_point(alpha, a0, parameters) for alpha in alpha_values]


def translation_hopf(alpha_min, alpha_max, a0, parameters):
    """Intersect the first Hopf curve with the fixed total delay."""
    tau = parameters.tau_m + parameters.tau_p

    def delay_difference(alpha):
        return _translation_theory_point(alpha, a0, parameters)["tau_h"] - tau

    if delay_difference(alpha_min) < 0 or delay_difference(alpha_max) > 0:
        return None
    alpha_h = brentq(delay_difference, alpha_min, alpha_max)
    return alpha_h, _translation_theory_point(alpha_h, a0, parameters)["period_h"]
