"""Classify a time series and measure its late-time oscillations."""

import numpy as np
from scipy.integrate import trapezoid
from scipy.signal import find_peaks


DEFAULT_TRANSIENT = 0.0  # min
DEFAULT_AMP_RTOL = 1e-3
DEFAULT_AMP_ATOL = 1e-6
DEFAULT_PEAK_RTOL = 1e-6
DEFAULT_DRIFT_TOL = 0.02
DEFAULT_PERIOD_CV_TOL = 0.01
DEFAULT_TAIL_TIME = 200.0  # min
TAIL_DELAY_FACTOR = 4
MIN_TAIL_CYCLES = 6
MAX_LAST_PEAK_GAP = 1.5  # median periods
CLASSIFIER_VERSION = 2


def extract_oscillation_features(
    t, x, transient=DEFAULT_TRANSIENT, amp_rtol=DEFAULT_AMP_RTOL, amp_atol=DEFAULT_AMP_ATOL,
    *, tail_time=DEFAULT_TAIL_TIME, equilibrium=None, peak_rtol=DEFAULT_PEAK_RTOL,
):
    """Extract complete cycles and statistics from the terminal time window."""
    t = np.asarray(t, dtype=float)
    x = np.asarray(x, dtype=float)
    if t.ndim != 1 or t.shape != x.shape:
        raise ValueError("t and x must be one-dimensional and have the same length")
    if not np.isfinite(t).all() or not np.isfinite(x).all():
        raise ValueError("t and x must contain only finite values")
    if np.any(t[1:] <= t[:-1]):
        raise ValueError("t must be strictly increasing")
    if not np.isfinite(transient):
        raise ValueError("transient must be finite")
    if not np.isfinite(tail_time) or tail_time <= 0:
        raise ValueError("tail_time must be finite and positive")
    if equilibrium is not None and not np.isfinite(equilibrium):
        raise ValueError("equilibrium must be finite")
    if not np.isfinite([amp_rtol, amp_atol, peak_rtol]).all() or min(amp_rtol, amp_atol, peak_rtol) < 0:
        raise ValueError("amplitude and peak tolerances must be finite and nonnegative")

    start = np.searchsorted(t, transient)
    t = t[start:]
    x = x[start:]
    if len(t) < 4:
        raise ValueError("at least four samples are required after transient")

    # Include the sample at or immediately before the requested tail boundary.
    tail_start = int(np.clip(np.searchsorted(t, t[-1] - tail_time, side="right") - 1, 0, len(t) - 2))
    tail = x[tail_start:]
    tail_t = t[tail_start:]
    mean = trapezoid(tail, tail_t) / (tail_t[-1] - tail_t[0])
    minimum, maximum = np.min(tail), np.max(tail)
    reference = mean if equilibrium is None else equilibrium
    amp_tol = max(amp_atol, amp_rtol * abs(reference))
    near_steady = max(abs(minimum - reference), abs(maximum - reference)) <= amp_tol
    if equilibrium is not None:
        near_steady = near_steady and t[-1] - t[0] >= tail_time

    peaks, properties = find_peaks(x, prominence=max(amp_atol, peak_rtol * abs(reference)))
    cycle_minimum = []
    cycle_maximum = []
    cycle_integrals = []
    for left, right in zip(peaks[:-1], peaks[1:]):
        cycle = x[left:right + 1]
        cycle_minimum.append(np.min(cycle))
        cycle_maximum.append(np.max(cycle))
        cycle_integrals.append(trapezoid(cycle, t[left:right + 1]))

    return {
        "tail_start": tail_t[0],
        "end_time": t[-1],
        "early_amplitude": np.ptp(x[:len(x) // 2]) / 2,
        "mean": mean,
        "minimum": minimum,
        "maximum": maximum,
        "amp_tol": amp_tol,
        "near_steady": near_steady,
        "equilibrium": np.nan if equilibrium is None else equilibrium,
        "peak_times": t[peaks],
        "peak_values": x[peaks],
        "peak_prominences": properties["prominences"],
        "cycle_minima": np.asarray(cycle_minimum),
        "cycle_maxima": np.asarray(cycle_maximum),
        "cycle_integrals": np.asarray(cycle_integrals),
    }


def extract_simulation_features(
    t, m, p, *, steady_levels, tail_time, transient=DEFAULT_TRANSIENT,
    amp_rtol=DEFAULT_AMP_RTOL, amp_atol=DEFAULT_AMP_ATOL, peak_rtol=DEFAULT_PEAK_RTOL,
):
    """Measure both traces against their respective equilibrium concentrations."""
    return {
        name: extract_oscillation_features(
            t, series, transient, amp_rtol, amp_atol,
            tail_time=tail_time, equilibrium=level, peak_rtol=peak_rtol,
        )
        for name, series, level in zip(("mrna", "protein"), (m, p), steady_levels)
    }


def classify_oscillation(
    features, drift_tol=DEFAULT_DRIFT_TOL, *, period_cv_tol=DEFAULT_PERIOD_CV_TOL, mrna_features=None,
):
    """Classify recent cycles, or require both terminal traces to be near equilibrium."""
    if not np.isfinite([drift_tol, period_cv_tol]).all() or min(drift_tol, period_cv_tol) < 0:
        raise ValueError("stability tolerances must be finite and nonnegative")

    minimum, maximum = features["minimum"], features["maximum"]
    observed_amplitude = (maximum - minimum) / 2
    early_amplitude = features["early_amplitude"]
    mean = features["mean"]
    peaks = features["peak_times"][-(MIN_TAIL_CYCLES + 1):]
    periods = np.diff(peaks)
    minima = features["cycle_minima"][-MIN_TAIL_CYCLES:]
    maxima = features["cycle_maxima"][-MIN_TAIL_CYCLES:]
    amplitudes = (maxima - minima) / 2
    centers = (maxima + minima) / 2
    n_cycles = len(periods)
    peak_interval = np.median(periods) if n_cycles else np.nan
    recent_peaks = n_cycles > 0 and features["end_time"] - peaks[-1] <= MAX_LAST_PEAK_GAP * peak_interval

    period_cv = np.nan
    amplitude_drift = np.nan
    center_drift = np.nan
    if n_cycles >= 2:
        period_cv = np.std(periods) / np.mean(periods)
        average_amplitude = np.mean(amplitudes)
        if average_amplitude > 0:
            amplitude_drift = np.ptp(amplitudes) / average_amplitude
            center_drift = np.ptp(centers) / average_amplitude

    trend = "unknown"
    if recent_peaks and n_cycles >= 4:
        earlier, later = np.array_split(amplitudes, 2)
        first, last = np.median(earlier), np.median(later)
        if last < (1 - drift_tol) * first:
            trend = "decaying"
        elif last > (1 + drift_tol) * first:
            trend = "growing"
        elif amplitude_drift <= drift_tol:
            trend = "stationary"

    near_steady = features["near_steady"]
    if mrna_features is not None:
        near_steady = near_steady and mrna_features["near_steady"]
    state, amplitude, period = "undetermined", np.nan, np.nan
    if near_steady:
        state, trend, amplitude = "steady_candidate", "stationary", 0.0
        reason = "near_equilibrium" if np.isfinite(features["equilibrium"]) else "flat_tail"
    elif n_cycles < MIN_TAIL_CYCLES:
        reason = "few_cycles"
    elif not recent_peaks:
        reason = "stale_peaks"
    elif np.min(amplitudes) <= features["amp_tol"]:
        reason = "small_cycles"
    elif period_cv > period_cv_tol:
        reason = "period_drift"
    elif amplitude_drift > drift_tol:
        reason = "amplitude_drift"
    elif center_drift > drift_tol:
        reason = "center_drift"
    else:
        state, trend, reason = "periodic_candidate", "stationary", "stable_cycles"
        amplitude, period = np.mean(amplitudes), np.mean(periods)
        mean = np.sum(features["cycle_integrals"][-n_cycles:]) / np.sum(periods)
        minimum, maximum = np.min(minima), np.max(maxima)

    return {
        "state": state,
        "trend": trend,
        "reason": reason,
        "n_cycles_used": n_cycles,
        "mean": mean,
        "maximum": maximum,
        "minimum": minimum,
        "amplitude": amplitude,
        "observed_amplitude": observed_amplitude,
        "relative_amplitude": amplitude / (abs(mean) + 1e-12),
        "period": period,
        "peak_interval": peak_interval,
        "period_cv": period_cv,
        "amplitude_ratio": observed_amplitude / early_amplitude if early_amplitude > 0 else np.nan,
        "amplitude_drift": amplitude_drift,
        "center_drift": center_drift,
    }


def classify_oscillation_v1(features, drift_tol=0.05, *, period_cv_tol=0.01):
    """Reproduce a version 1 summary from its saved features."""
    early_amplitude = features["early_amplitude"]
    late_amplitude = (features["maximum"] - features["minimum"]) / 2
    amp_tol = features["amp_tol"]
    mean = features["mean"]
    peak_times = features["peak_times"]
    first_tail_peak = np.searchsorted(peak_times, features["tail_start"])
    periods = np.diff(peak_times[first_tail_peak:])
    minima = features["cycle_minima"][first_tail_peak:]
    maxima = features["cycle_maxima"][first_tail_peak:]
    cycle_amplitudes = (maxima - minima) / 2

    period_cv = np.nan
    amplitude_drift = np.nan
    if len(periods) >= 3:
        period_cv = np.std(periods) / np.mean(periods)
        amplitude_drift = np.ptp(cycle_amplitudes) / np.mean(cycle_amplitudes)

    state = "undetermined"
    if late_amplitude <= amp_tol:
        state = "steady_candidate"
    elif (
        len(periods) >= 6
        and features["end_time"] - peak_times[-1] <= 1.5 * np.median(periods)
    ):
        earlier_cycles, later_cycles = np.array_split(cycle_amplitudes, 2)
        earlier_median = np.median(earlier_cycles)
        later_median = np.median(later_cycles)
        if (
            min(earlier_median, later_median) > amp_tol
            and amplitude_drift <= drift_tol
            and period_cv <= period_cv_tol
        ):
            state = "periodic_candidate"
        elif later_median < (1 - drift_tol) * earlier_median:
            state = "decaying"
        elif later_median > (1 + drift_tol) * earlier_median:
            state = "growing"

    periodic = state == "periodic_candidate"
    amplitude = np.mean(cycle_amplitudes) if periodic else late_amplitude
    return {
        "state": state,
        "mean": mean,
        "maximum": features["maximum"],
        "minimum": features["minimum"],
        "amplitude": amplitude,
        "relative_amplitude": amplitude / (abs(mean) + 1e-12),
        "period": np.mean(periods) if periodic else np.nan,
        "period_cv": period_cv,
        "amplitude_ratio": late_amplitude / early_amplitude if early_amplitude > 0 else np.nan,
        "amplitude_drift": amplitude_drift,
    }


def analyze_oscillation(
    t, x, transient=DEFAULT_TRANSIENT, amp_rtol=DEFAULT_AMP_RTOL, amp_atol=DEFAULT_AMP_ATOL,
    drift_tol=DEFAULT_DRIFT_TOL, *, period_cv_tol=DEFAULT_PERIOD_CV_TOL, tail_time=DEFAULT_TAIL_TIME,
    equilibrium=None, peak_rtol=DEFAULT_PEAK_RTOL,
):
    """Extract features and summarize late behavior with the current classifier."""
    features = extract_oscillation_features(
        t, x, transient, amp_rtol, amp_atol, tail_time=tail_time, equilibrium=equilibrium, peak_rtol=peak_rtol,
    )
    return classify_oscillation(features, drift_tol, period_cv_tol=period_cv_tol)
