"""Save completed scan points and reanalyze their archived data."""

import argparse
import csv
from dataclasses import asdict
from datetime import datetime
import json
from math import prod
from pathlib import Path

import numpy as np

if not __package__:
    from project_paths import enable_direct_execution

    enable_direct_execution()

from src.single_cell import dde_analysis as analysis
from src.single_cell.dde import DEFAULT_PARAMETERS, ModelParameters, equilibrium
from src.single_cell.reaction_chain import CHAIN_SOLVER_OPTIONS
from experiments.wp1_single_cell.lewis2003.project_paths import RESULTS_DIR, latest_scan_summary


DEFAULT_REFERENCE_TRANSLATION_RATE = 4.5
ARCHIVE_VERSION = 2
TRACE_INTERVAL = 0.1  # min


def find_scan_summary(source, name, legacy_filename):
    """Resolve a scan directory, a summary path, or the latest complete run."""
    if source is not None:
        return source / "summary.csv" if source.is_dir() else source
    return latest_scan_summary(name) or (RESULTS_DIR / legacy_filename)


def load_scan_reference(csv_path, *, fallback_a0=DEFAULT_REFERENCE_TRANSLATION_RATE):
    """Read the model and translation scale recorded for a scan summary."""
    metadata_path = csv_path.with_name("run.json")
    if not metadata_path.is_file():
        return fallback_a0, DEFAULT_PARAMETERS
    metadata = json.loads(metadata_path.read_text(encoding="utf-8"))
    return metadata["reference_translation_rate"], ModelParameters(**metadata["reference_parameters"])


def _timestamp():
    return datetime.now().strftime("%Y%m%d_%H%M%S_%f")


def _write_csv(path, rows):
    temporary = path.with_suffix(".tmp")
    with temporary.open("w", encoding="utf-8", newline="") as output:
        writer = csv.DictWriter(output, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    temporary.replace(path)


def _model_columns(metadata):
    if metadata.get("model") == "chain":
        return {"model": "chain", **metadata["chain_settings"]}
    return {}


class ScanArchive:
    """Write one archive per scan, with each point committed independently."""

    def __init__(
        self, name, grid, *, a0, dt, t_max, transient, min_time, initial_cycles,
        reference_parameters=DEFAULT_PARAMETERS, results_dir=RESULTS_DIR, chain_settings=None,
    ):
        self.directory = Path(results_dir) / f"{name}_{_timestamp()}"
        self.directory.mkdir(parents=True)
        self.stride = max(1, round(TRACE_INTERVAL / dt))
        self.time = None
        self.rows = []
        self.point_count = prod(len(values) for values in grid.values())
        metadata = {
            "archive_version": ARCHIVE_VERSION,
            "classifier_version": analysis.CLASSIFIER_VERSION,
            "grid": {name: list(map(float, values)) for name, values in grid.items()},
            "point_count": self.point_count,
            "reference_translation_rate": a0,
            "reference_parameters": asdict(reference_parameters),
            "initial_history": {"m_init": 0, "p_init": 0},
            "dt": dt,
            "t_max": t_max,
            "min_time": min_time,
            "initial_cycles": initial_cycles,
            "trace_stride": self.stride,
            "trace_interval": dt * self.stride,
            "analysis": {
                "transient": transient,
                "amp_rtol": analysis.DEFAULT_AMP_RTOL,
                "amp_atol": analysis.DEFAULT_AMP_ATOL,
                "peak_rtol": analysis.DEFAULT_PEAK_RTOL,
                "drift_tol": analysis.DEFAULT_DRIFT_TOL,
                "period_cv_tol": analysis.DEFAULT_PERIOD_CV_TOL,
                "min_tail_cycles": analysis.MIN_TAIL_CYCLES,
                "max_last_peak_gap": analysis.MAX_LAST_PEAK_GAP,
                "tail_time": analysis.DEFAULT_TAIL_TIME,
                "tail_delay_factor": analysis.TAIL_DELAY_FACTOR,
            },
        }
        if chain_settings is None:
            metadata.update(model="dde", solver={"method": "Euler"})
        else:
            metadata.update(model="chain", chain_settings=asdict(chain_settings), solver=CHAIN_SOLVER_OPTIONS)
        self.model_columns = _model_columns(metadata)
        (self.directory / "run.json").write_text(json.dumps(metadata, indent=2) + "\n", encoding="utf-8")

    def record(self, coordinates, parameters, t, m, p, features, metrics):
        """Commit the traces and features of one completed simulation."""
        if len(self.rows) >= self.point_count:
            raise ValueError("the scan grid is already complete")
        coordinates = {name: float(value) for name, value in coordinates.items()}
        sample_time = t[::self.stride]
        if self.time is not None:
            overlap = min(len(self.time), len(sample_time))
            if not np.array_equal(self.time[:overlap], sample_time[:overlap]):
                raise ValueError("all points in a scan must share the same sampling grid")
        if self.time is None or len(sample_time) > len(self.time):
            temporary = self.directory / "time.tmp"
            with temporary.open("wb") as output:
                np.save(output, sample_time, allow_pickle=False)
            temporary.replace(self.directory / "time.npy")
            self.time = sample_time.copy()

        path = self.directory / f"point_{len(self.rows):05d}.npz"
        temporary = path.with_suffix(".tmp")
        arrays = {
            "coordinates": json.dumps(coordinates),
            "parameters": json.dumps({name: float(value) for name, value in asdict(parameters).items()}),
            "simulation_time": metrics["simulation_time"],
            "attempts": metrics["attempts"],
            "m": m[::self.stride],
            "p": p[::self.stride],
        }
        for signal, signal_features in features.items():
            arrays.update({f"{signal}_{name}": value for name, value in signal_features.items()})
        with temporary.open("wb") as output:
            np.savez_compressed(output, **arrays)
        temporary.replace(path)
        self.rows.append({**coordinates, **self.model_columns, **metrics})

    def finish(self):
        """Write the original summary once all planned points are complete."""
        if len(self.rows) != self.point_count or not self.rows:
            raise ValueError("cannot write the original summary before all scan points are complete")
        path = self.directory / "summary.csv"
        _write_csv(path, self.rows)
        return path


def _saved_features(data, signal):
    prefix = f"{signal}_"
    return {name.removeprefix(prefix): data[name] for name in data.files if name.startswith(prefix)}


def reanalyze_scan(
    run_dir, *, from_traces=False, transient=None, amp_rtol=None, amp_atol=None,
    drift_tol=None, period_cv_tol=None,
):
    """Write a new protein summary from the completed points of a scan archive."""
    run_dir = Path(run_dir)
    metadata = json.loads((run_dir / "run.json").read_text(encoding="utf-8"))
    archive_version = metadata["archive_version"]
    if archive_version not in (1, ARCHIVE_VERSION):
        raise ValueError(f"unsupported scan archive version {archive_version}")
    points = sorted(run_dir.glob("point_*.npz"))
    if not points:
        raise ValueError("the scan archive contains no completed points")
    if not from_traces and any(value is not None for value in (transient, amp_rtol, amp_atol)):
        raise ValueError("changing the transient or amplitude floor requires --from-traces")

    legacy_features = archive_version == 1 and not from_traces
    settings = metadata["analysis"].copy()
    if archive_version == 1 and from_traces:
        settings.update(transient=analysis.DEFAULT_TRANSIENT, drift_tol=analysis.DEFAULT_DRIFT_TOL)
    transient = settings["transient"] if transient is None else transient
    amp_rtol = settings["amp_rtol"] if amp_rtol is None else amp_rtol
    amp_atol = settings["amp_atol"] if amp_atol is None else amp_atol
    drift_tol = settings["drift_tol"] if drift_tol is None else drift_tol
    period_cv_tol = settings["period_cv_tol"] if period_cv_tol is None else period_cv_tol
    if from_traces:
        t = np.load(run_dir / "time.npy", allow_pickle=False)

    rows = []
    model_columns = _model_columns(metadata)
    for point in points:
        with np.load(point, allow_pickle=False) as data:
            coordinates = json.loads(data["coordinates"].item())
            if legacy_features:
                metrics = analysis.classify_oscillation_v1(
                    _saved_features(data, "protein"), drift_tol, period_cv_tol=period_cv_tol,
                )
            else:
                if from_traces:
                    parameters = ModelParameters(**json.loads(data["parameters"].item()))
                    m, p = data["m"], data["p"]
                    tau = parameters.tau_m + parameters.tau_p
                    tail_time = max(
                        settings.get("tail_time", analysis.DEFAULT_TAIL_TIME),
                        settings.get("tail_delay_factor", analysis.TAIL_DELAY_FACTOR) * tau,
                    )
                    features = analysis.extract_simulation_features(
                        t[:len(p)], m, p, steady_levels=equilibrium(parameters), tail_time=tail_time,
                        transient=transient, amp_rtol=amp_rtol, amp_atol=amp_atol,
                        peak_rtol=settings.get("peak_rtol", analysis.DEFAULT_PEAK_RTOL),
                    )
                else:
                    features = {signal: _saved_features(data, signal) for signal in ("mrna", "protein")}
                metrics = analysis.classify_oscillation(
                    features["protein"], drift_tol, period_cv_tol=period_cv_tol, mrna_features=features["mrna"],
                )
                if archive_version == 1:
                    metrics.update(simulation_time=metadata["t_max"], attempts=1)
                else:
                    metrics.update(simulation_time=data["simulation_time"].item(), attempts=data["attempts"].item())
        rows.append({**coordinates, **model_columns, **metrics})

    path = run_dir / f"summary_reanalyzed_{_timestamp()}.csv"
    _write_csv(path, rows)
    return path


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("run_dir", type=Path, help="scan archive directory containing run.json")
    parser.add_argument("--from-traces", action="store_true", help="extract features again from sampled traces")
    parser.add_argument("--transient", type=float, help="transient cutoff in minutes when using --from-traces")
    parser.add_argument("--amp-rtol", type=float, help="relative amplitude floor when using --from-traces")
    parser.add_argument("--amp-atol", type=float, help="absolute amplitude floor when using --from-traces")
    parser.add_argument("--drift-tol", type=float, help="override the recorded amplitude stability threshold")
    parser.add_argument("--period-cv-tol", type=float, help="override the recorded period stability threshold")
    args = parser.parse_args()

    try:
        path = reanalyze_scan(
            args.run_dir, from_traces=args.from_traces, transient=args.transient,
            amp_rtol=args.amp_rtol, amp_atol=args.amp_atol,
            drift_tol=args.drift_tol, period_cv_tol=args.period_cv_tol,
        )
    except (OSError, ValueError) as error:
        parser.error(str(error))
    print(f"Wrote {path}")


if __name__ == "__main__":
    main()
