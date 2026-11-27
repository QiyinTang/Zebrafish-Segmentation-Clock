"""Locate the shared project and its scan outputs for Lewis entry points."""

from pathlib import Path
import sys


PROJECT_ROOT = Path(__file__).resolve().parents[3]
RESULTS_DIR = PROJECT_ROOT / "results" / "local" / "lewis2003"
SHARED_RESULTS_DIR = PROJECT_ROOT / "results" / "statistics" / "lewis2003"


def enable_direct_execution():
    """Make the project packages importable when a script is run by file path."""
    sys.path.insert(0, str(PROJECT_ROOT))


def latest_scan_summary(prefix):
    summaries = (
        path for root in (RESULTS_DIR, SHARED_RESULTS_DIR)
        for path in root.glob(f"{prefix}_*/summary.csv")
    )
    return max(summaries, key=lambda path: path.parent.name, default=None)
