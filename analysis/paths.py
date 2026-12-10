"""Portable paths for external data and regenerable analysis outputs."""
import os
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
DATA_ROOT = Path(os.environ.get("PICN_DATA_ROOT", ROOT / "inputs")).resolve()
RESULTS = Path(os.environ.get("PICN_RESULTS", ROOT / "results")).resolve()
