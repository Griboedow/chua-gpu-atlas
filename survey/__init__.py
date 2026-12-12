"""Finite-time scans, reference integrations and reports for Chua’s circuit."""
from pathlib import Path

DIRECTORY = Path(__file__).resolve().parent
CENTERS = DIRECTORY / "centers.json"
KERNELS = DIRECTORY / "kernels.cl"
OUTPUTS = DIRECTORY.parent / "outputs"
