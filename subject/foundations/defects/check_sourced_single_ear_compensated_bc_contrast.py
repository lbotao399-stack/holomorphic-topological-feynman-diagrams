"""Compatibility entry point for the corrected compensated-ear check."""
from pathlib import Path
import runpy
runpy.run_path(str(Path(__file__).with_name("check_rank5_physical_labels_and_compensated_ear_erratum.py")), run_name="__main__")
