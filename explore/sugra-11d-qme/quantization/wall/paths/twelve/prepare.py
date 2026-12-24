"""Paths for the independent replay, with no changes to the older calculations."""

import sys
from pathlib import Path

here = Path(__file__).resolve().parent
paths = here.parent
root = paths.parents[1]
sys.path[:0] = [
    str(here),
    str(paths / "eleven-scalar"),
    str(root / "odd" / "sextic"),
    str(root / "odd" / "quartic"),
]
