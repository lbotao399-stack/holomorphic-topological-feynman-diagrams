"""Coverage of the action tests by ordinary letter types."""

import sys
from pathlib import Path

here = Path(__file__).resolve().parent
sys.path.insert(0, str(here.parent))
from shear8 import one, scalar
from straighten import partitions
from two8 import two

for q, f, expected in [
    (20, two, (226, 4, 8, 12)),
    (21, one, (122, 8, 8, 0)),
    (22, scalar, (73, 10, 8, 0)),
]:
    s = [u for u in partitions(q) if f(u)]
    report = (
        len(s),
        min(u[0] for u in s),
        max(map(len, s)),
        sum(len(u) >= 3 and u[2] >= 5 for u in s),
    )
    assert report == expected
    print("support", q, *report)
