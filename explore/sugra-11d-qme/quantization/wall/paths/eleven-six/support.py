"""Degree-twenty-one generators after imposing translations."""

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "eleven-scalar"))
from hooks import P, study, support

if not __debug__:
    raise RuntimeError("Enable assertions")

shapes = support(21, 8)
assert all(w[-1] >= 1 for w in shapes)
top = sorted(w for w in shapes if w[0] == 8)
values = [study(21, w) for w in top]
assert len(top) == 21 and tuple(map(sum, zip(*values))) == (0, 16, 16, 0)
print("degree 21 prime", P, "shapes", len(shapes), "width 8", len(top))
print("incoming, middle, outgoing, second", *map(sum, zip(*values)))
