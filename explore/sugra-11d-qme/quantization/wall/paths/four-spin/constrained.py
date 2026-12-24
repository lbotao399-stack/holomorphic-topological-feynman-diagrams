"""The two point gauge groups entering the last constrained comparison."""

import sys
from pathlib import Path
from runpy import run_path

assert __debug__
here = Path(sys.argv.pop()) if len(sys.argv) > 1 else Path(__file__).parent
source = run_path(str(here / "ten-cone.py"))

for add, axis in ((0, 0), (0, 1), (1, 0)):
    for s, r in ((0, 0), (1, 0), (2, 0), (0, 1)):
        W = set()
        profiles = 0
        for b, _, x in source["bounds"](s, r, 13 + add, 17, (0,) * 5, axis):
            if (axis and x[3] >= 5) or (not axis and add != (b < 0)):
                continue
            assert x[14][0] == 0
            profiles += 1
            W.update(source["attach"](x, 2 * s + 4 * r))
        assert len(W) == (0 if add or r or s == 2 else 4 if s else 42)
        width = max((w[0] for w in W), default=0)
        assert width <= (3 if s else 5)
        print("cone", 13 + add, axis, s, r, profiles, len(W), width)

local = run_path(str(here / "ten-grade.py"))
for n, size, limit in ((14, 43, 7), (12, 29, 6), (10, 10, 4)):
    W = local["free"](n, False) & local["free"](n, True)
    assert len(W) == size and max(v[0] for v in W) == limit
    print("local", n, size, limit)
for n in range(0, 10, 2):
    assert not local["free"](n, True)
