"""The constrained four-spinor gauge group with seventeen skew letters."""

from pathlib import Path
from runpy import run_path

assert __debug__
here = Path(__file__).resolve().parent
cone = run_path(str(here / "ten-cone.py"))
local = run_path(str(here / "ten-grade.py"))


def check(label, s, r, axis, types):
    # Move the potential columns before all unconstrained horizontal strips.
    types = {w for w in types if w[0] <= 17}
    if not types:
        return
    m = 5 - axis - s - r
    assert m >= 2
    row = []
    for w in types:
        if m >= 3 and sum(w[m - 3 : m]) + s + 3 * r < 20:
            continue
        fourth = w[m - 2] + s + r
        pair = sum(w[m - 2 : m]) + s + 2 * r
        assert fourth <= 6 and pair <= 11
        row.append((fourth, pair))
    print(label, s, r, len(types), len(row), *map(max, zip(*row)))


for qc in range(0, 9, 2):
    for r in range(qc // 4 + 1):
        s = qc // 2 - 2 * r
        for add, axis, label in ((0, 1, "axis"), (0, 0, "H1"), (1, 0, "H0")):
            W = set()
            for beta, _, x in cone["bounds"](s, r, 16 + add, 17, (0,) * 5, axis):
                if (axis and x[3] >= 5) or (not axis and add != (beta < 0)):
                    continue
                W.update(cone["attach"](x, qc))
            check(label, s, r, axis, W)
        n = 17 - qc
        W = local["free"](n, False) & local["free"](n, True)
        check("local", s, r, 0, W)
for n in range(1, 11, 2):
    assert not local["free"](n, True)
