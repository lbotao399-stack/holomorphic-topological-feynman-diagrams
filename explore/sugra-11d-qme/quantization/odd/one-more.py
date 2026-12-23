"""The two repeated quintic top maps and four cost-ten profiles."""

from contextlib import redirect_stdout
from fractions import Fraction
from io import StringIO
from itertools import product
from pathlib import Path
from runpy import run_path

path = Path(__file__).with_name
with redirect_stdout(StringIO()):
    src = run_path(str(path("one-repeat.py")))
remaining = src["remaining"]
for d in (3, 4):
    remaining[7].remove("122" + str(d) + ("-10" if d == 3 else "-01"))
for tag in ("1126", "1135", "1333", "2224"):
    remaining[8].remove(tag + "-00")
for sigma in sorted(remaining):
    print("remaining", sigma, *remaining[sigma])
print("remaining profiles", sum(map(len, remaining.values())))

# Coefficients of V_j in the T column, divided by coefficients of U_j in E.
ratios = [
    tuple(Fraction(3 * (4 * j - 3), 9 + sign * j) for sign in (-1, 1))
    for j in (1, 2, 3)
]
assert len({i / j for i, j in ratios}) == 3
print("cross ratios", *(i / j for i, j in ratios))


# All negative c powers in the two projected quintic tests.
for d in (3, 4):
    low = [(0, 2), (0, 3), (0, 4)] + ([(1, 2), (1, 3), (1, 4)] if d == 4 else [])
    for (t, w), p, j, r, frame in product(low, (0, 1), range(1, 6), range(3), (0, 1)):
        H, W = 10 + t, 5 + frame + w
        h = H - ((3 + d) - 3 * p + 5 - j)
        for jpower in range(h // 2 + 1):
            cpowertwo = W + 3 + 4 * p - (4 - r) - 2 * (h - jpower)
            if cpowertwo % 2:
                continue
            if frame and r == 2:
                assert cpowertwo >= 0
            if frame and cpowertwo < 0:
                assert j > 1
            lifted = W + 2 * max(0, -cpowertwo // 2, 1 if W < 8 else 0)
            assert 8 <= lifted <= 12
print("quintic angular and lift bounds verified")

mod = run_path(str(path("one-block.py")))
build, rank = [mod[k] for k in ("build", "rank")]
for prime in (1009, 1013):
    build.__globals__["prime"] = prime
    print("prime", prime)
    for d in (3, 4):
        cs = (1, 2, 2, d)
        print(cs, "four fields. H W dimension rank deficit")
        first = build(cs)
        for H, W in product(range(10, d + 8), range(8, 11)):
            rank(first, H, W)
        print("omitting the transverse triples and cusp rows j=1,2")
        partial = build(cs, partial=3)
        for H, W in product(range(10, d + 8), range(8, 13)):
            rank(partial, H, W, partial=True)
