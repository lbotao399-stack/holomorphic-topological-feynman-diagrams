"""Small profiles with a repeated degree, after the three-slot test."""

from contextlib import redirect_stdout
from io import StringIO
from pathlib import Path
from runpy import run_path
from itertools import product, combinations_with_replacement

with redirect_stdout(StringIO()):
    mod = run_path(str(Path(__file__).with_name("one-sixth.py")))
profiles, opts, rest = [mod[k] for k in ("profiles", "options", "rest")]
remaining = {}
targets = set()
for k, cs, f, b, sigma in profiles():
    if k <= 3 or sigma < 7 or sum(d > 1 for d in cs) < 2 or cs == (2, 2, 2, 2):
        continue
    if (
        cs
        not in (
            (1, 1, 2, 4),
            (1, 1, 2, 5),
            (1, 1, 3, 3),
            (1, 1, 3, 4),
            (1, 1, 4, 4),
            (2, 2, 2, 3),
            (1, 1, 1, 2, 2),
        )
        or sigma > 8
    ):
        remaining.setdefault(sigma, []).append(
            "".join(map(str, cs)) + "-" + str(f) + str(b)
        )
        continue
    assert not list(opts("tangent", cs, 5))
    for ts in opts("tangent", cs, 4):
        assert (1, 0, 2, "Z") in ts or (2, 0, 3, "Z") in ts
        if rest(cs, ts):
            assert cs == (1, 1, 1, 2, 2)
    for kind in ("transverse", "cusp"):
        assert not list(opts(kind, cs, 4))
        for ts in opts(kind, cs, 3):
            rem = rest(cs, ts)
            p = sum(t[1] for t in ts)
            bare = sum(cs) + 2 * len(rem) - 3 * p
            if kind == "cusp":
                if p == 0:
                    assert cs in ((1, 1, 2, 4), (1, 1, 2, 5), (1, 1, 3, 4))
                    assert len(rem) == 1 and bare <= 11
                else:
                    if not any(t[1] == 0 and t[0] not in rem and t[2] <= 5 for t in ts):
                        assert bare + 2 < 10 or cs == (1, 1, 2, 5)
            elif any(t[3] == "Z" for t in ts):
                if bare + 2 >= 10:
                    assert cs in ((1, 1, 2, 5), (2, 2, 2, 3), (1, 1, 1, 2, 2))
            else:
                assert rem == (1,)
                if not any(t[1] == 0 and t[0] != 1 for t in ts):
                    assert cs == (1, 1, 3, 4) and p == 2
                if cs != (1, 1, 3, 4) or p != 2:
                    assert 2 * sum(cs) - 14 - 2 * p + 2 - 8 + 2 * f > -5
    for (t,) in opts("smooth", cs, 1):
        rem = rest(cs, (t,))
        cap = sum(a + 2 for a in rem)
        if cap < 11:
            continue
        assert t[0] == 2
        targets.add((rem, f, b, cap))
    for ts in opts("smooth", cs, 2):
        assert cs == (1, 1, 2, 5)
print("smooth", sorted(targets))

# One nonneutral parameter of type w or v, and a quartic active test.
# Exchange via the symmetric relation before taking the pole bound.
low = [(4, 2), (3, 2), (2, 0), (2, 1), (1, 1), (0, 0)]
pairs = set()
for j, k in combinations_with_replacement(range(1, 4), 2):
    for x, y in product((0, 1), repeat=2):
        # x labels a nonneutral coefficient (w or v); y an active test.
        if (x, y) == (0, 0):
            continue  # replace by (1,1) interchanging j,k
        if j == k and x != y:
            continue  # zero
        for extra, ang in low:
            lower = 4 - 2 * (j + k) + x + y + extra
            if lower > -5 or (lower + 5) % 2:
                continue
            if j == k:
                assert j == 3 and x == y == 1 and extra == 1
            else:
                assert (j, k) == (2, 3) and extra == ang == 0 and x + y == 1
            pairs.add((j, k, x + y, extra))
print("pairs (degrees, total position, passive extra)", sorted(pairs))
for sigma in sorted(remaining):
    print("remaining", sigma, *remaining[sigma])
print("remaining profiles", sum(map(len, remaining.values())))
