"""Fibre list and marked input types at tangent-conic length six."""

from collections import Counter
from contextlib import redirect_stdout
from fractions import Fraction
from io import StringIO
from itertools import combinations_with_replacement
from pathlib import Path
from runpy import run_path

with redirect_stdout(StringIO()):
    src = run_path(str(Path(__file__).with_name("one-marker.py")))
profiles, rest, options = [src[k] for k in ("profiles", "rest", "options")]

counts = Counter()
generic = set()
active = set()
nodes = set()
currents = set()
cusp = set()
for k, cs, f, b, sigma in profiles():
    if k < 3 or sigma != 6:
        continue
    counts[k] += 1
    for (v,) in options("smooth", cs, 1):
        rem = rest(cs, (v,))
        cap = sum(t + 2 for t in rem)
        if cap >= 11:
            assert v[0] == 2
            generic.add((rem, f, b, cap))
            assert 1 in rem or 2 in rem or rem == (3, 4)
            if 2 in rem and cap >= 12:
                assert f == 0 and (cap == 12 or rem == (1, 1, 1, 2))
                active.add((rem, b, cap))
    for ts in options("smooth", cs, 2):
        rem = rest(cs, ts)
        nodes.add((cs, rem))
        assert rem in ((1,), (2,))
    for kind in ("tangent", "cusp", "transverse"):
        assert not any(options(kind, cs, 5))
        for ts in options(kind, cs, 4):
            if kind != "tangent":
                assert cs == (1, 2, 2, 3)
                if kind == "transverse":
                    assert (1, 0, 1, "Y") in ts and (2, 1, 0, "Z") in ts
                else:
                    assert (1, 0, 2, "Z") in ts
                continue
            rem = rest(cs, ts)
            if (1, 0, 2, "Z") in ts and (1, 0, 1, "Y") in ts:
                if rem:
                    assert rem == (1,)
                    weights = sum(t[0] - 3 * t[1] for t in ts)
                    if weights + 5 >= 10:
                        assert (2, 0, 3, "Z") in ts and (2, 0, 2, "Y") in ts
            else:
                assert cs in ((1, 2, 2, 3), (1, 2, 2, 2))
    if cs == (2, 3, 4):
        continue
    for ts in options("cusp", cs, 3):
        rem = rest(cs, ts)
        cap = sum(t[0] - 3 * t[1] for t in ts) + sum(d + 2 for d in rem)
        if cap >= 10:
            assert cap == 10 and len(rem) == 1 and all(t[1] == 0 for t in ts)
            cusp.add((cs, rem))
        if not any(t[1] == 0 and t[2] <= 5 and t[0] not in rem for t in ts):
            assert rem == (1,) and (1, 0, 2, "Z") in ts
            assert sum(t[0] - 3 * t[1] for t in ts) + 5 < 10
    for ts in options("transverse", cs, 3):
        rem = rest(cs, ts)
        assert any(t[3] == "Y" and t[1] == 0 for t in ts)
        if all(t[3] == "Y" for t in ts):
            p = sum(t[1] for t in ts)
            if not rem:
                assert 2 * sum(cs) - 14 - 2 * p > -5
            else:
                assert len(rem) == 1
                assert any(t[3] == "Y" and t[1] == 0 and t[0] not in rem for t in ts)
                currents.add((sum(cs), rem[0], p, f, b))
        else:
            h = sum(t[0] - 3 * t[1] for t in ts) + sum(e + 2 for e in rem)
            if len(rem) == 2:
                assert rem == (1, 1) and (2, 0, 2, "Y") in ts and (2, 1, 0, "Z") in ts
                assert h < 10
            else:
                assert h + 2 < 10
print("profiles", sorted(counts.items()))
print("generic", sorted(generic))
print("active", sorted(active))
print("node", sorted(nodes))
print("cusp", sorted(cusp))
print("three currents", sorted(currents))

linear = [(4, 1), (3, 1), (2, 0)]
quadratic = [(4, 2), (3, 2), (2, 0), (2, 1), (1, 1), (0, 0)]
low = Counter()
for cost, degree, p, f, b in currents:
    for j in range(1, degree + 4):
        for a in range(j + 1):
            for d in range(j - a + 1):
                if a + d > 1:
                    continue
                if degree == 1 and j == 3 and a:
                    continue
                spill = 2 if degree == 1 and j <= 2 and a else 0
                for v in combinations_with_replacement(linear, f):
                    for g in combinations_with_replacement(quadratic, b):
                        extra = sum(i for i, _ in v + g)
                        number = (
                            2 * cost
                            - 14
                            - 2 * p
                            + 2
                            - 2 * j
                            + 2 * a
                            + d
                            + extra
                            - spill
                        )
                        if number > -5:
                            continue
                        cap = sum(i for _, i in v + g)
                        assert j in (4, 5) and cap < j
                        if a and (number + 5) % 2 == 0:
                            assert (
                                degree == 2
                                and p == 1
                                and j == 5
                                and g == ((1, 1), (0, 0))
                            )
                        low[(cost, degree, j, p)] += 1
print("rotation cases", sorted(low.items()))
print("active replacement", 1 - Fraction(6, 17))

# Projected quintic tests, before and after the frame action.
poles = []
regular_max = 0
for frame in (0, 1):
    for p, j, r in ((p, j, r) for p in (0, 1) for j in range(1, 6) for r in range(3)):
        for pair in combinations_with_replacement(quadratic, 2):
            t = sum(y in ((2, 1), (1, 1), (0, 0)) for y in pair)
            H = 10 + t
            W = 5 + frame + sum(i for i, _ in pair) + 2 * t
            h = H - (6 - 3 * p + 5 - j)
            for Jpower in range(h // 2 + 1):
                Cpower = h - 2 * Jpower
                twice_c = W + 3 + 4 * p - (4 - r) - 2 * (Cpower + Jpower)
                if twice_c % 2:
                    continue
                cpower = twice_c // 2
                if frame and r == 2 and cpower < 0:
                    poles.append((p, j, pair, cpower, Cpower, Jpower, H, W))
                Wlift = W + 2 * max(0, -cpower, 1 if W < 10 else 0)
                assert 10 <= Wlift <= 15
                regular_max = max(regular_max, Wlift)
assert poles == [(1, 5, ((1, 1), (0, 0)), -1, 9, 0, 12, 11)]
print("third-position pole", poles)
print("maximum regular W", regular_max)
