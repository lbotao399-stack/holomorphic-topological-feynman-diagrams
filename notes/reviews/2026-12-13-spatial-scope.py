"""Independent topology, local convergence and rational sign checks."""

from fractions import Fraction as Q
from itertools import combinations
from math import comb, prod
from pathlib import Path
import json


here = Path(__file__).resolve().parent
source = here.parents[1] / "explore/circuit-general/source-support"


def core(d):
    paths = [[0, *range(1, d), 2*d-1], [0, *range(d, 2*d-1), 2*d-1]]
    edges = [(0, 2*d-1)] + [(j, j+d-1) for j in range(1, d)]
    for path in paths:
        edges.extend(zip(path, path[1:]))
    assert len({tuple(sorted(e)) for e in edges}) == len(edges) == 3*d
    assert all(sum(i in e for e in edges) == 3 for i in range(2*d))
    checks = 0
    for size in range(3):
        for cut in combinations(range(2*d), size):
            live = set(range(2*d)) - set(cut)
            found = {min(live)}
            for _ in range(len(live)):
                for i, j in edges:
                    if i in live and j in live and (i in found or j in found):
                        found.update((i, j))
            assert live == found
            checks += 1
    return dict(vertices=2*d, edges=len(edges), deletion_tests=checks)


def local(q, t):
    u, v, w, a, b = t
    U = (u, v, 2*q-u-v-w)
    A = (a, b, 2*q-(q-3)-w-a-b)
    if w == 0:
        return A
    assert 0 < min(*U, w) <= max(*U, w) < q
    return tuple(max(h, h+i+w-q) for h, i in zip(A, U))


def margins(n, row):
    d = n-1
    q = d+3
    left = row["solves"][0]["terms"]
    right = row["endpoint"] if n == 6 else row["solves"][1]["terms"]
    gaps = []
    for l, _ in left:
        for r, _ in right:
            for s, t, h in zip(local(q, l), local(q, r), (1, 1, 4)):
                powers = [s, t] if n == 6 else [s, h, t]
                for i in range(len(powers)):
                    for j in range(i+1, len(powers)+1):
                        gaps.append(q*(j-i)-sum(powers[i:j])-d*(j-i-1))
    assert min(gaps) > 0
    return dict(clusters=len(gaps), minimum=min(gaps))


def zeta(s):
    # Trial tails R(n)=sum_i c_i n^(-i).  Check the finite difference
    # R(n)-R(n+1)-n^(-s) after multiplying by n^p (n+1)^p.
    b = [Q(1)]
    for k in range(1, 21):
        b.append(-sum(comb(k+1, j)*b[j] for j in range(k))/(k+1))
    m = 64
    bounds = []
    for length, sign in [(20, -1), (18, 1)]:
        p = s-1+length
        c = {s-1: Q(1, s-1), s: Q(1, 2)}
        for j in range(2, length+1, 2):
            c[s-1+j] = b[j]*comb(s-2+j, j)/(s-1)
        for k in range(2*p+1):
            def coeff(i, j):
                return comb(j, k-i) if 0 <= k-i <= j else 0
            val = sum(v*(coeff(p-i, p)-coeff(p, p-i)) for i, v in c.items())
            val -= coeff(p-s, p)
            assert sign*val >= 0
        bounds.append(sum(Q(1, i**s) for i in range(1, m))
                      + sum(v/m**i for i, v in c.items()))
    assert 0 < bounds[0] < bounds[1]
    return bounds


def check(row, zs):
    n = row["n"]
    code = "six" if n == 6 else "seven"
    controls = json.loads((here/f"2026-12-13-source-support-{code}.json").read_text())
    assert row["channels"] == controls["terminal"]["channels"]
    if n == 7:
        reflected = json.loads((here/"2026-12-13-support-seven.json").read_text())
        assert row["channels"] == reflected["channels"]
    limits = [Q(0), Q(0)]
    for key, value in row["channels"].items():
        powers = [] if key == "1" else [int(x[1:]) for x in key.split("*")]
        assert sum(powers) <= 2*n-5
        for i in range(2):
            limits[i] += Q(value)*prod(zs[k][i ^ int(Q(value)<0)] for k in powers)
    lo, hi = [10**24*t for t in limits]
    cell = int(row["floor_at_10_24"])
    assert cell < lo <= hi < cell+1
    return dict(n=n, core=core(n-1), shell=margins(n, row),
                channels=len(row["channels"]), floor_at_10_24=cell)


if __name__ == "__main__":
    rows = json.loads((source/"ladder.json").read_text())
    zs = {s: zeta(s) for s in (3, 5, 7, 9)}
    print(json.dumps([check(row, zs) for row in rows if row["n"] in (6, 7)], indent=2))
