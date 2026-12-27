"""Planar endpoint of the four-loop scalar contact, bare and with one squared area.

Run with Python, python-flint, networkx, SymPy, C++20 and GMP.
"""

import os
import subprocess
import sys
from collections import defaultdict
from fractions import Fraction as F
from functools import cache
from itertools import pairwise, permutations
from math import prod
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest.mock import patch

import networkx as nx

here = Path(__file__).resolve().parent
sys.path.insert(0, str(here))
import soft_core
import soft_distinct as h
from soft_core import area, exact, gutil
from soft_sites import aut, census, flags, split
from soft_support import pieces

# Three-input class -> (four-input core representative, three successive marks).
choices = {
    3: (3, (0, 3, 8)),
    12: (12, (0, 1, 4)),
    18: (16, (1, 1, 4)),
    24: (21, (0, 1, 6)),
    27: (37, (1, 2, 5)),
}


@cache
def entry(i):
    pic, m = choices[i]
    V = h.ring.gens()
    E, C, U, W, _ = h.geo(pic, V[:9])
    return m, E, C, U, W


def edges(i, T, X):
    m, E, *_ = entry(i)
    rows = []
    times = []
    which = []
    for j, (v, u) in enumerate(E):
        slots = [r for r, g in enumerate(m) if g == j]
        path = [v] + [6 + r for r in slots] + [u]
        lengths = [T[j]] + [X[r] for r in slots] + [0]
        rows.extend(pairwise(path))
        times.extend(x - y for x, y in pairwise(lengths))
        which.extend([j] * (len(path) - 1))
    return rows, times, which


def eligible():
    hits = []
    for i, (G, E, _) in enumerate(census()):
        marks = [v for v, d in G.degree if d == 2]
        completed = nx.Graph(E)
        completed.add_edges_from((v, 9) for v in marks)
        if not nx.check_planarity(completed)[0]:
            continue
        if sum(1 + int(c == "2") for c in pieces(E, 4)) > 2:
            continue
        hits.append(i)
        rows, _, _ = edges(i, [1] * 9, [0] * 3)
        assert nx.is_isomorphic(nx.MultiGraph(rows), G)
    assert hits == list(choices)
    print("eligible", *hits, flush=True)


def route(rows, x, y):
    p = nx.shortest_path(nx.Graph(rows), x, y)
    chosen = set(pairwise(p))
    return [int(v in chosen) - int(v[::-1] in chosen) for v in rows]


def numerator(i, worker):
    """Use only the first bare derivative. The signed area derivative is route independent."""
    m, E, C, U, W = entry(i)
    V = h.ring.gens()
    rows, times, which = edges(i, V[:9], V[9:])
    assert len({frozenset(e) for e in rows}) == 12

    def current(d):
        r = route(rows, d, 8)
        return [
            U * y - sum(W(which[e], which[j]) * times[j] * z for j, z in enumerate(r))
            for e, y in enumerate(r)
        ]

    Y = list(zip(current(6), current(7), strict=True))
    ff, flag = flags(rows)

    def incoming(k):
        return tuple(x if k % 2 else -x for x in Y[k // 2])

    areas = [h.div(area(incoming(a), incoming(b)), U) for a, b, c in ff]

    def sgn(p):
        v = int(p(*([9] * 9 + [5, 3, 2])))
        assert v
        return 1 if v > 0 else -1

    signs = list(map(sgn, areas))
    assert sum(a * b for a, b in zip(areas, signs, strict=True)) == U
    S = sum(a * a for a in areas)

    def flux(j, Q):
        # Route to mark 6 starting at the tail of j. The new source enters j
        # from the opposite end of its tail segment.
        r = route(rows, rows[j][0], 6)

        def delta(k):
            return r[k // 2] if k % 2 else int(k // 2 == j) - r[k // 2]

        return sum(
            s * (delta(a) * area(Q, incoming(b)) - delta(b) * area(Q, incoming(a)))
            for s, (a, b, c) in zip(signs, ff, strict=True)
        )

    jets = h.position_jets(m, E, C, worker)
    f = h.ring.constant(0)
    for n, Q in enumerate(h.q0):
        soft = [t * area(Q, y) for t, y in zip(times, Y, strict=True)]
        # The derivative of the bare numerator is linear in the cycle column.
        assert not sum(
            jets[9 * g + 3 * n] * s for g, s in zip(which, soft, strict=True)
        )
        for j, g in enumerate(which):
            f.iadd(jets[9 * g + 3 * n] * soft[j] * flux(j, Q))
    f *= -2 * flag * prod(signs)
    assert f.total_degree() == 18 and S.total_degree() == 8
    print("class", i, "numerators", len(f), len(S), flush=True)
    return f, S


def direct(i, T, X, part):
    """Recompute the twelve thirteen-edge determinants with the original balanced shift."""
    rows, times, _ = edges(i, T, X)
    total = 0
    square = None
    for j in range(12):
        H = split(rows, j)
        t = times + [times[j] // part]
        t[j] -= t[-1]
        assert min(t) > 0
        with patch.object(soft_core, "graphs", [{"chains": H}]):
            s = soft_core.Soft(0, t)
        for w in permutations((1, 2, 3)):

            def eval_at(tau, w=w, s=s):
                p = [(-2 * tau, -tau), (1, 0), (0, 1), (2 * tau - 1, tau - 1)]
                return s.factors(s.flow([p[r] for r in (*w, 0)]))

            p0, z0 = eval_at(0)
            assert not p0 and not z0[-1] and all(z0[:-1]) and sum(map(abs, z0)) == s.U
            if square is None:
                square = sum(v * v for v in z0)
            assert square == sum(v * v for v in z0)
            b, z = eval_at(1)
            first = exact(8 * (b - eval_at(-1)[0]) - eval_at(2)[0] + eval_at(-2)[0], 12)
            signs = [1 if x > 0 else -1 for x in z0[:-1]]
            deriv = sum(
                x * (y - u) for x, y, u in zip(signs, z[:-1], z0[:-1], strict=True)
            )
            total += (
                h.sign((*w, 0))
                * s.shuffle
                * times[j]
                * first
                * z[-1]
                * prod(signs)
                * deriv
            )
    return total, square


def columns(i, p, jac):
    """Dehomogenize at T8=1, keeping each position power separate."""
    m = choices[i][1]
    by = defaultdict(dict)
    degree = p.total_degree()
    for raw, w in p.terms():
        k = list(map(int, raw))
        assert sum(k) == degree
        for j, e in enumerate(m):
            k[e] += k[9 + j]
        x, y, z = k[9:]
        if m[0] == m[1]:
            x += y + int(jac)
        by[x, y, z][tuple(k[:8])] = int(w)
    assert sum(map(len, by.values())) == len(p)
    return {k: h.sm.from_dict(v) for k, v in by.items()}


def oracle(i, f, S, T):
    """Integrate ordinary powers in absolute positions, removing the three length factors."""
    m = choices[i][1]
    params = dict(enumerate(T))
    p = f.subs(params) * S.subs(params)
    ans = F()
    for k, v in p.terms():
        x, y, z = map(int, k[9:])
        den = (y + 1) * (z + 1) * (x + y + 2 if m[0] == m[1] else x + 1)
        ans += F(
            int(v) * prod(T[e] ** a for e, a in zip(m, (x, y, z), strict=True)), den
        )
    return ans


def strict(i, c, d):
    _, E, *_ = entry(i)
    _, heights = gutil.subset_table(tuple(E))
    m = choices[i][1]
    off = [1 + m.count(j) for j in range(9)]
    groups = []
    for mask in range(1, 511):
        S = [j for j in range(9) if mask >> j & 1]
        n = heights[mask]
        if n and all(heights[mask ^ (1 << j)] < n for j in S):
            groups.append((S, n))
    for k, b in c.terms():
        a = [int(v) + l for v, l in zip(k, off[:8], strict=True)]
        a.append(d - sum(a))
        assert off[8] <= a[8] and 4 * max(a) < d
        assert all(4 * sum(a[j] for j in sub) > d * n for sub, n in groups), (k, a)
        yield tuple(a), int(b)


@cache
def factor(i, j, b, f, pole):
    def g(q):
        return soft_core.gamma(q)[0]

    l = i + j - pole
    return (
        g(pole - i)
        * g(pole - j)
        / g(2 * pole - i - j)
        * g(l)
        * g(b)
        * g(f)
        / g(l + b + f)
    )


def tetra(rows, q):
    """Collapse the two parallel edges and both series edges before summing."""
    by = defaultdict(F)
    for (a, b, c, d, e, f, h1, i, j), v in rows:
        w = i + j + b + f - q
        by[(a, w, c), (d, h1, e)] += v * factor(i, j, b, f, q)
    out = [F(), F()]
    for k, v in by.items():
        if v:
            x, y = soft_core.odd_three_point.tetrahedron(*k, q)
            out[0] += v * x
            out[1] += v * y
    return out


def moments(i, f, S, d):
    P = columns(i, f, True)
    Q = columns(i, S, False)
    weights, den = h.moments(P, Q)
    c = h.sm.constant(0)
    for k, v in weights.items():
        c.iadd(P[k] * Q[k] * v)
    del P, Q
    for T in ([2, 3, 5, 7, 11, 13, 17, 19, 1], [19, 2, 4, 6, 5, 3, 7, 8, 1]):
        assert F(int(c(*T[:8])), den) == oracle(i, f, S, T)
    m = choices[i][1]
    rows, _, _ = edges(i, [1] * 9, [0] * 3)
    sym = aut(nx.MultiGraph(rows))
    if i == 3:
        res = tetra(strict(i, c, d), F(d, 4))
    else:
        off = [1 + m.count(j) for j in range(9)]
        assert sum(1 for _ in strict(i, c, d)) == len(c)
        with h.Collector(False, total=d) as coll:
            assert coll.add(c, list(range(8)), off, 8) == len(c)
            res = coll.integral()
    out = tuple(F(str(y)) / (4 * sym * den) for y in res)
    print(
        "moment",
        i,
        d,
        "aut",
        sym,
        "settings",
        len(c),
        "checks",
        2,
        "value",
        *out,
        flush=True,
    )
    return out


def get(i, worker):
    f, S = numerator(i, worker)
    for T, X, part in (
        (list(range(20, 38, 2)), [10, 6, 4], 2),
        ([42, 57, 33, 27, 48, 45, 36, 51, 60], [24, 15, 6], 3),
    ):
        assert direct(i, T, X, part) == (int(f(*T, *X)), int(S(*T, *X)))
    return moments(i, f, h.ring.constant(1), 30) + moments(i, f, S, 38)


def main():
    eligible()
    with TemporaryDirectory() as tmp:
        worker = Path(tmp) / "jets"
        cmd = [
            os.environ.get("CXX", "c++"),
            "-O3",
            "-std=c++20",
            "-pthread",
            "-ftrapv",
            str(here / "soft_distinct.cpp"),
        ]
        if sys.platform == "darwin":
            cmd += ["-I/opt/homebrew/include", "-L/opt/homebrew/lib"]
        subprocess.run([*cmd, "-lgmpxx", "-lgmp", "-o", worker], check=True)
        res = [get(i, worker) for i in choices]
    print("total", *map(sum, zip(*res, strict=True)))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    main()
