"""Exact Stokes signs on finite boxes and moving-momentum cut limits."""

from collections import Counter
from fractions import Fraction as F
from itertools import combinations, permutations
from math import factorial, prod
from random import Random

import sympy as sp
from sympy.polys.domains import QQ

from verify_marked import Graph, bv, polygon, theta
from check_closed import omega_kappa_parts
from check_faces import KD, DS

POINTS = ((2, 3), (-11, 17), (31, 23), (41, -59))


def current(t, points):
    return tuple(
        -F(sum(v * p[i] for p, v in zip(points, t, strict=True)), sum(t))
        for i in (0, 1)
    )


def triangle(vertices, points, word):
    (x, y), (u, v), (w, z) = vertices
    det = (u - x) * (z - y) - (w - x) * (v - y)
    terms = {(0, 0, 0): F(1)}
    for e, i in word:
        new = Counter()
        for powers, coeff in terms.items():
            for j, q in enumerate(vertices):
                key = list(powers)
                key[j] += 1
                new[tuple(key)] += coeff * (points[e][i] + q[i])
        terms = new
    return (
        det
        * sum(c * prod(map(factorial, key)) for key, c in terms.items())
        / factorial(len(word) + 2)
    )


def box(points, word, lower, upper):
    totals = [F(0)] * 4
    for j, f in permutations(range(4), 2):
        a, b = [i for i in range(4) if i not in (j, f)]
        vertices = []
        for x, y in ((0, 0), (1, 0), (1, 1), (0, 1)):
            times = list(lower)
            times[f] = upper[f]
            times[a] = (lower, upper)[x][a]
            times[b] = (lower, upper)[y][b]
            vertices.append(current(times, points))
        v0, v1, v2, v3 = vertices
        value = triangle((v0, v1, v2), points, word) + triangle(
            (v0, v2, v3), points, word
        )
        totals[j] += (-1) ** (j + f - (j < f)) * value
    assert sum(totals) == 0
    assert all(totals)
    return totals


def finite_boxes():
    tests = 0
    for order in permutations(range(4)):
        points = tuple(POINTS[i] for i in order)
        for word in ((), ((1, 0),), ((0, 0), (3, 1)), ((0, 0), (1, 1), (2, 0))):
            limits = box(points, word, (0,) * 4, (7, 13, 11, 19))
            for j in range(4):
                vs = [tuple(-q for q in p) for i, p in enumerate(points) if i != j]
                assert limits[j] == (-1) ** j * triangle(vs, points, word)
            for lower, upper in (
                ((1,) * 4, (2,) * 4),
                ((2, 3, 1, 4), (7, 13, 11, 19)),
                ((1,) * 4, (101,) * 4),
            ):
                values = box(points, word, lower, upper)
                assert values != limits
                tests += 1
    print(
        "polygon finite boxes",
        tests,
        "mixed faces",
        tests * 12,
        "signed residuals zero",
    )
    print("polygon limiting triangles", 4 * 24 * 4, "exact, one-face flips detected")


def fourier(g, t, lam, kappa, h, top, field):
    """Store powers of i separately via the total number of means."""
    w, u, y = bv.omega(g, t, lam, h, 0, field)
    parts = {0: {0: field.one}}
    power = field.zero
    for i in range(top):
        real, p, vol = omega_kappa_parts(
            g, t, [[] for _ in lam], [v[i] for v in kappa], 0, field
        )
        assert vol == u
        power += p
        new = {}
        for j, a in parts.items():
            for k, b in real.items():
                new[j + k] = bv.add(new.get(j + k, {}), bv.wedge(a, b, field), field)
        parts = new
    return {j: bv.wedge(a, w, field) for j, a in parts.items()}, power, u, y


def leading(x, shift):
    k, lead = bv.order_and_lead(x, KD)
    if k is None or 2 * k + shift > 0:
        return QQ.zero
    assert 2 * k + shift == 0
    return lead


def moving(g, a, h, top, rng):
    f = bv.Face(g, a)
    ts = [QQ(rng.randrange(1, 11)) for _ in range(g.ne)]
    s = [ts[e] for e in f.A]
    out = [ts[e] for e in f.out]

    def values(d):
        return [[QQ(rng.randrange(-7, 8)) for _ in range(d)] for _ in range(g.root)]

    lam, kap = values(h), values(top)

    def series(rows):
        return [[KD.convert(x) for x in r] for r in rows]

    t = [
        KD.convert(v) * (KD.from_sympy(DS) if e in a else KD.one)
        for e, v in enumerate(ts)
    ]
    wg, pg, ug, _ = fourier(g, t, series(lam), series(kap), h, top, KD)
    wo, po, uo, yo = fourier(
        f.GO,
        out,
        f.outer_sources(lam, h, QQ.zero),
        f.outer_sources(kap, top, QQ.zero),
        h,
        top,
        QQ,
    )
    wa, pa, ua, _ = fourier(
        f.GA,
        s,
        f.inner_sources(lam, yo, h),
        [[QQ.zero] * top for _ in range(f.GA.root)],
        h,
        top,
        QQ,
    )
    assert pa == 0 and leading(pg, 0) == po
    assert leading(ug, -2 * f.ell) == ua * uo
    checked = nonzero = means = 0
    for ii in combinations(range(len(a)), len(a) - 1):
        mi = sum(1 << a[i] for i in ii)
        vi = wa.get(0, {}).get(sum(1 << i for i in ii), QQ.zero)
        for oo in combinations(range(len(out)), len(out) - 1):
            mo = sum(1 << f.out[i] for i in oo)
            for j in sorted(set(wg) | set(wo)):
                vo = wo.get(j, {}).get(sum(1 << i for i in oo), QQ.zero)
                expected = bv.sign_merge(mi, mo) * f.sigma_pred(h, top) * vi * vo
                observed = leading(
                    wg.get(j, {}).get(mi | mo, KD.zero), 2 * (len(a) - 1) - top * f.ell
                )
                assert observed == expected, (
                    h,
                    top,
                    g.edges,
                    f.A,
                    j,
                    expected,
                    observed,
                )
                checked += 1
                nonzero += int(bool(observed))
                means += int(bool(observed) and j > 0)
    return checked, nonzero, means


def insert(inner, outer):
    # Expand vertex 0 of the outer polygon. Attach both ends to distinct vertices.
    extra = inner.nv - 1
    edges = list(inner.edges) + [
        (0 if a == 0 else a + extra, extra if b == 0 else b + extra)
        for a, b in outer.edges
    ]
    return Graph(inner.nv + outer.nv - 1, edges)


def moving_tests():
    rng = Random(132101)
    for h, top in ((0, 1), (1, 1), (2, 1), (0, 2), (1, 2), (0, 3)):
        d = h + top
        graphs = [polygon(d + 2), theta(2, d, d)[0]]
        if top == 1:
            graphs.append(insert(theta(1, d, d)[0], polygon(d + 1)))
        totals = Counter()
        for g in graphs:
            edges = list(g.edges)
            rng.shuffle(edges)
            g = Graph(g.nv, [(a, b) if rng.randrange(2) else (b, a) for a, b in edges])
            for a in bv.faces(g, d):
                c, n, m = moving(g, a, h, top, rng)
                totals.update(components=c, nonzero=n, means=m)
                if bv.Face(g, a).ell and n:
                    totals["positive_inner"] += 1
        assert totals["means"] > 0
        if top == 1:
            assert totals["positive_inner"] > 0
        print(
            "Fourier H,T",
            h,
            top,
            "components",
            totals["components"],
            "nonzero",
            totals["nonzero"],
            "with means",
            totals["means"],
            "nonzero loop clusters",
            totals["positive_inner"],
            flush=True,
        )


def tree():
    x, y, u, v = sp.symbols("x y u v", positive=True)
    eps, L = sp.symbols("eps L", positive=True)
    f = sp.exp(-u * x - v * y)
    mixed = f.subs({x: eps, y: L}) - f.subs({x: L, y: eps})
    for end in (eps, L):
        integral = sp.integrate(f.diff(y).subs(x, end), (y, eps, L)) - sp.integrate(
            f.diff(x).subs(y, end), (x, eps, L)
        )
        assert sp.expand(integral - mixed) == 0
    assert mixed.subs(eps, 0) == sp.exp(-v * L) - sp.exp(-u * L)
    print("tree finite Fourier defect", mixed.subs(eps, 0))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Replay requires Python assertions")
    tree()
    finite_boxes()
    moving_tests()
