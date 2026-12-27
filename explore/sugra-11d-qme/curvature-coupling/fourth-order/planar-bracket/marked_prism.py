"""Once-marked four-loop cubic soft coefficient on the ten bare-triangle prisms."""

import sys
from collections import defaultdict
from fractions import Fraction as Fr
from functools import lru_cache
from itertools import groupby, pairwise, product
from math import comb, factorial, lcm, prod
from pathlib import Path

import networkx as nx
from flint import fmpq

sys.path.insert(0, str(Path(__file__).resolve().parent))
import soft_prism as pr
from soft_sites import at_split, aut, census, reduced

POLE = Fr(35, 2)
INNER = tuple(Fr(x, 2) for x in (13, 17, 15, 19))
RING = pr.angular_ring
X = pr.X


def weights(u):
    # H, its inner marking, and the two coefficients multiplying A.
    w = [u[j] * u[k] for i, j, k in pr.cyclic]
    s = sum(x**2 for x in u)
    h = [w[j] * w[k] - w[i] * (w[j] + w[k]) - w[i] ** 2 for i, j, k in pr.cyclic]
    t = [
        h[i] * s
        - 2 * u[i] ** 2 * w[i] ** 2
        - (u[i] ** 2 + u[j] ** 2) * w[i] * w[j]
        - (u[i] ** 2 + u[k] ** 2) * w[i] * w[k]
        + (u[j] ** 2 + u[k] ** 2) * w[j] * w[k]
        for i, j, k in pr.cyclic
    ]
    return h, t, -(prod(u) ** 2), -(prod(u) ** 2) * s


def check(g, j):
    u = [Fr(1, 6), Fr(1, 3), Fr(1, 2)]
    u = u[j:] + u[:j]
    A = Fr(144 * (j + 1))
    T = [Fr(4 * x) for x in (53 + j, 44, 59, 41, 42, 63)]
    m = [Fr(4 * x) for x in (3, 8, 17)]
    lengths = [T[i] - A * u[k] * u[h] for i, k, h in pr.cyclic] + T[3:]
    times = []
    for e, te in enumerate(lengths):
        pts = [0] + [x for x, i in zip(m, g) if i == e] + [te]
        times.extend(y - x for x, y in pairwise(pts))
    times.extend(A * x for x in u)
    assert min(times) > 0 and all(x.denominator == 1 and not x % 4 for x in times)
    times = list(map(int, times))
    edges = pr.edgelist(g)
    _, marked, _ = reduced(edges, times)
    U, D, Z, a, v, c = pr.rational(T, m, g)
    assert U > 0
    h, t, w, ws = weights(u)
    M = sum(z**2 for z in Z)
    P = prod(Z) * D**2
    N = P * (v[6] + D * c) + D**3 * sum(
        v[i] * prod(Z[:i] + Z[i + 1 :]) for i in range(6)
    )
    coeff = (
        P * M * pr.dot(a, h)
        + P * D**2 * pr.dot(a, t)
        + A * w * (M * N + 2 * D * P * pr.dot(v[:6], Z))
        + A * ws * D**2 * (N + 2 * P * v[6] / 3)
    )
    assert marked * A**2 == coeff * A**17, (marked * A**2, coeff * A**17)
    if not j:
        mid = 0
        for slot in range(12):
            l, m, r = [at_split(edges, times, slot, part)[1] for part in (1, 2, 3)]
            assert l + r == 2 * m
            mid += m
        assert mid == marked


def rows(s):
    h, t, w, ws = weights(X)
    return [
        (tuple(int(i) + 1 for i in key), int(v))
        for key, v in (h[0], t[0], w, ws)[s].terms()
    ]


def seed(s):
    d = defaultdict(fmpq)
    for beta, sign in rows(s):
        for (i, j, k, h), value in pr.ot.star(beta, INNER[s]).items():
            d[i - 2, j - 2, k - 2] += pr.mod(value) * sign * fmpq(2) ** h
    return {k: v for k, v in d.items() if v}


def polynomial(d, shift):
    den = lcm(*(int(z.denominator) for z in d.values()))
    return RING.from_dict(
        {tuple(shift - i for i in key): int(z * den) for key, z in d.items() if z}
    ), den


SHIFT = max(0, *(max(k) for s in range(4) for k in seed(s)))
SEEDS = [polynomial(seed(s), SHIFT) for s in range(4)]
TOTAL_SHIFT = SHIFT + int(POLE)


@lru_cache(maxsize=2048)
def f(s, b, r):
    # On the shifted polynomial, each Euler operator subtracts SHIFT.
    if not any(b):
        return SEEDS[s][0] * RING.from_dict(
            {tuple(2 * i for i in r): prod(factorial(i) for i in r)}
        )
    i = b.index(max(b))
    a = tuple(x - int(i == j) for j, x in enumerate(b))
    z = f(s, a, r)
    p = z * (7 + 2 * (s // 2 + sum(r) + sum(a)) + 3 * SHIFT)
    for j in range(3):
        m = z.derivative(j) * X[j]
        p -= m
        if j == i:
            p += 2 * X[j] * (m - SHIFT * z)
    return X[i] * p


@lru_cache(maxsize=4096)
def outerpoly(a):
    d = defaultdict(fmpq)
    for (i, j, k, h), v in pr.ot.star(tuple(x + 1 for x in a), POLE).items():
        d[i, j, k] += pr.mod(v) * fmpq(2) ** h
    return polynomial(d, int(POLE))


def angles(poly, den):
    values = {
        tuple(TOTAL_SHIFT - int(i) for i in k): fmpq(v, den) for k, v in poly.terms()
    }
    return pr.angles(values, POLE)


def simple(s, b, a, r):
    p, d = outerpoly(a)
    return angles(f(s, b, r) * p, d * SEEDS[s][1] * 4 ** sum(b))


def reference(s, b, a, r):
    d = defaultdict(int)
    for beta, sign in rows(s):
        for m in product(*(range(x + 1) for x in b)):
            h = int(POLE - INNER[s]) - sum(m)
            assert h >= 0
            for x in range(h + 1):
                for y in range(h + 1 - x):
                    n = (x, y, h - x - y)
                    p = tuple(beta[i] + sum(m) - m[i] + n[i] for i in range(3))
                    q = tuple(r[i] + b[i] - m[i] + 1 for i in [2, 1, 0])
                    d[p, q] += (
                        sign
                        * prod(comb(x, k) for x, k in zip(b, m))
                        * comb(h, x)
                        * comb(h - x, y)
                    )
    z = [fmpq(), fmpq()]
    count = 0
    for (p, q), w in d.items():
        if w:
            count += 1
            vals = pr.ot._position_integral((p, tuple(x + 1 for x in a)), q, POLE)
            for i, v in enumerate(vals):
                z[i] += pr.mod(v) * w
    return count, tuple(z)


def controls():
    for s in range(4):
        a = (13, 13, 13)
        b, r = ((1, 1, 0), (2, 1, 2)) if s < 2 else ((0, 1, 2), (1, 2, 0))
        assert sum((*b, *a, *r)) == 46 - s // 2
        count, out = reference(s, b, a, r)
        assert simple(s, b, a, r) == out
        print("shifted control", s, count, *out, flush=True)
    old = census()
    assert {
        k
        for k, (graph, _, _) in enumerate(old)
        if k >= 10 and any(nx.triangles(nx.Graph(graph).subgraph(range(6))).values())
    } == set(pr.gs)
    for k, g in pr.gs.items():
        assert nx.is_isomorphic(nx.MultiGraph(pr.edgelist(g)), old[k][0])
        for j in range(3):
            check(g, j)
    print(
        "marked numerator checks",
        3 * len(pr.gs),
        "split sites",
        12 * len(pr.gs),
        flush=True,
    )
    return old


def multiply(x, factors):
    for y in sorted(factors, key=len, reverse=True):
        x = x * y
    return x


def positions(g):
    return (7, 8, 6) if g[1] == g[2] else (8, 6, 7)


def step(poly, g, j):
    T = pr.ctx.gens()
    den, integral = poly.integral(j)
    e = g[j - 6]
    target = j + 1 if j < 8 and e == g[j - 5] else (e if e >= 3 else e + 6)
    if target != j:
        integral = integral.compose(*(T[target if i == j else i] for i in range(9)))
    return integral, int(den)


def first_position(base, g):
    # The marked factor has degree at most two in a rim position.
    # Eliminate this position before expanding the full polynomial.
    j = positions(g)[0]
    assert g[j - 6] >= 3
    x = pr.ctx.gens()[j]
    return [step(base if not h else base * x**h, g, j) for h in range(3)]


def last_positions(moments, multiplier, g, i):
    T = pr.ctx.gens()
    j, *others = positions(g)
    coeff = [{} for _ in moments]
    for key, val in multiplier.terms():
        coeff[int(key[j])][key[:j] + (0,) + key[j + 1 :]] = val
    den = lcm(*(d for _, d in moments))
    poly = pr.ctx.constant(0)
    for (p, d), block in zip(moments, coeff):
        if block:
            poly.iadd(p * (pr.ctx.from_dict(block) * (den // d)))
    for h in others:
        poly, d = step(poly, g, h)
        den *= d
    order = [(slot - i) % 3 + h for h in (0, 6, 3) for slot in range(3)]
    return poly.compose(*(T[slot] for slot in order)), den


def integrated(g):
    T = pr.ctx.gens()
    _, D, Z, a, v, c = pr.rational(T[:6], T[6:], g)
    M = sum(z**2 for z in Z)
    for i, y in enumerate(a):
        if y:
            moments = first_position(multiply(y, Z + [D, D]), g)
            yield 0, i, last_positions(moments, M, g, i)
            yield 1, i, last_positions(moments, D**2, g, i)
            del moments
    sub = pr.ctx.constant(0)
    for j, y in enumerate(v[:6]):
        if y:
            sub.iadd(multiply(y, Z[:j] + Z[j + 1 :]))
    sub *= D
    sub.iadd(multiply(v[6] + D * c, Z))
    moments = first_position(multiply(sub, [D, D]), g)
    del sub
    p0, d0 = last_positions(moments, M, g, 0)
    if any(v[:6]):
        z = 2 * pr.dot(v[:6], Z)
        other = first_position(multiply(z, Z + [D]), g)
        p, d = last_positions(other, D**2, g, 0)
        del other
        p0, d0 = pr.combine((p0, d0), (p, d))
        del p
    yield 2, 0, (p0, d0)
    del p0
    p0, d0 = last_positions(moments, D**2, g, 0)
    del moments
    if v[6]:
        other = first_position(multiply(pr.division(2 * v[6], 3), Z + [D, D]), g)
        p, d = last_positions(other, D**2, g, 0)
        del other
        p0, d0 = pr.combine((p0, d0), (p, d))
        del p
    yield 3, 0, (p0, d0)


def evaluate(s, pair):
    p, d = pair
    m = 0
    aset = set()
    for j in range(len(p)):
        k = tuple(map(int, p.monomial(j)))
        assert sum(k) == 46 - s // 2
        aset.add(k[6:])
        m = max(m, sum(k[:3]))
    den = lcm(*(outerpoly(a)[1] for a in aset))
    scaled = {a: x * (den // q) for a in aset for x, q in [outerpoly(a)]}
    degree = {a: tuple(map(int, v.degrees())) for a, v in scaled.items()}
    parts = []
    # Indexed iteration keeps large monomial and coefficient lists out of memory.
    terms = ((p.monomial(j), p.coefficient(j)) for j in range(len(p)))
    for key, group in groupby(terms, lambda x: x[0][:6]):
        key = tuple(map(int, key))
        b, r = key[:3], key[3:]
        z = f(s, b, r)
        sizes = tuple(map(int, z.degrees()))
        y = RING.constant(0)
        for raw, v in group:
            a = tuple(map(int, raw[6:]))
            assert all(i + j - TOTAL_SHIFT < 35 for i, j in zip(sizes, degree[a]))
            y.iadd(scaled[a] * v)
        if not y:
            continue
        w = (z * y) * 4 ** (m - sum(b))
        while parts and len(parts[-1]) <= len(w):
            w += parts.pop()
        if w:
            parts.append(w)
    denom = d * den * SEEDS[s][1] * 4**m
    return len(p), angles(sum(parts), denom)


def check_moments(g):
    # Fixed outer lengths give a three-variable test with the ordered integration
    # done directly by powers. No cyclic relabeling is used at this stage.
    lengths = (53, 44, 59, 41, 42, 63)
    physical = (47, 40, 56)
    upper = physical + lengths[3:]
    T = [pr.ctx.constant(t) for t in lengths]
    _, D, Z, a, v, c = pr.rational(T, pr.ctx.gens()[6:], g)
    P = prod(Z) * D**2
    M = sum(z**2 for z in Z)
    N = P * (v[6] + D * c) + D**3 * sum(
        v[i] * prod(Z[:i] + Z[i + 1 :]) for i in range(6)
    )

    def ordered(p):
        total = fmpq()
        for raw, val in p.terms():
            powers = [0] * 6
            for e, j in zip(g, raw[6:]):
                powers[e] += int(j) + 1
                val = fmpq(val) * upper[e] ** (int(j) + 1) / powers[e]
            total += val
        return total

    targets = {}
    for i, y in enumerate(a):
        if y:
            targets[0, i] = ordered(P * M * y)
            targets[1, i] = ordered(P * D**2 * y)
    targets[2, 0] = ordered(N * M + 2 * D * P * pr.dot(v[:6], Z))
    targets[3, 0] = ordered(D**2 * (N + pr.division(2 * P * v[6], 3)))

    def check_one(s, i, pair):
        p, d = pair
        u = [
            x[(j + i) % 3]
            for x in (lengths[:3], physical, lengths[3:])
            for j in range(3)
        ]
        assert fmpq(p(*u), d) == targets.pop((s, i))

    return targets, check_one


def verify():
    old = controls()
    print("class | aut | four channel counts | pi^2, pi^4", flush=True)
    sums = [fmpq(), fmpq()]
    total = 0
    checked = 0
    for k, g in pr.gs.items():
        div = aut(old[k][0])
        targets, compare = check_moments(g)
        ans = [fmpq(), fmpq()]
        counts = [0] * 4
        for s, i, pair in integrated(g):
            compare(s, i, pair)
            checked += 1
            count, values = evaluate(s, pair)
            counts[s] += count
            for j, v in enumerate(values):
                ans[j] += v / (4 * div)
            del pair
            f.cache_clear()
        assert not targets
        total += sum(counts)
        print(k, div, *counts, *ans, flush=True)
        for j, v in enumerate(ans):
            sums[j] += v
    print("ordered moment checks", checked)
    print("total monomials", total)
    print("marked prism subtotal", *sums)


if __name__ == "__main__":
    assert __debug__
    verify()
