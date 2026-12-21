"""Exact cubic soft coefficient of the three series-parallel four-loop graphs."""

import sys
from collections import defaultdict
from fractions import Fraction as F
from functools import cache
from itertools import pairwise, permutations
from math import lcm, prod
from pathlib import Path

import sympy
from flint import fmpq

root = (
    Path(sys.argv[1]).resolve()
    if len(sys.argv) > 1
    else Path(__file__).resolve().parents[5]
)
sys.path.insert(0, str(root / "explore/five-d-cs-costello/order-six/series-parallel"))
sys.path.insert(0, str(root / "explore/twoloop-universal/verify"))
import calculate as sp

sys.path.insert(0, str(root / "code"))
from htk import brute
from htk.graph import Graph


def sign(a):
    return (-1) ** sum(x > y for i, x in enumerate(a) for y in a[i + 1 :])


def data(i, j):
    graph = sp.GRAPHS[i]
    edges = [edge for c in graph["chains"] for edge in pairwise(c)]
    half = sp.ribbon.local_orders(10, edges, list(range(6, 10)))
    flags = [
        2 * h[1] + int(h[2]) if h[0] != "x" else 26 + v - 6
        for v, box in enumerate(half)
        for h in box
    ]
    P = sign(flags)
    v = [j, j ^ 1, *[k for k in range(4) if k // 2 != j // 2]]
    hard = [(1, 0), (0, 1), (-1, -1)]
    q = (-2, -1)
    w = [0, 0]
    for perm in permutations(range(3)):
        p, r, _ = [hard[k] for k in perm]
        val = sp.cross(q, r), sp.cross(p, q)
        for t in range(2):
            w[t] += sign(perm) * sp.cross(p, r) * val[t] * val[1] ** 2
    src = [None] * 4
    for pos, h in zip(v, [(0, 0), *hard]):
        src[pos] = h
    y, marks, shapes = sp.currents(i, src)
    assert not marks[6 + j]
    row = half[6 + j]
    idx = next(k for k, h in enumerate(row) if h[0] == "x")
    _, e, a = row[(idx + 1) % 3]
    marks[6 + j] = sp.cross(w, sp.mul(1 if a else -1, y[e]))
    ua = sp.u**2 if shapes[0] == (1, 3) else -sp.u * (1 - sp.u)
    ub = sp.v**2 if shapes[1] == (1, 3) else -sp.v * (1 - sp.v)
    fac = (
        sign(v)
        * P
        * (-1 if i == 0 else 1)
        * 3
        * ua
        * ub
        / 4
        * (sp.ma - sp.na)
        * (sp.mb - sp.nb)
    )
    return marks + [fac], tuple(shapes)


@cache
def small_moment(which, i, j):
    if which == 0:
        return F(4, 35) * sp.factorial(i) * sp.factorial(j) / sp.rising(F(9, 2), i + j)
    if which == 1:
        return (
            F(4, 15)
            * sp.rising(F(3, 2), i)
            * sp.factorial(j)
            / sp.rising(F(7, 2), i + j)
        )
    if which == (1, 3):
        return F(1, (j + 1) * (i + j + 2))
    assert which == (2, 2)
    return F(1, (j + 1) * (i + 1))


@cache
def prepare(which, x, y):
    W = {(i, j): small_moment(which, i, j) for i in range(x + 1) for j in range(y + 1)}
    d = lcm(*(a.denominator for a in W.values()))
    return {k: int(a * d) for k, a in W.items()}, d


def evaluate(x, shapes):
    d = x.degrees()
    rows = [(0, 0, 1), (1, 4, 6), (1, 5, 7), (shapes[0], 8, 9), (shapes[1], 10, 11)]
    (A, B, C, D, E), den = zip(*(prepare(w, int(d[i]), int(d[j])) for w, i, j in rows))
    value = 0
    for pp, c in x.terms():
        a, b, _, _, xx, y, s, t, m, n, h, k = map(int, pp)
        value += c * A[a, b] * B[xx, s] * C[y, t] * D[m, n] * E[h, k]
    return F(int(value.numerator), int(value.denominator) * prod(den))


@cache
def beta(k):
    return sp.rising(F(1, 2), k) / sp.factorial(k)


def integrate_factors(i, j):
    factors, shapes = data(i, j)
    D = factors.pop()
    u, v = sp.u, sp.v
    ua = u * u if shapes[0] == (1, 3) else -u * (1 - u)
    ub = v * v if shapes[1] == (1, 3) else -v * (1 - v)
    D = D // (ua * ub)
    factors.extend([D, ua, ub])
    for k in [2, 3]:
        f = [p for p in factors if p.degrees()[k]]
        factors = [p for p in factors if not p.degrees()[k]]
        x = prod(f)
        out = defaultdict(lambda: fmpq(0))
        for powers, c in x.terms():
            a = list(powers)
            b = beta(int(a[k]))
            a[k] = 0
            out[tuple(a)] += c * fmpq(b.numerator, b.denominator)
        factors.append(sp.CTX.from_dict(dict(out)))
    x = prod(sorted(factors, key=len))
    return evaluate(x, shapes)


at = tuple(
    F(a, b)
    for a, b in [
        (1, 4),
        (1, 5),
        (1, 3),
        (2, 5),
        (2, 7),
        (3, 8),
        (1, 9),
        (1, 11),
        (3, 4),
        (1, 4),
        (4, 5),
        (2, 5),
    ]
)


def validate(i):
    a, b, u, v, x, y, _, _, m, n, h, k = at
    c = 1 - a - b
    coords = sympy.symbols("t:12")
    edges, times = sp.chart_times(i, coords)
    A = sympy.Matrix(times)
    jac = A.row_join(A.jacobian(coords))
    vol = abs(F(jac.subs(dict(zip(coords, at))).det(method="domain-ge")))
    times = sp.chart_times(i, at)[1]
    G = Graph(10, edges)
    _, shapes = data(i, 0)
    ua = u**2 if shapes[0] == (1, 3) else -u * (1 - u)
    ub = v**2 if shapes[1] == (1, 3) else -v * (1 - v)
    D = F((-1 if i == 0 else 1) * 3, 4) * ua * ub * (m - n) * (h - k)
    static = [(0, 0), (1, 0), (0, 1), (-1, -1)]
    delta = [(-2, -1), (0, 0), (0, 0), (2, 1)]
    stim = [(-4, -2), (1, 0), (0, 1), (3, 1)]
    half = sp.ribbon.local_orders(10, edges, list(range(6, 10)))
    P = sp.ribbon.orientation_sign(10, edges, list(range(6, 10)))
    sums = [F(0)] * 4
    for perm in permutations(range(4)):
        j = perm.index(0)
        p = [stim[i] for i in perm]
        den = brute.density(G, times, [(0, 0)] * 6 + p, T=1)
        amp = D * sp.cross(*p[:2]) ** 2 * sp.cross(*p[2:]) ** 2
        assert den.coeff * amp > 0
        assert (den.coeff * vol) ** 2 == den.radicand * amp**2 * c**3 * x * y / (
            u * (1 - u) * v * (1 - v)
        )
        src = [static[i] for i in perm]
        eps = [delta[i] for i in perm]
        y0 = brute.currents(G, times, [(0, 0)] * 6 + src)
        prodz = 1
        for vi, slots in enumerate(half):
            inc = [
                (eps[vi - 6] if vi == 6 + j else src[vi - 6])
                if s[0] == "x"
                else sp.mul(1 if s[2] else -1, y0[s[1]])
                for s in slots
            ]
            prodz *= sp.cross(inc[0], inc[1])
        sums[j] += D * sign(perm) * P * prodz * sp.cross(eps[j], src[j ^ 1]) ** 2
    for j, out in enumerate(sums):
        assert out == prod(
            sp.fraction(f(*(fmpq(q.numerator, q.denominator) for q in at)))
            for f in data(i, j)[0]
        )
    print("13-edge density and 24 assignments checked for graph", i, flush=True)


if __name__ == "__main__":
    total = F(0)
    for i in range(3):
        validate(i)
        subtotal = F(0)
        for j in range(4):
            val = integrate_factors(i, j)
            print(i, j, val, flush=True)
            subtotal += val
        val = subtotal / sp.GRAPHS[i]["aut"]
        print("graph", i, val, flush=True)
        total += val
    assert total == F(145076447, 110183272602444916875000)
    print("sum in units of pi squared", total)
