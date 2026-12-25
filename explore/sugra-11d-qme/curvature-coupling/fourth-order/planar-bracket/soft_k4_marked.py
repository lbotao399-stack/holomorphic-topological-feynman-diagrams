"""Marked cubic soft coefficient of the tetrahedral graphs 3-10.

One nonsoft vertex area is cubed and the nine choices are summed. In the
resistance chart of soft_k4 the marked integrand is the unmarked one times the
sum of the nine squared scaled areas, which raises the pole from 31/2 to 35/2.
Outer marks multiply the outer polynomial; inner marks multiply the inner share
weight, which then has degree six in X, V, B.
"""

import sys
import time
from collections import defaultdict
from fractions import Fraction as F
from functools import cache
from itertools import permutations
from math import comb, lcm, prod
from pathlib import Path

import flint

sys.path.insert(0, str(Path(__file__).resolve().parent))
import soft_k4 as k4  # noqa: E402
from soft_k4 import (  # noqa: E402
    ORBIT,
    TEST_P,
    TEST_T,
    area,
    canonical,
    coeff,
    combine,
    ctx,
    graphs,
    indices,
    inner,
    integrate_ab,
    moment,
    multiply_poly,
    norm,
    period,
    powers,
    sample_data,
    sample_result,
    shapes,
    soft_core,
    split2,
    to_alpha,
    weighted,
)

POLE = 35
START = time.time()


def log(*a):
    print(f"[{time.time() - START:9.1f}]", *a, file=sys.stderr, flush=True)


def soft_inner(odd, slot):
    # inner() lists vertices 4, 3, 8, 9; inputs at 8, 9 are (q, p) odd, (p, q) even
    return {(1, 0): 3, (1, 1): 2, (0, 0): 2, (0, 1): 3}[odd, slot]


def marks_for(odd, slot):
    if slot is None:
        return (0, 1, 2, 3)
    s = soft_inner(odd, slot)
    return tuple(k for k in range(4) if k != s)


@cache
def mweights(odd, marks):
    c = flint.fmpz_mpoly_ctx.get(["X", "V", "B", "u", "m", "n"])
    X, V, B, u, m, n = c.gens()
    vi = inner(odd, X, V, B, u, m, n)
    share = u * u if odd else u * (1 - u)
    pol = prod(vi) * share * sum(vi[k] ** 2 for k in marks)
    out = defaultdict(lambda: defaultdict(F))
    for p, v in pol.terms():
        x, y, z, uu, mm, nn = map(int, p)
        out[x, y, z][mm, nn] += int(v) * F(comb(2 * uu, uu), 4**uu)
    return {k: {h: w for h, w in d.items() if w} for k, d in out.items()}


@cache
def mweight(odd, marks, x, y, z, a, b):
    row = mweights(odd, marks).get((x, y, z), {})
    return sum((c * moment(odd, a, b, h, k) for (h, k), c in row.items()), F(0))


@cache
def msampled(odd, marks):
    _x, _l, u, m, n, _a, _b = TEST_P
    ring = flint.fmpq_mpoly_ctx.get(["X", "V", "B"])
    X, V, B = ring.gens()
    u, m, n = [flint.fmpq(z.numerator, z.denominator) for z in [u, m, n]]
    vi = inner(odd, X, V, B, u, m, n)
    f = prod(vi) * (u * u if odd else u * (1 - u)) * sum(vi[k] ** 2 for k in marks)
    return {
        tuple(map(int, p)): F(int(c.numerator), int(c.denominator))
        for p, c in f.terms()
    }


def slot_integral(slot, point=False):
    def f(odd, x, y, z, h, k):
        marks = marks_for(odd, slot)
        if not point:
            return mweight(odd, marks, x, y, z, h, k)
        R, L, _, M, N, _, _ = TEST_P
        return msampled(odd, marks).get((x, y, z), F(0)) * (L + R * M) ** h * (L + R * N) ** k

    return f


def eval_outer_n(i, j, v, integral, N, point=False):
    E, gens = v
    odd = i % 2
    terms = {}
    for e in indices(N, 4):
        w = shapes(odd, e, E, integral)
        if w:
            terms[e] = weighted({k: E[k] for k in w}, w)
    den = lcm(*(k for _, k in terms.values()))
    Q = {e: v * (den // k) for e, (v, k) in terms.items()}
    y = multiply_poly(Q, gens)
    ans, d = (y, 1) if point else integrate_ab(i, y)
    return ans * (2 * (-1) ** j * (1 if odd else -1)), 4 * 27 * graphs[i]["aut"] * den * d


def projected_n(odd, e0, e1, gens, int0, int1, N):
    matrices = defaultdict(list)

    def put(E, x, z, dh, dk, mult, idx):
        key = tuple(idx.count(t) for t in range(5))
        v, den = weighted(
            E,
            {
                (h, k): int0(odd, x, N - x - z, z, h + dh, k + dk)
                + (-1) ** z * int1(odd, N - x - z, x, z, k + dk, h + dh)
                for h, k in E
            },
        )
        if v:
            matrices[key].append((v * mult, den))

    for x, z, dk, y in [(1, 0, 0, 0), (1, 0, 1, 2), (0, 1, 0, 3)]:
        put(e1, x, z, 0, dk, 1, [4, y])
        put(e0, x, z, 0, dk, N - 1, [1, y])
        put(e0, x, z, 1, dk, -(N - 1), [2, y])
    for x in range(3):
        z = 2 - x
        for k in range(x + 1):
            put(e0, x, z, 0, k, comb(x, k), [0] * (x - k) + [2] * k + [3] * z)
    terms = {k: combine(g) for k, g in matrices.items()}
    den = lcm(*(k for _, k in terms.values()))
    Q = {e: v * (den // k) for e, (v, k) in terms.items()}
    y = multiply_poly(Q, gens)
    for _ in range(N - 2):
        y = y * gens[-1]
    return y, den


def eval_inner_n(i, v, int0, int1, N, point=False):
    e0, e1, gens = v
    y, den = projected_n(i % 2, e0, e1, gens, int0, int1, N)
    ans, d = (y, 1) if point else integrate_ab(i, y)
    return ans * (2 * (1 if i % 2 else -1)), 4 * 3 * graphs[i]["aut"] * den * d


def part_outer_m(i, j):
    v = ctx.constant(0)
    for h in ORBIT:
        U, A, S, z, pairs = norm(i, j, h)
        p, q, _r, _s = pairs
        assert not coeff(A, 0) and not coeff(A, 1)
        v += coeff(A, 2) * coeff(z[j - 2], 1)
    z.pop(j - 2)
    z0 = [coeff(x, 0) for x in z]
    f = prod(sorted([v, *z0], key=len))
    mark = sum(x * x for x in z0)
    assert coeff(area(p, q), 0) == 1
    xx, vv = split2(coeff(area(S, p), 0)), split2(coeff(area(S, q), 0))
    D = xx[0, 1]
    assert vv[1, 0] == -D and len(xx) == len(vv) == 2
    gens = [xx[0, 0], vv[0, 0], D, U]
    return (split2(f * mark), gens), (split2(f), gens)


def part_inner_m(i, Q):
    U, A, S, z, pairs = norm(i, 0, Q)
    p, q, _r, _s = pairs
    mark = sum(x * x for x in z)

    def products(fs):
        E, E1 = ctx.constant(1), ctx.constant(0)
        for f in sorted(fs, key=len):
            f0, f1 = powers(f)
            E1, E = E1 * f0 + E * f1, E * f0
        return split2(E), split2(E1)

    assert not coeff(area(S, p), 0)
    X = split2(coeff(area(S, p), 1))
    V = split2(coeff(area(S, q), 1))
    V0 = coeff(area(S, q), 0)
    assert V0.degrees()[6:8] == (0, 0)
    W1 = coeff(U * area(p, q), 1)
    assert len(X) == 2 and len(V) == 2 and X[0, 1] == -V[1, 0]
    gens = [X[0, 0], V[0, 0], X[0, 1], W1, V0]
    return (*products([A, *z]), gens), (*products([A, *z, mark]), gens)


class MarkedSoft(soft_core.Soft):
    def soft(self):
        total = lower = 0
        for perm in permutations(range(4)):
            values = []
            for tau in (0, 1, -1, 2, -2):
                p = [(-2 * tau, -tau), (1, 0), (0, 1), (2 * tau - 1, tau - 1)]
                values.append(self.factors(self.flow([p[i] for i in perm])))
            (b0, z0), (b1, z1), (bm, zm), (b2, z2), (bn, zn) = values
            s = 6 + perm.index(0)
            assert not b0 and not z0[s]
            assert all(
                2 * x == y + z == w + h and 2 * (y - z) == w - h
                for x, y, z, w, h in zip(z0, z1, zm, z2, zn)
            )
            b = [
                0,
                soft_core.exact(8 * (b1 - bm) - b2 + bn, 12),
                soft_core.exact(16 * (b1 + bm) - b2 - bn, 24),
                0,
            ]
            mark = [0] * 4
            for w, (x, y) in enumerate(zip(z0, z1)):
                b = soft_core.multiply(b, [x, y - x], 3)
                if w != s:
                    sq = soft_core.multiply([x, y - x], [x, y - x], 3)
                    mark = [a + c for a, c in zip(mark, sq)]
            b = soft_core.multiply(b, mark, 3)
            assert b[0] == b[1] == 0
            lower += soft_core.sign(perm) * b[2]
            total += soft_core.sign(perm) * b[3]
        assert lower == 0
        return F(self.shuffle * total, self.U**2)


def chart_U(T):
    M = [[sum(t * r[j] * r[k] for r, t in zip(k4.C, T)) for k in range(3)] for j in range(3)]
    return (
        M[0][0] * (M[1][1] * M[2][2] - M[1][2] * M[2][1])
        - M[0][1] * (M[1][0] * M[2][2] - M[1][2] * M[2][0])
        + M[0][2] * (M[1][0] * M[2][1] - M[1][1] * M[2][0])
    )


def full_m(i, T, k):
    ti, jac = k4.times(i, T, k)
    den = lcm(*(s.denominator for s in ti))
    sc = MarkedSoft(i, [int(s * den) for s in ti])
    N = sc.soft() / den**49
    x, _l, u, _m, _n, _a, _b = k
    val = N * jac * u * (1 - u) * (u * (1 - u) / (T[1] * x)) ** 15
    return val * chart_U(T) ** 2


def collect_m(f):
    z = defaultdict(int)
    q = F(POLE, 2)
    for p, c in f.terms():
        assert not any(p[6:])
        key = to_alpha(p)
        assert sum(key) == 3 * q and max(key) < q and min(key) > 0, key
        assert all(sum(key[j] for j in tri) > q for tri in period.TRIANGLES), key
        z[canonical(key)] += int(c)
    return {k: v for k, v in z.items() if v}


def compute_m(i):
    terms = {i: [], i + 1: []}
    point = {i: [], i + 1: []}
    for j in (2, 3):
        vm, vp = part_outer_m(i, j)
        tm, tp = sample_data(vm), sample_data(vp)
        for k in [i, i + 1]:
            terms[k].append(eval_outer_n(k, j, vm, k4.weight, 4))
            terms[k].append(eval_outer_n(k, j, vp, slot_integral(None), 6))
            point[k].append(eval_outer_n(k, j, tm, k4.point_weight, 4, True))
            point[k].append(eval_outer_n(k, j, tp, slot_integral(None, True), 6, True))
        del vm, vp
        log("graphs", i, i + 1, "outer slot", j)
    for h, Q in [(1, (1, -1)), (-3, (0, 1))]:
        vp, vm = part_inner_m(i, Q)
        tp, tm = sample_data(vp), sample_data(vm)
        for k in [i, i + 1]:
            for data, i0, i1, N, pt in [
                (vm, k4.weight, k4.weight, 4, False),
                (vp, slot_integral(0), slot_integral(1), 6, False),
                (tm, k4.point_weight, k4.point_weight, 4, True),
                (tp, slot_integral(0, True), slot_integral(1, True), 6, True),
            ]:
                w, den = eval_inner_n(k, data, i0, i1, N, pt)
                (point if pt else terms)[k].append((h * w, den))
        del vp, vm
        log("graphs", i, i + 1, "inner orbit", Q)
    out = {}
    for j, rows in terms.items():
        f, den = combine(rows)
        Z = collect_m(f)
        at = sample_result(point[j])
        assert at == full_m(j, TEST_T, TEST_P) / (4 * graphs[j]["aut"])
        print(
            "graph", j, "marked direct soft check passed, monomials", len(f),
            "periods", len(Z), flush=True,
        )
        out[j] = Z, den
    return out


def integrate_m(out):
    keys = set().union(*(v.keys() for v, d in out.values()))
    print("distinct tetrahedra", len(keys), flush=True)
    per = {}
    for n in sorted({k[0] for k in keys}):
        for k in keys:
            if k[0] == n:
                per[k] = period._period(POLE, *k[1:])
        period._calculator(POLE).cache_clear()
        period._period.cache_clear()
        log("periods with half edge", n)
    A = B = F(0)
    for i, (v, d) in sorted(out.items()):
        a, b = [sum(per[k][j] * w for k, w in v.items()) / d for j in (0, 1)]
        A += a
        B += b
        print("graph", i, "marked pi2", a, "pi4", b, flush=True)
    print("marked sum pi2", A, "pi4", B, flush=True)
    return A, B


if __name__ == "__main__":
    assert __debug__
    out = {}
    for i in range(3, 11):
        k4.check(i, TEST_T, TEST_P, [(2, 1), (1, 4), (-2, 3), (-1, -8)])
    for i in (3, 5, 7, 9):
        out.update(compute_m(i))
    integrate_m(out)
