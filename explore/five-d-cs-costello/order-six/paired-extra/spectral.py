"""Exact maximum cotree spectra, normalized singular coefficients and tail indices."""

from collections import defaultdict
from fractions import Fraction as Q
from functools import cache
import json
from math import comb, isqrt
from flint import arb, ctx, fmpz_mat

from periods import Core, HERE, LABELS, GRAPHS, endpoints, IDX

POWERS = (2, 4, 6)
MESH = 10**8
ctx.prec = 320


def coeff(H):
    p = tuple(map(int, H.charpoly().coeffs()))[::-1]
    assert p[0] == 1 and 0 <= -p[1] < 48
    return p


def evaluate(p, x):
    y = 0
    for a in p:
        y = y * x + a
    return y


def sign(p, x, y):
    # p(x/y) times y^degree, monic. Spectrum positive semidefinite
    # with trace below 48, so at x/y>=24 this detects the top root only.
    assert x >= 24 * y
    power = 1
    z = 0
    for a in p:
        z = z * x + a * power
        power *= y
    return z


def isolate(polys, scale):
    a = 24 * scale
    b = 28 * scale

    def below(t):
        return all(sign(p, t, scale) > 0 for p in polys)

    assert not below(a) and below(b)
    while b - a > 1:
        m = (a + b) // 2
        if below(m):
            b = m
        else:
            a = m
    assert min(sign(p, a, scale) for p in polys) < 0
    return a


def matrix(C, B):
    N = tuple(j for j in IDX if j not in B)

    def block(S):
        return fmpz_mat([[row[k] for k in S] for row in C])

    R = block(B)
    S = block(N)
    A = fmpz_mat([list(map(int, row)) for row in (R.inv() * S).tolist()])
    assert R * A == S and all(abs(a) <= 1 for a in A)
    return A, N


def cone(A, N, B, p, x, lo):
    # Residues of the orthonormal left and right singular vectors.
    H = A * A.transpose()
    assert coeff(H) == p
    dp = evaluate(tuple((6 - i) * a for i, a in enumerate(p[:-1])), x)
    assert dp > 0

    def values(row):
        M = A if row else A.transpose()
        for j in range(M.nrows()):
            W = fmpz_mat([r for i, r in enumerate(M.tolist()) if i != j])
            h = coeff(W * W.transpose() if row else W.transpose() * W)
            assert sign(h, lo, MESH) > 0
            value = evaluate(h, x) / dp
            yield value if row else value / x

    u = list(values(True))
    v = list(values(False))
    assert all(t > 0 for t in u + v)
    assert sum(u).contains(1) and sum(v).contains(1)
    need = [0] * 15
    slope = [None] * 15
    for i, e in enumerate(B):
        slope[e] = u[i]
    for j, e in enumerate(N):
        need[e] = sum(1 << f for i, f in enumerate(B) if A[i, j])
        slope[e] = -v[j]
    full = (1 << 15) - 1

    @cache
    def extend(S):
        if S == full:
            return 1, arb(1)
        value = arb(0)
        count = 0
        for e in IDX:
            if not (S >> e & 1) and not need[e] & ~S:
                n, y = extend(S | (1 << e))
                count += n
                value += y
        if S:
            g = sum(slope[e] for e in IDX if S >> e & 1)
            assert g > 0
            value /= g
        return count, value

    n, value = extend(0)
    assert n > 0 and value > 0
    extend.cache_clear()
    product = dp / x**5
    return n, value / (product**7 * product.sqrt())


def exact_floor(x):
    n = x.floor().unique_fmpz()
    assert n is not None and n < x and x < n + 1
    return int(n)


def spectrum(E, stats):
    g = Core(E)
    assert g.U == stats["U"]
    types = defaultdict(list)
    for k, B in enumerate(g.det):
        A, N = matrix(g.C, B)
        types[coeff(A * A.transpose())].append((k, B))
    lo = isolate(types, MESH)
    (p,) = [p for p in types if sign(p, lo, MESH) <= 0]
    step = 2**272
    a = isolate([p], step)
    x = (arb(a) / step).union(arb(a + 1) / step)
    assert lo < x * MESH < lo + 1
    total = arb(0)
    W = []
    for k, B in types[p]:
        A, N = matrix(g.C, B)
        count, value = cone(A, N, B, p, x, lo)
        W.append([k, count])
        total += value
    limits = []
    for col, w in zip(stats["columns"], stats["weighted"]):
        assert bool(col) == bool(Q(w))
        if col:
            y = total * arb(w)
            limits.append(exact_floor(10**30 * y))
        else:
            limits.append(0)
    return dict(
        cotrees=g.U,
        polynomials=len(types),
        max_trace=max(-p[1] for p in types),
        maximizing=W,
        polynomial=p,
        floor_1e8=lo,
        singular_floor_1e30=limits,
    )


def errors(stats):
    price = {j: Q(0) for j in POWERS}
    for i, w, q in LABELS:
        tau = stats[str(GRAPHS[i]["core"])]["U"]
        for j, v in q:
            price[j] += abs(Q(v)) * tau**7 * (1 + isqrt(tau - 1))

    def first(w, p, a, b, prec):
        # Tail for ratio a/b, exponent p. Evaluate by complementary
        # binomial trials, avoiding cancellation and floating-point tests.
        def passes(m):
            t = m + p
            num = sum(comb(t, i) * (b - a) ** i * a ** (p - 1 - i) for i in range(p))
            return w.numerator * 10**prec * num * a ** (m + 1) < w.denominator * b**t

        a0 = 0
        b0 = 1
        assert not passes(a0)
        while not passes(b0):
            b0 *= 2
        while b0 > a0 + 1:
            m = (a0 + b0) // 2
            if passes(m):
                b0 = m
            else:
                a0 = m
        return b0

    return {
        j: dict(
            majorant=str(w),
            matrix=[first(w, 90, 11, 16, p) for p in (12, 50, 100)],
            scalar=[first(w, 15, 22, 23, p) for p in (12, 50, 100)],
        )
        for j, w in price.items()
    }


def main():
    stats = json.loads((HERE / "periods.json").read_text())["cores"]
    groups = {GRAPHS[i]["core"]: endpoints(i) for i, w, q in LABELS}
    data = {i: spectrum(E, stats[str(i)]) for i, E in sorted(groups.items())}
    assert len({v["floor_1e8"] for v in data.values()}) == len(stats) == 25
    totals = [
        sum(row["singular_floor_1e30"][j] != 0 for row in data.values())
        for j in range(3)
    ]
    first = [
        max(
            (v["floor_1e8"], i) for i, v in data.items() if v["singular_floor_1e30"][j]
        )[1]
        for j in range(3)
    ]
    print(
        json.dumps(
            dict(
                cotrees=sum(v["cotrees"] for v in data.values()),
                active=totals,
                first=first,
                tail=errors(stats),
                cores=data,
            ),
            indent=2,
        )
    )


if __name__ == "__main__":
    main()
