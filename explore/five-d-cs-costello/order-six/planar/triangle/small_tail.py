"""Signed Hermite leading tail on all one- and three-vertex active disks."""

from collections import Counter, defaultdict
from fractions import Fraction as F
from hashlib import sha256
from itertools import combinations, permutations
from math import comb, factorial, prod
import json
from flint import fmpq_mat as Matrix, fmpz_mpoly_ctx
from tri import chord, diags, key, orientation, sign, tri
from periods import tri as terminal, panel, gamma
from tail_pfaffian import chart, finite
from split_tail import coordinates


def groups():
    """All labels, with the merged vertex first. Audit the two orientation changes."""
    labelled = set()
    for T in tri(3):
        for p in permutations(range(3, 6)):

            def rename(i):
                return i if i < 3 else p[i - 3]

            labelled.add(key(tuple(tuple(map(rename, u)) for u in T)))
    assert len(labelled) == 78
    groups = {}
    for T in sorted(labelled):
        if T in groups:
            continue
        orbit = set()
        for perm in permutations(range(3)):
            for k in (0, 1):

                def f(i):
                    return perm[i] if i < 3 else i if i == 3 or not k else 9 - i

                S = key(tuple(tuple(map(f, u[:: sign(perm)])) for u in T))
                assert S in labelled
                indices = [diags(S).index(chord(tuple(map(f, e)))) for e in diags(T)]
                assert orientation(S) * sign(indices) * sign(perm) * (
                    -1
                ) ** k == orientation(T)
                orbit.add(S)
        for S in orbit:
            assert S not in groups
            groups[S] = T
    assert len(groups) == 78
    return Counter(groups.values())


def chart_check(T, poly, k):
    """Evaluate the polynomial form on the actual split tangent basis."""
    _, Y, W, dW = coordinates(4, T)
    E = diags(T)
    values = [int(W[e]) for e in E]
    tangent = [[W[e], *dW[e][:2]] for e in E]
    piv, rank = Matrix(tangent).transpose().rref()
    assert rank == 3
    omit = {next(j for j in range(9) if piv[i, j]) for i in range(rank)}
    axes = [j for j in range(9) if j not in omit]
    J = Matrix([r + [int(i == j) for j in axes] for i, r in enumerate(tangent)]).det()
    assert J
    M = Matrix(3, 3)
    for (i, j), w in W.items():
        M[j - 3, j - 3] += w
        if i >= 3:
            M[i - 3, i - 3] += w
            M[i - 3, j - 3] -= w
            M[j - 3, i - 3] -= w
    ys = []
    for d in range(2):
        F = Matrix(
            [
                [
                    Y[x + y - i][d] - Y[i][d] if i in (x, y) else 0
                    for x, y in (E[j] for j in axes)
                ]
                for i in range(3, 6)
            ]
        )
        ys.extend(M.solve(F).tolist())
    L = Matrix(ys).det()
    assert L
    D = M[1, 1] * M[2, 2] - M[1, 2] ** 2
    U = M.det()
    data = chart(4, T)
    (base, extra), _ = finite(data, 1)
    scale = sum(w for e, w in W.items() if 3 in e)
    assert D * poly(*values) * J == scale * (6 * data[-2] * base + extra) * L * U**k


def det3(a):
    return sum(
        sign(p) * a[0][p[0]] * a[1][p[1]] * a[2][p[2]] for p in permutations(range(3))
    )


def numerator(T):
    """Wedge the resummed two-form with the six mean equations, last length fixed."""
    E = diags(T)
    ctx = fmpz_mpoly_ctx.get([f"t{i}" for i in range(9)])
    zero = ctx.constant(0)
    t = ctx.gens()

    def w(i, j):
        return W.get(chord((i, j)), zero)

    W = dict(zip(E, t))

    def total(i):
        return sum(v for e, v in W.items() if i in e)

    I = range(3, 6)
    L = [[total(i) if i == j else -w(i, j) for j in I] for i in I]
    U = det3(L)
    Y = [(zero, zero), (U, zero), (zero, U)]
    for i in I:
        Y.append(
            tuple(
                det3([[w(a, b) if j == i else L[a - 3][j - 3] for j in I] for a in I])
                for b in (1, 2)
            )
        )

    def area(i, j, k):
        return (
            (Y[j][0] - Y[i][0]) * (Y[k][1] - Y[i][1])
            - (Y[k][0] - Y[i][0]) * (Y[j][1] - Y[i][1])
        ) / U

    S2 = sum(area(*u) ** 2 for u in T)
    succ = {u[(u.index(3) + 1) % 3]: u[(u.index(3) + 2) % 3] for u in T if 3 in u}
    neigh = [min(succ)]
    while succ[neigh[-1]] != neigh[0]:
        neigh.append(succ[neigh[-1]])
    e = sum(w(3, i) * w(3, j) * area(3, i, j) for i, j in combinations(neigh, 2))
    V = range(8)

    def deriv(x):
        return [x.derivative(k) for k in V]

    p, q = (w(3, i) for i in (4, 5))
    a, b = map(total, (4, 5))
    c = -w(4, 5)
    D = a * b - c * c
    da, db, dc = map(deriv, (a, b, c))
    dp, dq = map(deriv, (p, q))
    A = [D * dp[k] - da[k] * (b * p - c * q) - dc[k] * (a * q - c * p) for k in V]
    C = [D * dq[k] - dc[k] * (b * p - c * q) - db[k] * (a * q - c * p) for k in V]
    de = [
        sum(
            (w(3, i).derivative(k) * w(3, j) + w(3, i) * w(3, j).derivative(k))
            * area(3, i, j)
            for i, j in combinations(neigh, 2)
        )
        for k in V
    ]
    B = [2 * e * dp[k] - p * de[k] for k in V]
    H = [2 * e * dq[k] - q * de[k] for k in V]

    def term(k, l):
        return (
            6
            * e
            * U
            * (da[k] * (b * dc[l] - c * db[l]) + dc[k] * (a * db[l] - c * dc[l]))
            + 24 * e * A[k] * C[l]
            + 2 * D * (B[k] * C[l] + A[k] * H[l])
        )

    omega = {(i, j): term(i, j) - term(j, i) for i, j in combinations(V, 2)}
    row = {(0): ctx.constant(1)}
    for z in range(2):
        for i in I:
            ds = [Y[x + y - i][z] - Y[i][z] if i in (x, y) else zero for x, y in E]
            out = defaultdict(lambda: zero)
            for mask, coef in row.items():
                for k in V:
                    if not (mask >> k) & 1 and ds[k]:
                        out[mask | (1 << k)] += (
                            (-1) ** ((mask >> k).bit_count()) * coef * ds[k]
                        )
            row = {i: v for i, v in out.items() if v}
    # Divide common determinant factors before the last exterior product.
    for r in range(4):
        if any(v % U for v in row.values()):
            break
        row = {i: v / U for i, v in row.items()}
    else:
        r += 1
    den = 12 - r
    poly = zero
    for (i, j), v in omega.items():
        if v:
            poly += (-1) ** (i + j - 1) * v * row.get(255 ^ (1 << i) ^ (1 << j), zero)
    if poly:
        poly = poly / t[-1]
        while not poly % U:
            poly = poly / U
            den -= 1
        assert poly.total_degree() == 3 * den - 10
        chart_check(T, poly, den)
        return [(poly, den), (poly * S2, den + 2)]
    chart_check(T, poly, den)
    return []


def integrate(poly, k, E, rev=False):
    q = F(2 * k - 1, 2)
    # The factorials include the simplex measure and all Gaussian edge factors.
    out = Counter()
    summ = Counter()
    for mon, v in poly.to_dict().items():
        alpha = Counter()
        for (i, j), m in zip(E, mon):
            alpha[max(i, 2), j] += m + 1
        ij = tuple(int(alpha[e]) for e in combinations(range(2, 6), 2))
        summ[ij] += int(v) * prod(factorial(m) for m in mon)
    for ij, v in summ.items():
        if not v:
            continue
        t, a, d, b, e, c = ij
        assert sum(ij) == 3 * k - 1
        assert (
            max(a, b, c, d, e) < q
            and max(a + c + d, b + c + e) < 2 * q
            and min(a + b + c, d + e + c) > q
            and a + b + c + d + e > 2 * q
        ), ij
        if rev:
            a, d, b, e = d, a, e, b
        scale = F(v, prod(factorial(j - 1) for j in (a, b, c) if j))
        for (i, j, l), coef in panel((a, b, c), q).items():
            out[i - 2 * d, j - 2 * e, l] += coef * scale
    s = [F(), F()]
    f = gamma(q)[0] / factorial(k - 1)
    for ij, v in out.items():
        if v:
            for j, w in enumerate(terminal._with_measure(*ij, q)):
                s[j] += v * w * f
    return s, {a: v for a, v in summ.items() if v}


def times(a, x):
    return [a * v for v in x]


def plus(x, y):
    return [a + b for a, b in zip(x, y, strict=True)]


def pair(x):
    return list(map(str, x))


def three():
    raw = [[F(), F()] for _ in range(2)]
    disks = []
    for T, n in groups().items():
        E = diags(T)
        entry = dict(
            edges=["".join(map(str, e)) for e in E],
            sign=orientation(T),
            labels=n,
            weights=[],
        )
        for i, (poly, k) in enumerate(numerator(T)):
            s, grouped = integrate(poly, k, E)
            assert integrate(poly, k, E, True) == (s, grouped)
            digest = sha256(json.dumps(sorted(grouped.items())).encode()).hexdigest()
            entry["weights"].append(
                dict(
                    k=k,
                    terms=len(poly),
                    grouped=len(grouped),
                    digest=digest,
                    pi_pi3=pair(s),
                )
            )
            raw[i] = plus(raw[i], times(n * orientation(T) * 8, s))
        disks.append(entry)
    return raw, disks


def main():
    raw, disks = three()
    assert orientation(tri(1)[0]) == -1
    A2 = F(-1, 40)
    A4 = [(F(760321, 13608000) + A2 * F(-95, 4536)) / 4, F(-130727, 23224320) / 4]

    def one(h):
        coeff = {
            2: [F(1), F()],
            4: [18 * A2, F()],
            6: plus(times(360, A4), [108 * A2**2, F()]),
        }
        return times(
            -comb(h, 2) * F(96, 5) * factorial(h - 2) * 2 ** (h - 2) / factorial(h + 3),
            coeff[h],
        )

    def three_at(h):
        assert h in (4, 6)
        return times(
            -comb(h, 2) * F(4, 5) * (1 if h == 4 else 48 * A2), raw[(h - 4) // 2]
        )

    assert one(2) == [F(-4, 25), F()]
    coeff = {}
    for h in (4, 6):
        b1, b3 = one(h), three_at(h)
        coeff[h] = dict(b1=pair(b1), b3=pair(b3), sum_b1_b3=pair(plus(b1, b3)))
    return dict(
        one_at_two=pair(one(2)),
        three_pi_pi3=[pair(s) for s in raw],
        coefficients=coeff,
        disks=disks,
    )


if __name__ == "__main__":
    print(json.dumps(main(), indent=2))
