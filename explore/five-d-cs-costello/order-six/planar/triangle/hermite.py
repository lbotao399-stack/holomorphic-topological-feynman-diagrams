"""Signed cone moments checked against a covariance deformation over the rationals."""

from fractions import Fraction as F
from functools import cache
from hashlib import sha256
from itertools import permutations
from math import comb, factorial, prod
import json

from flint import fmpq as Q, fmpq_mat as Matrix, fmpq_poly as Poly
from tri import tri, sign, diags, count, orientation


def diagonal(row):
    return Matrix([[v * int(i == j) for j in range(len(row))] for i, v in enumerate(row)])


def data(h, index):
    disk = tri(h)[index]
    edges = diags(disk)
    t = [(17 * j + 3) % 11 + 1 for j in range(len(edges))]
    C = Matrix([[int(i == k) - int(j == k) for k in range(3, h + 3)] for i, j in edges])
    X = Matrix([[int(i == k) - int(j == k) for k in (1, 2)] for i, j in edges])
    M = C.transpose() * diagonal(t) * C
    W = X - C * M.inv() * C.transpose() * diagonal(t) * X
    H = Matrix(
        [
            row
            for a in range(2)
            for row in (C.transpose() * diagonal([x[a] for x in W.tolist()])).tolist()
        ]
    )
    R, r = H.rref()
    assert r == 2 * h
    pivots = [next(i for i, v in enumerate(row) if v) for row in R.tolist()]
    K = Matrix(
        [
            [int(i == j) - (R[pivots.index(i), j] if i in pivots else 0) for i in range(3 * h)]
            for j in range(3 * h)
            if j not in pivots
        ]
    )
    assert (H * K.transpose()).rank() == 0
    sgn = orientation(disk) * (1 if Matrix(K.tolist() + H.tolist()).det() > 0 else -1)
    return M, [C.transpose() * diagonal(row) * C for row in K.tolist()], sgn


def partitions(s, total, at=0):
    if at == s:
        if not total:
            yield ()
        return
    for v in range(total + 1):
        for x in partitions(s, total - v, at + 1):
            yield (v,) + x


def log_rows(M, D, w, n):
    h = len(D)
    edges = [(i, j) for i in range(h) for j in range(i) if M[i, j]]
    results = [Q(0)] * (n + 1)
    seen = 0
    for r in range(h // 2, n + 1):
        for q in partitions(len(edges), r):
            deg = [0] * h
            for (i, j), power in zip(edges, q):
                deg[i] += power
                deg[j] += power
            if not all(v % 2 for v in deg):
                continue
            seen += 1
            factor = Q(1)
            H = Matrix(h, h)
            for i, d in enumerate(deg):
                factor *= prod(range(1, d, 2))
                for k in range(h):
                    H[i, k] = -D[k][i, i] * d / w
            for (i, j), power in zip(edges, q):
                factor *= (-M[i, j] / w) ** power / factorial(power)
                for k in range(h):
                    v = D[k][i, j] * power / M[i, j]
                    H[i, k] += v
                    H[j, k] += v
            results[r] += factor * H.det() / (2**h)
    return Poly(results), seen


def pairings(left):
    if not left:
        yield 1, ()
        return
    for k in range(1, len(left)):
        for s, rest in pairings(left[1:k] + left[k + 1 :]):
            yield s * (-1) ** (k - 1), ((left[0], left[k]),) + rest


def gaussian(M, D, w, n):
    h = len(D)
    pieces = lambda A: diagonal([A[j, j] for j in range(h)])
    V = M - pieces(M)
    A = [pieces(x) for x in D]
    B = [x - u for x, u in zip(D, A)]
    inverse = [diagonal([Q(1, w)] * h)]
    coeff = [Q(1, w ** (h // 2))]
    trace = []
    for k in range(1, n + 1):
        x = V * inverse[-1]
        trace.append(sum(x[j, j] for j in range(h)))
        coeff.append(-sum(a * b for a, b in zip(trace, coeff[::-1])) / (2 * k))
        inverse.append(-x / w)

    @cache
    def form(i, j, a, b):
        def term(u, v):
            series = []
            for k in range(n + 1):
                e = A[u] * inverse[k] * A[v]
                if k:
                    e += B[u] * inverse[k - 1] * A[v] + A[u] * inverse[k - 1] * B[v]
                if k >= 2:
                    e += B[u] * inverse[k - 2] * B[v]
                series.append(e[i, j] / 4)
            return Poly(series)

        return term(a, b) - term(b, a)

    result = Poly([0])
    for s, pairs in pairings(tuple(range(h))):
        for perm in permutations(range(h)):
            if not all(perm[i] < perm[i + 1] for i in range(0, h, 2)):
                continue
            term = Poly([s * sign(perm)])
            for k, (i, j) in enumerate(pairs):
                a, b = perm[2 * k : 2 * k + 2]
                term = (term * form(i, j, a, b)).truncate(n + 1)
            result += term
    return (result * Poly(coeff)).truncate(n + 1)


def check(h, index, n):
    M, D, sgn = data(h, index)
    w = 81
    assert all(0 < M[i, i] < w for i in range(h))
    poly, seen = log_rows(M, D, w, n)
    assert poly == gaussian(M, D, w, n)
    assert poly[h // 2] != 0
    rows = [str(sgn * poly[j]) for j in range(n + 1)]
    return dict(
        h=h,
        disk=index,
        through=n,
        graphs=seen,
        leading=rows[h // 2],
        sha256=sha256((" ".join(rows) + "\n").encode()).hexdigest(),
    )


def pair_volume(j):
    b = F(2 * j + 1, 2)
    # Sum the simple and double poles in z=k+b.
    a = (b * b * (3 * b - 2), 4 * b * b, -b * b * (3 * b + 2))
    d = (-b * b * (b - 1), -4 * b**3, -b * b * (b + 1))
    for k in range(6):
        z = b + k
        assert (
            sum(a[i] / (z + i) + d[i] / (z + i) ** 2 for i in range(3))
            == 4 * b * b * (k + 1) / (z * (z + 1) * (z + 2)) ** 2
        )
    assert sum(a) == 0 and sum(d) == -6 * b**3
    base = -sum(
        a[i] * sum(1 / (b + t) for t in range(i)) + d[i] * sum(1 / (b + t) ** 2 for t in range(i))
        for i in range(3)
    )
    assert base == 6 * b * b + 3 * b + 1
    row = (base + 6 * b**3 * sum(F(4, (2 * i + 1) ** 2) for i in range(j)), -3 * b**3)
    return tuple(-2 * F(comb(2 * j, j), 4**j * (2 * j + 1)) * v for v in row)


def tail(h):
    @cache
    def R(n, p, d):
        if p == 0:
            return d**n
        return R(n, p - 1, n * d + 4 * h) + (3 * h + 1) * R(n - 1, p - 1, d)

    m = max(1, 3 * h - 6)
    total = (
        count(3, h)
        * factorial(h)
        * R(h, h, 1)
        * (8 * 51) ** h
        * (2 * h) ** (h // 2)
        * 4**m
        * factorial(m)
    )
    N = 2
    while total * (N + 1) ** (m - 1) * 10**6 >= 2 ** (3 * N // 2):
        N += 2
    return dict(h=h, rolle=R(h, h, 1), prefactor=total, first_even_N_for_1e6_denominator=N)


def run():
    rows = [pair_volume(j) for j in range(33)]
    assert rows[0] == (-8, F(3, 4))
    return dict(
        samples=[check(2, 0, 9), check(4, 9, 8), check(6, 15, 7)],
        pair_weights_1_over_pi_and_pi=[list(map(str, x)) for x in rows[:5]],
        tails=[tail(h) for h in (2, 4, 6)],
    )


if __name__ == "__main__":
    print(json.dumps(run(), indent=2))
