"""Verify the growing word and its exact spectrum on two allowed paths."""

import sys
from collections import Counter
from math import gcd
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import itertools

from braid import ONE, ZERO, Braids


def determinant(a, mat):
    u, v = mat
    return a.mul(u.get(0, ZERO), v.get(1, ZERO)) - a.mul(u.get(1, ZERO), v.get(0, ZERO))


def check(N, M, totals):
    q = N + M
    a = Braids(N, M)
    b = pow(N, -1, q)
    i = (N * b - 1) // q
    j = b - i
    assert 1 <= i < N and 1 <= j < M and N * j - M * i == 1
    mu = (M - j,) * i + (1 - j,) + (-j,) * (N - i - 1)
    labels = (M - mu[0] + mu[-1],) + tuple(x - y for x, y in itertools.pairwise(mu))
    assert sum(mu) == 0 and a.valid(mu)
    assert labels[i:] + labels[:i] == (M - 1, 1) + (0,) * (N - 2)
    packet = sum(max(0, c) for c in mu)
    assert packet == i * (M - j)
    ell = pow(N * N, -1, q)
    if ell % 2 == 0:
        ell += q
    assert gcd(ell, 2 * q) == 1 and 2 <= ell * N % q <= q - 2
    vacuum = -2 * N * N
    for exponent in (-N * N, -N * N + q, q, 2 * N, -2 * N):
        assert a.root(vacuum) != a.root(exponent)
    # Rational functions in the original field, without trigonometric rounding.
    if 2 * b > q:
        i, j, b = N - i, M - j, q - b
    prefix = (0,) * j + tuple(range(1, i))
    paths = (prefix + (0, i), prefix + (i, 0))
    start = (0,) * N
    T = []
    J = []
    for path in paths:
        rows = start
        for letter in path:
            rows = dict(a.options(rows))[letter]
        T.append({paths.index(w): x for w, x in a.action(start, path, b - 1)})
        content = path[: b - 1].count(path[b - 1]) - path[b - 1]
        expected = {path: a.root(2 * N * content)}
        if q <= 20:
            state = {path: ONE}
            for k in (*range(b - 2, -1, -1), *range(b - 1)):
                state = a.generator(start, state, k)
            assert state == expected
            totals["double crossings"] += 1
        J.append({paths.index(path): expected[path]})
    assert determinant(a, T) == -ONE
    Tinv = a.identity(2, -a.phase)
    for k in range(2):
        a.axpy(Tinv[k], ONE, T[k])
    Jinv = [{k: a.inv(J[k][k])} for k in range(2)]
    assert a.compose(T, Tinv) == a.compose(J, Jinv) == a.identity(2)
    C = a.compose(J, T, Jinv, Tinv)
    trace = 2 * ONE + a.root(2) + a.root(-2) - a.root(2 * N) - a.root(-2 * N)
    assert determinant(a, C) == ONE and a.trace(C) == trace
    if q == 5:
        assert a.mul(trace - 2 * ONE, trace - 2 * ONE) == 5
    if (N, M) in ((2, 3), (3, 4), (4, 5), (5, 6), (6, 11)):
        print("ranks", N, M, "packet", packet, "objects", b + 1, "trace", trace)
    totals["paths"] += 2
    totals["pairs"] += 1


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    counts = Counter()
    for q in range(5, 41):
        for n in range(2, q - 1):
            if gcd(q, n) == 1:
                check(n, q - n, counts)
    print("total rank through 40", sorted(counts.items()))
