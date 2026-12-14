"""Test current labels, matrix exchanges and the explicit Laurent primitive."""

from collections import Counter
from fractions import Fraction
from itertools import combinations, permutations, product
from functools import lru_cache
from math import comb, factorial, prod
from random import Random
import json
from flint import fmpz_mat

R = range(3)
EPS = tuple((i, j, k, (j - i) * (k - i) * (k - j) // 2) for i, j, k in permutations(R))
E = tuple(tuple(int(i == j) for i in R) for j in R)


def monomials(n):
    for a in range(n + 1):
        for b in range(n - a + 1):
            yield (a, b, n - a - b)


def plus(a, b):
    return a[0] + b[0], a[1] + b[1], a[2] + b[2]


def sub(a, b):
    return a[0] - b[0], a[1] - b[1], a[2] - b[2]


def nz(t):
    return {a: v for a, v in t.items() if v}


def basis(d):
    # (component, eta powers, coefficient).
    for a in monomials(d):
        for i in R:
            if not a[i]:
                yield ((i, a, 1),)
    for b in monomials(d - 1):
        for i in (1, 2):
            yield ((0, plus(b, E[0]), b[i] + 1), (i, plus(b, E[i]), -b[0] - 1))


def label(Y, d):
    g = Counter()
    for i, a, t in Y:
        for h, j, k, s in EPS:
            if i == h:
                g[j, plus(a, E[k])] += s * t
    closed = Counter()
    paired = Counter()
    for (j, a), v in g.items():
        closed[plus(a, E[j])] += v
        for i, h, k, s in EPS:
            if j == h and a[k]:
                paired[i, sub(a, E[k])] += s * v * a[k]
    assert not nz(closed)
    assert nz(paired) == {(i, a): (d + 2) * v for i, a, v in Y}


def labels(limit):
    sizes = []
    for d in range(1, limit + 1):
        modes = list(basis(d))
        assert len(modes) == (d + 1) * (d + 3)
        for Y in modes:
            label(Y, d)
        sizes.append(len(modes))
    return sizes


def angular(Y, d, f):
    # v denotes bar w. After multiplying by (p+d-1)! s^(p+d+3)
    # the result has one w and homogeneous v powers.
    h = sum(f) + d
    c = (-1) ** h
    residual = Counter()
    a = Counter()
    for i, u, t in Y:
        b = plus(u, f)
        for j in R:
            residual[j, i, plus(b, E[j])] += c * factorial(h + 2) * t
            if f[i]:
                value = c * factorial(h + 1) * f[i] * t
                for l in R:
                    residual[j, l, plus(plus(sub(b, E[i]), E[j]), E[l])] -= value
        for axis, k, y, s in EPS:
            if y == i:
                a[axis, plus(b, E[k])] += s * t * c * factorial(h + 1)
    # curl of the proposed primitive including the derivative
    # of the radial denominator
    for (axis, b), t in a.items():
        for j, k, y, s in EPS:
            if y != axis:
                continue
            residual[j, k, b] -= s * t * (h + 2)
            if b[k]:
                for l in R:
                    residual[j, l, plus(sub(b, E[k]), E[l])] += s * t * b[k]
    assert not nz(residual)


def norm(a):
    return (-1) ** sum(a) * prod(map(factorial, a))


def residue(Y, d, f):
    # Start with w^(-1-f). Multiply by w_i first and then differentiate.
    out = Counter()
    for i, u, v in Y:
        if not f[i]:
            continue
        b = sub(f, E[i])
        coef = -v * norm(f)
        for j in R:
            for z in range(u[j]):
                coef *= -1 - b[j] - z
        a = plus(b, u)
        assert coef % norm(a) == 0
        out[a] += coef // norm(a)
    return nz(out)


@lru_cache(None)
def action(Y, f):
    z = Counter()
    for i, a, v in Y:
        if f[i]:
            z[plus(sub(f, E[i]), a)] += v * f[i]
    return nz(z)


def bracket(Y, Z):
    out = Counter()
    for L, M, s in [(Y, Z, 1), (Z, Y, -1)]:
        for i, a, v in M:
            for b, w in action(L, a).items():
                out[i, b] += s * w * v
    return tuple((i, b, w) for (i, b), w in out.items() if w)


def lie():
    modes = [Y for j in range(1, 4) for Y in basis(j)]
    tests = 0
    for Y, Z in product(modes, repeat=2):
        K = bracket(Y, Z)
        for f in [*monomials(2), *monomials(3)]:
            z = Counter()
            for A, B, s in [(Y, Z, 1), (Z, Y, -1)]:
                for a, v in action(B, f).items():
                    for b, w in action(A, a).items():
                        z[b] += s * v * w
            assert nz(z) == action(K, f)
            tests += 1
    return tests


def radial(d, p):
    if d == 1:
        return Fraction(1)
    return sum(
        Fraction((-1) ** j * comb(d - 2, j), factorial(d - 2) * (p + 1 + j))
        for j in range(d - 1)
    )


def radial_check():
    for p, d, e in product(range(2, 16), range(1, 12), range(1, 12)):
        assert (
            radial(d, p) * radial(e, p + d - 1)
            == radial(d + e - 1, p)
            == Fraction(factorial(p), factorial(p + d + e - 2))
        )
    return 14 * 11**2


def bulk():
    checked = 0
    for d in range(1, 7):
        for Y in basis(d):
            for p in range(2, 7):
                for a in monomials(p):
                    angular(Y, d, a)
                    assert residue(Y, d, a) == action(Y, a)
                    checked += 1
    return checked


def matrix_check():
    rng = Random(20261213)
    raw = swaps = nonzero = 0
    for n in range(1, 5):
        matrix = lambda entries: fmpz_mat(n, n, entries)
        mats = [matrix([rng.randrange(-2, 3) for _ in range(n * n)]) for _ in R]
        zero = fmpz_mat(n, n)
        one = matrix([int(i == j) for i, j in product(range(n), repeat=2)])
        units = {
            (i, j): matrix(
                [int(i == u and j == v) for u, v in product(range(n), repeat=2)]
            )
            for i, j in product(range(n), repeat=2)
        }

        def trace(M):
            return sum(int(M[i, i]) for i in range(n))

        def lin(a):
            return sum((mats[i] * a[i] for i in R), zero)

        def dot(a, b):
            return sum(u * v for u, v in zip(a, b))

        for a, b, h in [
            ((1, 2, 3), (1, -2, 0), (2, -1, 0)),
            ((0, -1, 2), (3, 1, 1), (1, 0, 0)),
        ]:
            assert not dot(a, h) and dot(b, h)
            L, M = lin(a), lin(b)
            # Use Q0 beta_i = -[gamma^j,gamma^k] with cyclic indices.
            t = [0, 0, 0]
            for i, j, k, v in EPS:
                t[k] += v * a[i] * b[j]
            assert not dot(a, t) and not dot(b, t)
            exchange = sum(
                (
                    t[i] * (mats[j] * mats[k] - mats[k] * mats[j])
                    for i, j, k, v in EPS
                    if v == 1
                ),
                zero,
            )
            assert exchange == L * M - M * L
            for d, p in product(range(1, 5), range(2, 6)):
                # Only the beta derivative of the first input contributes.
                # Each position in the second input is differentiated separately.
                left = {u: trace(e * L**d) for u, e in units.items()}
                right = {
                    u: sum(trace(M**k * e * M ** (p - 1 - k)) for k in range(p))
                    for u, e in units.items()
                }
                result = sum(v * left[j, i] for (i, j), v in right.items()) * dot(h, b)
                assert result == p * dot(h, b) * trace(L**d * M ** (p - 1))
                raw += 1
                for pos in combinations(range(d + p - 1), d):
                    x = [L if k in pos else M for k in range(d + p - 1)]
                    w = [int(k not in pos) for k in range(d + p - 1)]
                    ordinary = trace(prod(x, start=one))
                    boundary = 0
                    while any(w[k] > w[k + 1] for k in range(len(w) - 1)):
                        i = next(k for k in range(len(w) - 1) if w[k] > w[k + 1])
                        boundary += trace(
                            prod(x[:i] + [exchange] + x[i + 2 :], start=one)
                        )
                        w[i], w[i + 1] = 0, 1
                        x[i], x[i + 1] = L, M
                        swaps += 1
                    assert result == p * dot(h, b) * (ordinary + boundary)
                    nonzero += int(boundary != 0)
    assert nonzero > 0
    return dict(
        raw_matrix_derivatives=raw,
        adjacent_exchanges=swaps,
        nonzero_word_corrections=nonzero,
    )


if __name__ == "__main__":
    print(
        json.dumps(
            dict(
                letters=labels(12),
                matrix=matrix_check(),
                angular_and_laurent=bulk(),
                radial=radial_check(),
                commutators=lie(),
            ),
            indent=2,
        )
    )
