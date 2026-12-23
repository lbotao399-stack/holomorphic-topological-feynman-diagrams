"""Regular common-factor component at eighth order, over the prime field 1009."""

from functools import lru_cache
from itertools import combinations_with_replacement, product
from math import factorial, prod

import numpy as np
from flint import nmod_mat

P = 1009
# Each column gives a coefficient of the degree-five curve in covectors.
Z = np.array(
    [
        [781, 87, 926, 163, 402],
        [945, 823, 635, 412, 429],
        [0, 0, 0, 0, 0],
        [0, 0, 0, 0, 0],
        [849, 602, 652, 268, 836],
        [115, 530, 515, 182, 987],
    ],
    dtype=np.int64,
).T


def rank(rows):
    return nmod_mat((rows % P).tolist(), P).rank()


def kernel(rows):
    A = rows.copy() % P
    _, n = A.shape
    pivots = []
    for j in range(n):
        i = len(pivots)
        indices = np.flatnonzero(A[i:, j])
        if not len(indices):
            continue
        A[[i, i + indices[0]]] = A[[i + indices[0], i]]
        A[i] = A[i] * pow(int(A[i, j]), -1, P) % P
        multipliers = A[:, j].copy()
        multipliers[i] = 0
        A = (A - multipliers[:, None] * A[i]) % P
        pivots.append(j)
    out = np.zeros((n - len(pivots), n), dtype=np.int64)
    for i, j in enumerate(k for k in range(n) if k not in pivots):
        out[i, j] = 1
        out[i, pivots] = -A[: len(pivots), j]
    assert not np.any((rows @ out.T) % P)
    assert len(pivots) == rank(rows)
    return out % P


def quartic():
    # r=diag(1,2,3,4,5). In the quotient by the rational normal quartic
    # its three coefficients are the following symmetric quadrics.
    quadrics = [
        {(i, i): i + 2 for i in range(4)},
        {(i, i + 1): -2 * (i + 2) for i in range(3)},
        {(i, i): i + 1 for i in range(4)},
    ]
    for d, selected, expected in (
        (2, [0, 1, 4], -4),
        (3, [0, 1, 2, 3, 4, 5, 6, 7, 8, 10, 11, 12], 1024),
    ):
        cols = list(combinations_with_replacement(range(4), d))
        rows = []
        for poly in quadrics:
            for x in combinations_with_replacement(range(4), d - 2):
                row = [0] * len(cols)
                for q, c in poly.items():
                    row[cols.index(tuple(sorted(q + x)))] += c
                rows.append(row)
        A = np.array(rows)[:, selected]
        assert nmod_mat(A.tolist(), P).det() == expected % P
    print("quartic, nonzero minors of sizes 3 and 12")


@lru_cache(None)
def residues(n):
    return [
        b for b in product((0, 1), repeat=5) if sum(b) <= n and (n - sum(b)) % 3 == 0
    ]


def compositions(s, d=5):
    if d == 1:
        yield (s,)
    else:
        for i in range(s + 1):
            for a in compositions(s - i, d - 1):
                yield (i, *a)


@lru_cache(None)
def power(i, n):
    if n == 0:
        return np.array([1], dtype=np.int64)
    return np.convolve(Z[i], power(i, n - 1)) % P


@lru_cache(None)
def moment(n):
    # Coefficients of z(t)^n modulo the divergence-free variations of R.
    out = np.zeros((5 * n + 1, len(residues(n))), dtype=np.int64)
    for col, b in enumerate(residues(n)):
        for k in compositions((n - sum(b)) // 3):
            exponents = [3 * y + t for y, t in zip(k, b)]
            factor = factorial(n) // prod(factorial(t) for t in exponents)
            poly = np.array([1], dtype=np.int64)
            for i, deg in enumerate(exponents):
                factor *= prod(range(b[i] + 1, deg, 3))
                poly = np.convolve(poly, power(i, deg)) % P
            out[:, col] += (factor % P) * poly
    return out % P


def sections(n, degree):
    dim = len(residues(n))
    blocks = []
    for s in range(n, -1, -3):
        coeffs = moment(s)
        # The factor from multiplying by R is scalar and nonzero.
        assert all((k + 5) % P for k in range(s, n, 3))
        rows = np.zeros((len(coeffs) + degree, degree + 1, dim), dtype=np.int64)
        ids = [residues(n).index(b) for b in residues(s)]
        for k in range(degree + 1):
            rows[k : k + len(coeffs), k, ids] = coeffs
        blocks.append(rows.reshape(len(rows), -1))
    space = kernel(np.concatenate(blocks))
    return space.reshape(-1, degree + 1, dim)


def generators(n):
    low, cubic, quartic = (sections(n, d) for d in (2, 3, 4))
    expected = {4: (0, 7, 15), 5: (0, 1, 10)}.get(n, (0, 0, 0))
    dims = len(low), len(cubic), len(quartic)
    assert dims == expected
    print("degree", n, "section dimensions", *dims)
    if n >= 6:
        return
    current = np.concatenate(
        (
            np.pad(cubic, ((0, 0), (0, 1), (0, 0))),
            np.pad(cubic, ((0, 0), (1, 0), (0, 0))),
        )
    )
    extra = []
    assert rank(current.reshape(len(current), -1)) == len(current)
    for vector in quartic:
        new = np.concatenate((current, vector[None]))
        if rank(new.reshape(len(new), -1)) > len(current):
            current = new
            extra.append(vector)
    assert len(current) == len(quartic)
    return cubic, np.array(extra)


def products(a, b, c, shift=0):
    # All three slots are ordered. Record just the two missing powers.
    out = []
    for degree in (3, 7):
        values = np.zeros(
            (len(a), len(b), len(c), a.shape[2], b.shape[2], c.shape[2]), dtype=np.int64
        )
        for i, j in product(range(a.shape[1]), range(b.shape[1])):
            k = degree - i - j - shift
            if 0 <= k < c.shape[1]:
                values += np.einsum("ai,bj,ck->abcijk", a[:, i], b[:, j], c[:, k])
        out.append(values.reshape(len(a) * len(b) * len(c), -1) % P)
    return np.concatenate(out, axis=1)


def triples():
    assert rank(Z) == 4
    gens = {n: generators(n) for n in range(4, 9)}
    for degrees, expected in (
        ((4, 4, 4), 833),
        ((4, 4, 5), 504),
        ((4, 5, 5), 127),
        ((5, 5, 5), 26),
    ):
        a, b, c = (gens[n] for n in degrees)
        rows = np.concatenate(
            (
                products(a[0], b[0], c[0]),
                products(a[0], b[0], c[0], 1),
                products(a[1], b[0], c[0]),
                products(a[0], b[1], c[0]),
                products(a[0], b[0], c[1]),
            )
        )
        result = rank(rows)
        assert result == len(rows) == expected
        print("ordered triple", *degrees, "rank", result, "of", len(rows))


if __name__ == "__main__":
    quartic()
    triples()
