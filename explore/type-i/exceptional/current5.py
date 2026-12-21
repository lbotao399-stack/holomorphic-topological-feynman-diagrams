"""Integrated fifth-order current ranks from transverse vector polarizations."""

import sys
from functools import cache
from itertools import combinations, permutations
from pathlib import Path
from random import Random

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from current4 import sectors

P = 1009


def sign(row):
    return (-1) ** sum(i > j for i, j in combinations(row, 2))


def wedge(rows):
    """Alternating volume by cofactor expansion on the last five axes."""
    cols = {0: 1}
    for j, row in enumerate(rows):
        new = {}
        for mask in range(1, 32):
            if mask.bit_count() != j + 1:
                continue
            indices = [i for i in range(5) if mask & (1 << i)]
            new[mask] = sum(
                ((-1) ** a) * row[..., i] * cols[mask ^ (1 << i)]
                for a, i in enumerate(indices[::-1])
            )
        cols = new
    return cols[31] % P


def vector(rows):
    """Contraction with an arbitrary covector is volume(rows, covector)."""
    frame = np.eye(5, dtype=np.int64)
    return np.stack([wedge((*rows, t)) for t in frame], axis=-1)


def minor(columns):
    t = np.stack(columns, axis=1) % P
    n = len(columns)
    assert t.shape == (n, n)
    det = 1
    for i in range(n):
        nz = np.flatnonzero(t[i:, i])
        if not nz.size:
            return 0
        j = i + int(nz[0])
        if i != j:
            t[[i, j]] = t[[j, i]]
            det = -det
        d = int(t[i, i])
        det = det * d % P
        t[i] = t[i] * pow(d, -1, P) % P
        t[i + 1 :] = (t[i + 1 :] - t[i + 1 :, i, None] * t[i]) % P
    return det


def probes(r, m, n):
    """Make r+2 two-forms and m-1 transverse vectors. Enforce total momentum."""
    rng = Random(7123 + r)

    def sample(count):
        return np.array(
            [rng.randrange(-3, 4) for _ in range(5 * n * count)], dtype=np.int64
        ).reshape(n, count, 5)

    p = sample(r + m + 1)
    p[:, -1] = -p[:, :-1].sum(axis=1)
    v = sample(r + 2)
    assert not np.any(p.sum(axis=1))
    q = p[:, r + 2 :]
    tensor = sample(5 * (m - 1)).reshape(n, m - 1, 5, 5)
    X = np.einsum("...ij,...j->...i", tensor - tensor.swapaxes(-2, -1), q)
    assert not np.any((X * q).sum(axis=-1))
    # Give both inserted two-forms to vector zero. The skew permutation
    # below accounts for all insertion positions with their Koszul signs.
    assignments = [
        (a, b)
        for a in permutations(range(r + 2))
        if a[r] < a[r + 1]
        for b in permutations(range(m))
    ]
    u = np.array([a for a, b in assignments])
    w = np.array([b for a, b in assignments])
    signs = np.array([sign(b) for a, b in assignments])
    p0, v0 = p[:, u[:, r]], v[:, u[:, r]]
    p1, v1 = p[:, u[:, r + 1]], v[:, u[:, r + 1]]
    inserted = vector((p0, v0, p1, v1))
    t = p0 + p1
    assert not np.any((inserted * t).sum(axis=-1) % P)

    def put(new, old, j):
        return np.where((w[:, j] == 0)[None, :, None], new, old[:, w[:, j] - 1])

    momenta = [p[:, u[:, j]] for j in range(r)] + [put(t, q, j) for j in range(m)]
    polarizations = [v[:, u[:, j]] for j in range(r)]
    vectors = [put(inserted, X, j) for j in range(m)]
    return momenta, polarizations, vectors, signs


def evaluate(r, m, rows):
    n = len(rows) + int(r == 4)
    p, v, x, signs = probes(r, m, n)

    @cache
    def single(i, a, b, c):
        return wedge((p[i], v[i], p[a], p[b], p[c]))

    @cache
    def double(k):
        return wedge((p[0], v[0], p[3], v[3], p[k]))

    @cache
    def dot(i, j):
        return (p[j] * x[i - r]).sum(axis=-1) % P

    def polar(*factors):
        t = signs
        for f in factors:
            t = t * f % P
        return t.sum(axis=1) % P

    columns = []
    for row in rows:
        a, b, c, d, e, f, g, h, i = map(int, row)
        if r == 2:
            cols = (
                single(0, a, b, c),
                single(1, d, e, f),
                dot(2, g),
                dot(3, h),
                dot(4, i),
            )
        else:
            cols = (
                double(a),
                single(1, b, c, d),
                single(2, e, f, g),
                dot(4, h),
                dot(5, i),
            )
        columns.append(polar(*cols))
    if r == 4:
        # Contract the fourth two-form with the first vector. Its other
        # covector occupies the third position in the first determinant.
        interior = (
            dot(4, 3)[..., None] * v[3] - (v[3] * x[0]).sum(axis=-1)[..., None] * p[3]
        )
        W = wedge((p[0], v[0], interior % P, p[4], p[1]))
        columns.append(polar(W, single(1, 4, 5, 2), single(2, 5, 1, 0), dot(5, 1)))
    value = minor(columns)
    assert value
    print(
        "R,M", r, m, "assignments", len(signs), "minor", n, "determinant mod", P, value
    )
    single.cache_clear()
    double.cache_clear()
    dot.cache_clear()
    return n


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    spaces = {}
    for length in (13, 14, 15):
        for fields, values, count in sectors(5, length):
            print("length", length, fields, values, count)
            spaces[fields] = count
    assert spaces == {(2, 3): 3, (4, 2): 70, (6, 1): 227, (0, 5): 2}
    rows = (HERE / "current5.txt").read_text().splitlines()
    assert len(rows) == 69
    a = evaluate(2, 3, rows[:3])
    b = evaluate(4, 2, rows[3:])
    assert a == spaces[2, 3] and a + b == spaces[4, 2]
    print("cohomology at lengths 13 and 14:", spaces[2, 3] - a, spaces[4, 2] - a - b)
