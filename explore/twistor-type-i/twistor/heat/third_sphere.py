"""Finite four-slot obstruction and lifting matrices on unrestricted momenta.

Rows use product_i U_i(k_j), with k3 eliminated by conservation.
The common determinant power is removed after its parity is included.
"""

from itertools import permutations, product
from collections import Counter
from hashlib import sha256
from math import prod
import json
import sympy as sy


def sign(p):
    return (-1) ** sum(a > b for i, a in enumerate(p) for b in p[i + 1 :])


def acted(t, p):
    v = [None] * len(p)
    for i, j in enumerate(t):
        v[p[i]] = p[j]
    return tuple(v)


def orbit(m, parity):
    """Columns of the full signed orbit sum, without division."""
    labels = list(product(range(3), repeat=m))
    rows = []
    for t in labels:
        v = Counter()
        for p in permutations(range(m)):
            h = acted(t, p)
            for c in product(*(range(3) if i == 3 else [i] for i in h)):
                v[c] += sign(p) ** (1 + parity) * (-1) ** h.count(3)
        rows.append([v[x] for x in labels])
    return sy.Matrix(rows).T


def differential():
    triples = list(product(range(3), repeat=3))
    order = list(product(range(3), repeat=4))
    mat = sy.zeros(len(order), len(triples))
    for j, t in enumerate(triples):
        for i in range(4):
            keep = [a for a in range(4) if a != i]
            choices = [keep[a] for a in t]
            choices.insert(i, i)
            for c in product(*(range(3) if a == 3 else [a] for a in choices)):
                mat[order.index(c), j] += (-1) ** (i + choices.count(3))
    return mat


def test():
    a = orbit(3, 0)
    b = orbit(4, 0)
    m = differential() * a
    assert b * m == 24 * m
    assert len(b.rref()[1]) == 3 and len(a.rref()[1]) == 4
    cols = m.rref()[1]
    assert len(cols) == 3
    w = m[:, cols]
    rows = w.T.rref()[1]
    inv = w[rows, :].inv()
    assert w * inv * b[rows, :] == b
    # Transverse vectors in each row. At k3 take the two consecutive differences.
    allowed = ((1, 2), (0, 2), (0, 1))

    def direction(i, j, r):
        if i < 3:
            return int(allowed[i][j] == r)
        return int(j == r) - int(j + 1 == r)

    tr = sy.Matrix(
        [
            [
                prod(direction(i, v[i], t[i]) for i in range(4))
                for t in product(range(3), repeat=4)
            ]
            for v in product(range(2), repeat=4)
        ]
    )
    assert tr.rank() == 16 and (tr * b).is_zero_matrix
    odd = orbit(4, 1)
    assert odd.rank() == 6 and (tr * odd).rank() == 1

    def words(ids, m):
        labels = list(product(range(3), repeat=m))
        return ["".join(map(str, labels[i])) for i in ids]

    return dict(
        columns=words(cols, 3),
        rows=words(rows, 4),
        matrix=w[rows, :].tolist(),
        inverse=[[str(z) for z in line] for line in inv.tolist()],
        ranks=[4, 3, 3, 0, 6, 1],
        checked=b.rows * b.cols,
        sha256=sha256(str((a, b, tr, m)).encode()).hexdigest(),
    )


if __name__ == "__main__":
    print(json.dumps(test(), default=int, indent=2))
