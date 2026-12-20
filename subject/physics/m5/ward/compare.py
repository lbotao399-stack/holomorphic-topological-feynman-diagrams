"""Read a proposed currents.txt and compare every coefficient modulo both boundaries."""

from collections import defaultdict
from itertools import permutations, product
from math import prod
from pathlib import Path
from sys import argv

import flint
from frame import sectors, tags, words
from jacobi import det, dot, elem, mat, skew, vec


def rank_one_word(R, U):
    if len(U) == 4:
        return skew(U[0], U[1]) * skew(U[2], U[3])
    if len(U) == 2:
        u, v = U
        for r in R[::-1]:
            v = mat(r, v)
        return skew(u, v)

    def trace(L, R):
        i, j, k = L
        e, h, f = R
        return 2 * j * h + i * f + k * e

    return prod(trace(L, R) for L, R in zip(R[0::2], R[1::2]))


def tensor(row, contract):
    x, a, o = row[:3]
    sec = x, a, o
    if not contract[sec]:
        return [0, 0]
    pol = [elem(k, i) for k, i in zip(tags(sec), row[3:7])]
    p = [vec(3, i) for i in range(3)] + [(-1, -1, -1)]
    out = [0, 0]
    for X, A, O in product(
        permutations(range(x)),
        permutations(range(x, x + a)),
        permutations(range(x + a, 4)),
    ):
        spin = rank_one_word([pol[j][0] for j in A], [pol[j][1] for j in O])
        if not spin:
            continue
        scale = spin * (-1) ** sum(
            i > j for w in (X, A) for l, i in enumerate(w) for j in w[l + 1 :]
        )
        lower = [p[i] for i in X + A + O] + [pol[j][0] for j in O]
        for v, ds, c in contract[sec]:
            t = (
                scale
                * prod(dot(pol[i][0], lower[j]) for i, j in zip(X, v))
                * prod(det([lower[j] for j in d]) for d in ds)
            )
            for b, k in enumerate(c):
                out[b] += t * k
    return out


def compare(path):
    contract = defaultdict(list)
    for line in Path(path).read_text().splitlines():
        kind, v, d, *c = line.split()
        if len(kind) != 4 or c == ["0", "0"]:
            continue
        contract[tuple(kind.count(b) for b in "XAO")].append(
            (
                tuple(map(int, v.replace("-", ""))),
                [tuple(map(int, t)) for t in d.split(",")],
                list(map(int, c)),
            )
        )
    terms = [
        tuple(map(int, l.split())) for l in Path("frame.in").read_text().splitlines()
    ]
    assert [r[:7] for r in terms] == [s + w for s in sectors(4) for w in words(s)]
    L = flint.fmpq_mat([r[7:] for r in terms])
    R = flint.fmpq_mat([tensor(r, contract) for r in terms])
    M = flint.fmpq_mat([a + b for a, b in zip(L.tolist(), R.tolist())])
    H, n = M.rref()
    assert n == 4 and L.rank() == 4 and R.rank() == 2
    c = flint.fmpq_mat([r[4:] for r in H.tolist()[:4]])
    assert L * c == R
    assert c == flint.fmpq_mat([[3, 0], [0, 3], [12, 3], [-24, -6]])
    print("Compared", len(terms), "rows. Columns in the independent frame basis")
    print(c)


if __name__ == "__main__":
    compare(argv[1])
