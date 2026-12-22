"""Top degree of the even Cartan restrictions at eighteen gauge letters."""

import sys
from collections import Counter
from itertools import product
from random import Random
from subprocess import check_output

import numpy as np
from flint import nmod_mat

WEIGHTS = (
    (18, 0, 0),
    (15, 3, 0),
    (13, 5, 0),
    (12, 6, 0),
    (11, 5, 2),
    (8, 4, 4),
    (14, 0, 0),
    (10, 4, 0),
)
P = 1009


def parts(weight):
    blocks = [
        v
        for v in product(*(range(w + 1) for w in weight))
        if sum(v) and sum(v) % 2 == 0
    ]
    blocks.sort(key=lambda v: (sum(v), v), reverse=True)

    def rec(w, first, left):
        if not any(w):
            yield ()
        elif left:
            for j in range(first, len(blocks)):
                b = blocks[j]
                tail = tuple(a - c for a, c in zip(w, b))
                if min(tail) < 0:
                    continue
                for btail in rec(tail, j, left - 1):
                    yield (b,) + btail

    return list(rec(weight, 0, 8))


def digit(v):
    return "".join("0123456789abcdefghijklmnopqrstuvwxyz"[n] for n in v)


def labels(w):
    return digit(tuple(x for x in w if x))


def raise_label(coeff, j):
    result = Counter()
    for blocks, num in coeff.items():
        if not num:
            continue
        for k, b in enumerate(blocks):
            if b[j]:
                x = list(b)
                x[j] -= 1
                x[j - 1] += 1
                parts = blocks[:k] + (tuple(x),) + blocks[k + 1 :]
                result[tuple(sorted(parts))] += num * b[j]
    assert not any(c % P for c in result.values())


def solve(w, exe):
    basis = parts(w)
    n = len(basis)
    rng = Random(201826)
    N = n + 12
    pts = [tuple(rng.randrange(P) for _ in range(24)) for _ in range(N)]
    power = (0, 3, 5, 6, 7, 8, 14, 4)[WEIGHTS.index(w)]
    inp = "\n".join(" ".join(map(str, (power,) + row)) for row in pts)
    y = list(map(int, check_output([exe], input=inp.encode()).split()))
    assert len(y) == N
    x = np.array(pts, dtype=np.int64).reshape(N, 3, 8)
    powers = [np.ones_like(x)]
    for _ in range(18):
        powers.append(powers[-1] * x % P)
    tr = {}
    for b in {v for B in basis for v in B}:
        v = powers[b[0]][:, 0] * powers[b[1]][:, 1] * powers[b[2]][:, 2]
        tr[b] = 2 * v.sum(axis=1) % P
    mat = np.ones((n, N), dtype=np.int64)
    for j, B in enumerate(basis):
        for v in B:
            mat[j] = mat[j] * tr[v] % P
    system = nmod_mat(mat[:, :n].tolist(), P).transpose()
    answer = [int(v) for v in system.solve(nmod_mat(n, 1, y[:n], P)).entries()]
    assert (mat.T @ np.array(answer) % P == y).all()
    coeff = dict(zip(basis, answer))
    assert n == (29, 220, 438, 556, 2863, 2481, 15, 117)[WEIGHTS.index(w)]
    for j in (1, 2):
        raise_label(coeff, j)
    if w == (8, 4, 4):
        assert 8 * coeff[((8, 0, 0), (0, 4, 0), (0, 0, 4))] % P == 588
        assert 8 * coeff[((6, 0, 0), (2, 4, 0), (0, 0, 4))] % P == 755
        assert Counter(
            tuple(map(sum, B)) for B, num in coeff.items() if num and sum(B[-1]) > 2
        ) == {(8, 4, 4): 63, (6, 6, 4): 63, (4, 4, 4, 4): 42}
    print(
        labels(w), len(basis), sum(a != 0 for a in answer), file=sys.stderr, flush=True
    )
    for B, num in coeff.items():
        if num and sum(B[-1]) > 2:
            print(labels(w), digit(map(sum, B)), *map(digit, B), num, flush=True)


if __name__ == "__main__":
    assert __debug__
    options = {"--mixed": WEIGHTS[5:6], "--fourteen": WEIGHTS[6:]}
    assert len(sys.argv) in (2, 3)
    for weight in options[sys.argv[2]] if len(sys.argv) == 3 else WEIGHTS[:5]:
        solve(weight, sys.argv[1])
