"""Independent determinant checks on conserved integral waves in characteristic 1031."""

from itertools import combinations, permutations
from pathlib import Path
from random import Random

import numpy as np
from flint import nmod_mat

HERE = Path(__file__).resolve().parent
P = 1031


def parity(p):
    return (-1) ** sum(x > y for x, y in combinations(p, 2))


def terms(mask, row, r, m):
    assert len(row) == 25 and 2 * r + 4 * m == 16
    raw = sorted(z for z in row if not 16 <= z < 16 + r + m)
    assert raw == list(range(r)) + list(range(8, 8 + r)) + list(range(32, 32 + 4 * m))
    for j in range(m):
        assert row[5 * j : 5 * j + 4] == list(range(32 + 4 * j, 36 + 4 * j))
    for j in range(5):
        assert len(set(row[5 * j : 5 * j + 5])) == 5
    assert mask == sum(
        1 << i for i in range(r) if row.index(i) // 5 != row.index(i + 8) // 5
    )
    active = [(1, row)]
    for i in range(r):
        if mask >> i & 1:
            active += [
                (-s, [v ^ 8 if v in (i, i + 8) else v for v in z]) for s, z in active
            ]
        else:
            assert row.index(i) + 1 == row.index(i + 8)
    return active


def polarizations(r, m):
    # 0 denotes the varying M in the alternating list. Both orders of the new R pair occur.
    two = [(2 * i, 2 * i + 1) for i in range(r + 2)]
    four = [
        tuple(range(4 * j + 2 * (r + 2), 4 * (j + 1) + 2 * (r + 2)))
        for j in range(m - 1)
    ]
    assert four[-1][-1] == 15
    for u in permutations(two):
        x, y = u[-2:]
        R = u[:-2]
        for perm in permutations(range(m)):
            M = [four[j - 1] if j else x + y for j in perm]
            labels = [-1] * 44
            for i, (a, b) in enumerate(R):
                labels[i] = a
                labels[i + 8] = b
                labels[16 + i] = a
            for j, word in enumerate(M):
                labels[32 + 4 * j : 36 + 4 * j] = word
                labels[16 + r + j] = word[0] if perm[j] else 16
            yield parity(perm), labels, x[0], y[0]


def signs():
    ids = np.zeros((16,) * 5, dtype=np.int32)
    subs = np.array(list(combinations(range(16), 5)))
    for perm in permutations(range(5)):
        ids[tuple(subs[:, perm].T)] = parity(perm) * np.arange(1, len(subs) + 1)
    return ids


def minors(r, m, n):
    rng = Random(610703 + n)
    waves = np.array(
        [rng.randint(-8, 8) for _ in range(5 * 16 * n)], dtype=np.int64
    ).reshape((16, 5, n))
    mom = [*range(0, 2 * (r + 2), 2), *range(2 * (r + 2), 16, 4)]
    waves[0] = -waves[mom[1:]].sum(axis=0)
    assert not waves[mom].sum(axis=0).any()
    # Laplace expansion along row k of the first k rows of the 5 by 16 wave matrix.
    det = {(): 1}
    for k in range(5):
        det = {
            s: sum(
                (-1) ** (k + j) * waves[t, k] * det[s[:j] + s[j + 1 :]]
                for j, t in enumerate(s)
            )
            for s in combinations(range(16), k + 1)
        }
    positive = np.stack(list(det.values()))
    return np.vstack((np.zeros((1, n), dtype=np.int64), positive, -positive[::-1])) % P


def direct():
    # Four two-forms followed by two four-forms, with no variation.
    for u in permutations(range(4)):
        for v in permutations(range(2)):
            labels = [-1] * 44
            for i, m in enumerate(u):
                labels[i] = labels[16 + i] = 2 * m
                labels[8 + i] = 2 * m + 1
            for j, k in enumerate(v):
                labels[20 + j] = 8 + 4 * k
                labels[32 + 4 * j : 36 + 4 * j] = range(8 + 4 * k, 12 + 4 * k)
            yield parity(v), labels, 0, 0


def columns(length):
    lines = (HERE / f"rows{length}.txt").read_text().splitlines()
    (r, m), *cols = [list(map(int, w.split())) for w in lines]
    assert 2 * r + 3 * m == length
    n = len(cols)
    assert (length, n) in [(13, 3), (14, 67)]
    return r, m, cols


def evaluate(length, ids, det, rows):
    r, m, cols = columns(length)
    n = det.shape[1]
    sign, lab, first, second = map(np.array, zip(*rows))

    def factor(choices):
        z = lab[:, choices]
        hole = z == 16
        assert max(hole.sum(axis=1)) <= 1
        a = det[ids[tuple(np.where(hole, first[:, None], z).T)]]
        if not hole.any():
            return a
        b = det[ids[tuple(np.where(hole, second[:, None], z).T)]]
        return a + b * hole.any(axis=1)[:, None]

    matrix = []
    for mask, *row in cols:
        out = np.zeros(n, dtype=np.int64)
        for s, z in terms(mask, row, r, m):
            q = sign[:, None]
            for j in range(5):
                q = q * factor(z[5 * j : 5 * j + 5]) % P
            out += s * q.sum(axis=0)
        matrix.append((out % P).tolist())
    return matrix


def check(length, ids):
    r, m, cols = columns(length)
    n = len(cols)
    mat = evaluate(length, ids, minors(r, m, n), polarizations(r, m))
    value = int(nmod_mat(mat, P).det())
    print(length, "columns", n, "prime", P, "determinant", value)
    assert value == {13: 709, 14: 99}[length]


def basis(ids):
    det = minors(2, 3, 70)
    data = evaluate(13, ids, det, polarizations(2, 3)) + evaluate(
        14, ids, det, direct()
    )
    value = int(nmod_mat(data, P).det())
    print("joint middle basis", len(data), "prime", P, "determinant", value)
    assert value == 336


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    lookup = signs()
    check(13, lookup)
    check(14, lookup)
    basis(lookup)
