"""Rank of the projection with arbitrary tangent high polarizations."""

import runpy
import subprocess
from itertools import combinations
from pathlib import Path
from tempfile import TemporaryDirectory

from flint import nmod_mat

HERE = Path(__file__).resolve().parent
PLANAR = runpy.run_path(str(HERE / "planar.py"))
P = PLANAR["P"]

HIGH4 = [
    [(3, 2, -4), (2, -4, -1), (-2, 3, 3), (-3, -1, 2)],
    [(-1, 3, -1), (-4, -4, 1), (1, -2, 0), (4, 3, 0)],
    [(-1, -2, 4), (-3, -1, -2), (-3, 2, 4), (7, 1, -6)],
]
HIGH3 = [
    [(3, 2, -4), (2, -4, -1), (-2, 3, 3), (-3, -1, 2)],
    [(-1, 3, -1), (-4, -4, 1), (1, -2, 0), (4, 3, 0)],
    [(-1, -2, 4), (-3, -1, -2), (-3, 2, 4), (7, 1, -6)],
    [(4, -4, 3), (1, -3, 4), (-4, -2, 0), (-1, 9, -7)],
    [(-4, 1, 1), (-2, 3, 4), (4, 4, 3), (2, -8, -8)],
]

# The first five all-form seeds and one two-vector seed are already in planar.py.
ALL_FORMS = PLANAR["SEEDS"][:5] + [
    [
        [0, 1, 4],
        [2, 3, 7],
        [4, 5, 7],
        [6, 7, 3],
        [8, 3, 5, 9],
        [9, 0, 4, 10],
        [10, 4, 6, 8],
        [0, 1, 2, 3, 4],
    ],
    [
        [0, 1, 3],
        [2, 3, 10],
        [4, 5, 1],
        [6, 7, 3],
        [8, 2, 5, 6],
        [9, 0, 2, 4],
        [10, 0, 5, 8],
        [0, 2, 5, 7, 9],
    ],
    [
        [0, 1, 6],
        [2, 3, 10],
        [4, 5, 10],
        [6, 7, 1],
        [8, 0, 2, 4],
        [9, 0, 2, 5],
        [10, 0, 3, 8],
        [0, 1, 2, 7, 9],
    ],
]
MIXED = (
    [
        [
            [6, 9],
            [2, 3, 8],
            [4, 5, 8],
            [6, 7, 10],
            [8, 6, 3, 0],
            [9, 1, 6, 4],
            [10, 8, 7, 2],
            [6, 8, 1, 5, 0],
        ]
    ]
    + PLANAR["SEEDS"][5:6]
    + [
        [
            [4, 10],
            [2, 3, 5],
            [4, 5, 3],
            [6, 7, 4],
            [8, 1, 4, 6],
            [9, 1, 2, 8],
            [10, 1, 4, 0],
            [4, 3, 9, 0, 7],
        ]
    ]
)

E = (1, 0)
F = (0, 1)
ZERO = (0, 0)


def dot(p, q):
    return sum(a * b for a, b in zip(p, q))


def add(*p):
    return tuple(map(sum, zip(*p)))


def negative(x):
    return tuple(-v for v in x)


def hamiltonian(x):
    return (x[1], -x[0])


def shifted(r, high):
    # One high shift by E. At r=4 it is on the mixed vector.
    # At r=3 it is on the first high second-plane Hamiltonian.
    x = (
        [E, (0, 2), (1, 1), (1, -1), E, F, E]
        if r == 4
        else [E, (0, 2), (1, 1), E, F, E, F]
    )
    x.append(negative(add(*x, E)))
    W = [(p + (0, 0, 0), hamiltonian(p) + ZERO) for p in x[:r]]
    for i, H in enumerate(high):
        p = (E if i == (0 if r == 4 else 2) else ZERO) + tuple(H)
        if r == 4 and i == 0:
            v = (H[0], 0, -1, 0)
        elif r == 3 and i < 2:
            v = (E if i == 0 else F) + ZERO
        elif i < 7 - r:
            v = ZERO + hamiltonian(H)
        else:
            W.extend((a + (0, 0, 0), ZERO + ZERO) for a in x[r:])
            v = ZERO + ZERO
        W.append((p, v))
    if r == 3:
        W.extend((a + (0, 0, 0), ZERO + ZERO) for a in x[r:])
    return W


def fusions(r, W):
    # High-high mergers leave rank at most four.
    for i, j in combinations(range(12), 2):
        if i >= 7 or (r <= i < j < 7) or (r <= i and j >= 7 + 8 - r):
            continue
        p, v = W[i]
        q, u = W[j]
        x = dot(p, u)
        y = dot(q, v)
        if not (x or y):
            continue
        t = add(p, q)
        R = W[:i] + W[i + 1 : j] + W[j + 1 :]
        if j < 7:
            b = tuple(y * z - x * w for z, w in zip(u, v))
            if not any(b):
                continue
            yield (-1) ** (i + j), [(t, b)] + R
        else:
            yield (-1) ** (1 + i) * y, R + [(t, u)]


def tests():
    waves = [(3, PLANAR["waves"](h, PLANAR["LOW"])) for h in PLANAR["HIGH"][:6]]
    waves += [(4, shifted(4, h)) for h in HIGH4] + [(3, shifted(3, h)) for h in HIGH3]
    lines = [str(len(waves))]
    for r, W in waves:
        assert len(W) == 12 and all(not dot(p, v) for p, v in W)
        assert all(any(u) == (i < 7) for i, (p, u) in enumerate(W))
        assert not any(add(*(p for p, v in W)))
        rows = list(fusions(r, W))
        lines.append(str(len(rows)))
        for sign, word in rows:
            assert len(word) == 11 and all(not dot(p, v) for p, v in word)
            assert not any(add(*(p for p, v in word)))
            lines.append(
                str(sign) + " " + " ".join(str(x) for p, v in word for x in p + v)
            )
    return lines


def batch(exe, seeds, lines):
    book = [str(len(seeds))]
    for S in seeds:
        nvec = 2 if len(S[0]) == 2 else 0
        assert list(map(len, S)) == [3 - nvec // 2] + [3] * 3 + [4] * 3 + [5]
        assert 2 * (sum(map(len, S)) - 11) - (11 - nvec) == 25
        assert [i for t in S[nvec // 2 : 4] for i in t[:2]] + [
            t[0] for t in S[4:7]
        ] == list(range(nvec, 11))
        assert all(len(t) == len(set(t)) and all(0 <= i < 11 for i in t) for t in S)
        assert min(sum(i in t for t in S) for i in range(11)) >= 2
        book.append(str(nvec) + " " + " ".join(str(i) for t in S for i in t))
    raw = subprocess.check_output(
        [exe], input="\n".join(book + lines) + "\n", text=True
    )
    rows = [list(map(int, x.split())) for x in raw.splitlines()]
    assert len(rows) == 14 and all(len(x) == len(seeds) + 1 for x in rows)
    # The last column from planar.cpp is its in-place sign control.
    return [x[:-1] for x in rows]


def main():
    if not __debug__:
        raise RuntimeError("Assertions required")
    lines = tests()
    with TemporaryDirectory() as folder:
        exe = Path(folder) / "tangent"
        subprocess.run(
            ["clang++", "-O3", "-std=c++17", "-ftrapv", HERE / "planar.cpp", "-o", exe],
            check=True,
        )
        # The existing evaluator accepts one two-vector seed last in each batch.
        table = [[] for _ in range(14)]
        for i, mixed in enumerate(MIXED):
            choices = (ALL_FORMS if i == 0 else []) + [mixed]
            for row, values in zip(table, batch(exe, choices, lines)):
                row.extend(values)
    A = nmod_mat(table, P)
    assert A.nrows() == 14 and A.ncols() == 11 and A.rank() == 11
    minor = nmod_mat(table[:11], P)
    assert minor.det()
    for row in A.tolist():
        print(*row)
    print("first eleven rows determinant modulo", P, int(minor.det()))


if __name__ == "__main__":
    main()
