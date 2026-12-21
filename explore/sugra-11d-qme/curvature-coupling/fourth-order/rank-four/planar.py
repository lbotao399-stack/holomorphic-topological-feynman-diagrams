"""Six independent corrections on the separately balanced eight-plus-four family."""

import subprocess
from itertools import combinations
from pathlib import Path
from tempfile import TemporaryDirectory

from flint import nmod_mat

P = 127
LOW = [(1, 0), (0, 2), (1, 1), (1, 0), (0, 1), (1, 0), (0, 1), (-4, -5)]
HIGH = [
    [[2, 0, -1], [1, -1, -2], [0, 2, 0], [-3, -1, 3]],
    [[2, -1, 1], [0, 2, 2], [2, 2, 0], [-4, -3, -3]],
    [[1, -1, -2], [-2, -1, 2], [-1, -1, 0], [2, 3, 0]],
    [[2, 2, 0], [-2, 2, 1], [-1, 2, -1], [1, -6, 0]],
    [[-1, 2, 0], [1, 2, -1], [2, 1, 2], [-2, -5, -1]],
    [[1, 0, 0], [0, 1, 0], [-1, 0, 1], [0, -1, -1]],
    [[1, 0, 1], [-2, 1, 0], [0, -2, 2], [1, 1, -3]],
    [[-1, 2, 0], [-2, 1, 1], [-2, 0, -1], [5, -3, 0]],
    [[-2, 1, 2], [-1, 0, -1], [2, 1, 0], [1, -2, -1]],
]
SEEDS = [
    [
        [0, 1, 5],
        [2, 3, 0],
        [4, 5, 10],
        [6, 7, 4],
        [8, 1, 6, 7],
        [9, 5, 7, 8],
        [10, 2, 5, 7],
        [3, 5, 7, 9, 10],
    ],
    [
        [0, 1, 2],
        [2, 3, 9],
        [4, 5, 6],
        [6, 7, 0],
        [8, 5, 7, 10],
        [9, 0, 1, 5],
        [10, 2, 4, 5],
        [0, 2, 3, 4, 8],
    ],
    [
        [0, 1, 10],
        [2, 3, 0],
        [4, 5, 3],
        [6, 7, 5],
        [8, 1, 4, 6],
        [9, 1, 5, 6],
        [10, 3, 7, 9],
        [1, 2, 3, 8, 10],
    ],
    [
        [0, 1, 9],
        [2, 3, 10],
        [4, 5, 10],
        [6, 7, 8],
        [8, 1, 7, 9],
        [9, 2, 6, 7],
        [10, 0, 1, 5],
        [0, 3, 4, 9, 10],
    ],
    [
        [0, 1, 10],
        [2, 3, 6],
        [4, 5, 10],
        [6, 7, 1],
        [8, 1, 3, 4],
        [9, 3, 5, 8],
        [10, 1, 2, 5],
        [0, 3, 5, 7, 9],
    ],
    [
        [3, 9],
        [2, 3, 7],
        [4, 5, 0],
        [6, 7, 5],
        [8, 5, 3, 6],
        [9, 5, 4, 2],
        [10, 1, 3, 8],
        [3, 4, 1, 10, 0],
    ],
]


def area(x, y):
    return x[0] * y[1] - x[1] * y[0]


def polynomial_row(H):
    a, b, c, d = H
    assert not any(map(sum, zip(a, b, c, d)))
    t = area(b, c)
    u = area(c, a)
    v = area(a, b)
    det = a[2] * t + b[2] * u + c[2] * v
    U = t + u - v
    V = (t - u) ** 2
    W = v**2
    return [det * V * v * y for y in (U**4, U**2 * V, U**2 * W, V**2, V * W, W**2)]


def waves(H, low):
    W = [((a, b, 0, 0, 0), (b, -a, 0, 0)) for a, b in low[:3]]
    W += [
        ((0, 0, a, b, c), [(1, 0, 0, 0), (0, 1, 0, 0), (0, 0, b, -a), (0, 0, b, -a)][i])
        for i, (a, b, c) in enumerate(H)
    ]
    W += [((a, b, 0, 0, 0), (0, 0, 0, 0)) for a, b in low[3:]]
    assert not any(map(sum, zip(*(p for p, u in W))))
    return W


def fusions(W):
    for i, j in combinations(range(12), 2):
        if i >= 7 or (3 <= i < j < 7):
            continue
        p, v = W[i]
        q, u = W[j]
        x = sum(a * b for a, b in zip(p, u))
        y = sum(a * b for a, b in zip(q, v))
        if not (x or y):
            continue
        t = tuple(a + b for a, b in zip(p, q))
        R = W[:i] + W[i + 1 : j] + W[j + 1 :]
        if j < 7:
            b = tuple(y * z - x * w for z, w in zip(u, v))
            if not any(b):
                continue
            yield (-1) ** (i + j), [(t, b)] + R
        else:
            yield (-1) ** (1 + i) * y, R + [(t, u)]


def main():
    if not __debug__:
        raise RuntimeError("Assertions required")
    profiles = [polynomial_row(h) for h in HIGH]
    pol = nmod_mat(profiles[:6], P)
    print("polynomial determinant modulo", P, int(pol.det()))
    assert pol.det()
    lines = [str(len(SEEDS))]
    for S in SEEDS:
        nvec = 2 if len(S[0]) == 2 else 0
        assert list(map(len, S)) == [3 - nvec // 2] + [3] * 3 + [4] * 3 + [5]
        assert 2 * (sum(map(len, S)) - 11) - (11 - nvec) == 25
        assert [i for t in S[nvec // 2 : 4] for i in t[:2]] + [
            t[0] for t in S[4:7]
        ] == list(range(nvec, 11))
        assert all(len(t) == len(set(t)) and all(0 <= i < 11 for i in t) for t in S)
        assert min(sum(i in t for t in S) for i in range(11)) >= 2
        lines.append(str(nvec) + " " + " ".join(str(i) for t in S for i in t))
    lines.append(str(len(HIGH)))
    for h in HIGH:
        B = list(fusions(waves(h, LOW)))
        assert len(B) == 24
        lines.append(str(len(B)))
        for s, w in B:
            assert len(w) == 11
            assert all(not sum(x * y for x, y in zip(p, v)) for p, v in w)
            assert not any(map(sum, zip(*(p for p, v in w))))
            lines.append(str(s) + " " + " ".join(str(k) for p, v in w for k in p + v))
    with TemporaryDirectory() as tmp:
        exe = Path(tmp) / "planar"
        subprocess.run(
            [
                "clang++",
                "-O3",
                "-std=c++17",
                "-ftrapv",
                Path(__file__).with_suffix(".cpp"),
                "-o",
                exe,
            ],
            check=True,
        )
        out = subprocess.check_output([exe], input="\n".join(lines) + "\n", text=True)
    rows = [list(map(int, x.split())) for x in out.splitlines()]
    assert all(len(row) == 7 for row in rows)
    A = nmod_mat([row[:6] for row in rows], P)
    bad = nmod_mat([prof + [row[-1]] for prof, row in zip(profiles, rows)], P)
    assert bad.rank() == 7
    assert A.nrows() == len(HIGH) and A.ncols() == 6
    test = nmod_mat(A.tolist()[:6], P)
    assert test.det()
    assert nmod_mat(profiles, P) * (pol.inv() * test) == A
    for row in test.tolist():
        print(*row)
    print("boundary determinant modulo", P, int(test.det()))
    print("additional profiles checked", len(HIGH) - 6)
    print("augmented rank with reversed relative sign", bad.rank())


if __name__ == "__main__":
    main()
