"""Direct 11-dimensional theta heat determinants, all 13 marked faces.

No cycle matrices or named graph generators enter the calculation.
We suppress common nonzero constants, including a per-column t_e factor.
"""

from collections import Counter
from itertools import pairwise
from math import isqrt
from random import Random

from flint import fmpz_mat


def graph():
    # source is vertex 0, sink is vertex 11. Ground the source.
    paths = [(0, 1, 2, 3, 11), (0, 4, 5, 6, 11), (0, 7, 8, 9, 10, 11)]
    edges = [(u, v) for path in paths for u, v in pairwise(path)]
    assert Counter(i for uv in edges for i in uv) == Counter(
        {0: 3, 11: 3, **{i: 2 for i in range(1, 11)}}
    )
    return fmpz_mat(
        [[int(i == u) - int(i == v) for i in range(1, 12)] for u, v in edges]
    )


B = graph()
rng = Random(761)
times = [1, 4, 1, 9, 4, 1, 1, 4, 9, 1, 4, 4, 1]
scaled_B = fmpz_mat(
    [[int(B[e, i]) * (6 // isqrt(times[e])) for i in range(11)] for e in range(13)]
)
L = scaled_B.transpose() * scaled_B
D = L.det()
invD = L.inv() * D
adjL = fmpz_mat([[int(invD[i, j]) for j in range(11)] for i in range(11)])
assert adjL * L == fmpz_mat([[D * int(i == j) for j in range(11)] for i in range(11)])
rays = adjL * scaled_B.transpose()
assert rays * rays.transpose() == adjL * D
real = B * rays
source = [[rng.randrange(-6, 7) for _ in range(5)] for _ in range(11)]


def faces(silent=0):
    # One zero-source bivalent vertex at a time, or none for the control.
    src = fmpz_mat([[0] * 5 if i == silent else row for i, row in enumerate(source, 1)])
    hol = B * adjL * src
    values = []
    for j in range(13):
        M = fmpz_mat(78, 78)
        for e in range(13):
            for k in range(6):
                for i in range(11):
                    M[6 * e + k, 12 + 6 * i + k] = B[e, i]
                if e != j and k:
                    M[6 * e + k, e - int(e > j)] = hol[e, k - 1]
        value = 0
        for w in range(13):
            for e in range(13):
                if e != j:
                    M[6 * e, e - int(e > j)] = real[e, w]
            value += M.det()
        values.append(int(value) * (-1) ** j)
    # Nonvanishing scalar supplied by 4 prescribed holomorphic derivatives.
    word = int(hol[0, 1] * hol[3, 3] * hol[7, 0] * hol[7, 0])
    assert word
    return values, word


values, word = faces()
assert len(set(values)) == 1 and values[0] != 0
print("control signed face after uniform rescaling", values[0])
print("control holomorphic scalar after uniform rescaling", word)
print("control nonzero faces", sum(bool(v) for v in values))
for i in range(1, 11):
    values, word = faces(i)
    assert not any(values)
    print(
        "silent vertex",
        i,
        "zero faces",
        len(values),
        "holomorphic scalar nonzero",
        bool(word),
    )
print("direct determinants", 11 * 13 * 13, "of order", 78)
