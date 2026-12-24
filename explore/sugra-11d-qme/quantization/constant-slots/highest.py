"""A relative seventh-order boundary with eleven constant slots at Y_11."""

from functools import cache
from itertools import permutations
from math import prod

p = [[int(i == j) for j in range(5)] for i in range(5)] + [[-1] * 5]
X = [
    [0, 1, -1, 0, -1],
    [1, 0, 1, -1, 0],
    [2, -1, 0, 1, 0],
    [-1, 1, 0, 0, 2],
    [0, -1, 1, -1, 0],
    [0, -1, 0, 2, -1],
]
f = [
    [0, 1, 0, 0, 0],
    [-1, 0, 0, 0, 0],
    [0, 0, 0, 1, 0],
    [0, 0, -1, 0, 0],
    [0, 0, 0, 0, 0],
]
eta = [1, 0, -2, 0, 0]


def sign(c):
    return (-1) ** sum(i > j for h, i in enumerate(c) for j in c[h + 1 :])


def ev(i, j):
    return sum(a * b for a, b in zip(p[i], X[j]))


assert not any(ev(i, i) for i in range(6))
assert not any(map(sum, zip(*p)))
assert all(f[i][j] == -f[j][i] for i in range(5) for j in range(5))


def shift(r):
    # -p_r wedge (i_Xr f), with i_Xr f evaluated in its second slot.
    a = [sum(z * v for z, v in zip(row, X[r])) for row in f]
    return [[p[r][i] * a[j] - p[r][j] * a[i] for j in range(5)] for i in range(5)]


def vector(i):
    # f wedge p_6 wedge eta = i_X6 volume.
    return sum(
        sign(t) * f[t[1]][t[2]] * p[5][t[3]] * eta[t[4]]
        for t in permutations(range(5))
        if t[1] < t[2] and t[0] == i
    )


assert X[5] == [vector(i) for i in range(5)]


@cache
def B(i, j, k, r):
    w = f if r < 0 else shift(r)
    return sum(
        sign(t) * p[i][t[0]] * p[j][t[1]] * p[k][t[2]] * w[t[3]][t[4]]
        for t in permutations(range(5))
        if t[3] < t[4]
    )


def determinant(c):
    return sum(
        sign(t) * prod(p[c[i]][t[i]] for i in range(5))
        for t in permutations(range(5))
    )


S = [0] * 6
for c in permutations(range(6)):
    r = c[5]
    slots = prod(ev(c[h], c[(h + 1) % 5]) for h in range(5))
    if not slots:
        continue
    assert determinant(c) * sign(c) == 1
    S[r] -= 11 * slots * B(*c[:3], -1) ** 10 * B(*c[:3], r)
print("d0 insertions", S)
print("I11 d0 Z", sum(S), "I12 d2 d0 Z", -sum(S))
assert S == [-44, 55, 77, 33, -110, 33] and sum(S) == 44
