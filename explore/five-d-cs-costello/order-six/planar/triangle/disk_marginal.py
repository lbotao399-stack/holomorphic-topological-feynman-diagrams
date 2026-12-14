"""Exact four-vertex controls for all chord moments up to degree two."""

from functools import cache
from fractions import Fraction as Q
from hashlib import sha256
from itertools import combinations, permutations
from math import comb
from flint import fmpz_mat as Z, fmpq_mat as M
import json
from rooted_support import separators
import tri

motions = list(permutations(range(3), 2))


@cache
def frame(T):
    E = tri.diags(T)
    sign = tri.orientation(T)
    C = Z([[int(a == k) - int(b == k) for a, b in E] for k in range(7)])
    bases = []
    for I in combinations(range(11), 4):
        J = tuple(j for j in range(11) if j not in I)
        d = int(Z([[int(C[r, j]) for j in I] for r in range(3, 7)]).det())
        if d:
            bases.append((I, J, -d * tri.sign(I + J) * sign))
    return E, C, bases


def diagonal(t):
    return Z([[x * int(i == j) for j in range(len(t))] for i, x in enumerate(t)])


def sample(T, t):
    E, C, bases = frame(T)
    D = Z(C.tolist()[3:])
    L = C * diagonal(t) * C.transpose()
    N = Z([r[3:] for r in L.tolist()[3:]])
    U = int(N.det())
    A = Z([[int(x * U) for x in r] for r in N.inv().tolist()])
    Y = A * Z([[-L[r, 1], -L[r, 2]] for r in range(3, 7)])
    R = D.transpose() * A * D
    V = [
        [
            -int(L[r, a]) * (int(a == k) - int(b == k))
            for k in [1, 2]
            for r in range(3, 7)
        ]
        for a, b in motions
    ]
    flow = C.transpose() * Z([[0, 0], [U, 0], [0, U]] + Y.tolist())
    F = [
        [-int(D[r, j] * flow[j, k]) for j in range(11)]
        for k in range(2)
        for r in range(4)
    ]
    out = [0] * 6
    for (a, b, c, d), J, sg in bases:
        z = sg * int(R[a, b] * R[c, d] + R[a, c] * R[b, d] + R[a, d] * R[b, c])
        if not z:
            continue
        H = [[row[j] for j in J] for row in F]
        for k, v in enumerate(V):
            out[k] += z * int(Z([[s] + r for s, r in zip(v, H)]).det())
    q = t[-1] * U**6
    assert all(x % q == 0 for x in out)
    return U, [x // q for x in out]


def Schur(T, t, e):
    E, C, _ = frame(T)
    t = t.copy()
    t[e] = 0
    L = C * diagonal(t) * C.transpose()
    a, b = E[e]
    interior = [k for k in range(3, 7) if k not in E[e]]
    D = M([[L[i, j] for j in interior] for i in interior])
    W = M([[L[a, j] for j in interior]]) * D.inv() * M([[L[i, b]] for i in interior])
    x = W[0, 0]
    return Q(int(x.p), int(x.q))


def polynomial(values):
    y = values.copy()
    out = [Q(0)] * 4
    p = [Q(1)]
    for i in range(4):
        for k, z in enumerate(p):
            out[k] += z * y[0]
        y = [Q(b - a, i + 1) for a, b in zip(y, y[1:])]
        p = [a - (i + 1) * b for a, b in zip([0] + p, p + [0])]
    assert all(v.denominator == 1 for v in out) and not any(y)
    return list(map(int, out))


@cache
def primitive(r, n):
    if n >= 0:
        return sum(comb(n, i) * (-r) ** i / (2 * i + 1) for i in range(n + 1)), Q(0)
    if n == -1:
        return Q(0), Q(1)
    a, b = primitive(r, n + 1)
    return ((1 - r) ** (n + 1) - (2 * n + 3) * a) / (-2 * n - 2), -(2 * n + 3) * b / (
        -2 * n - 2
    )


@cache
def factor(A, B, r, j, k):
    # y^(8-2j)(1-y²)^(j+k), with y²=(1-w)/r
    scale = 2 * Q(A, B) ** j / (A**4 * B * r ** (4 + k))
    s = [Q(0), Q(0)]
    for a in range(5 - j):
        for b in range(j + k + 1):
            v = (
                scale
                * (-1) ** a
                * comb(4 - j, a)
                * comb(j + k, b)
                * (r - 1) ** (j + k - b)
            )
            z = primitive(r, a + b - k)
            for i in [0, 1]:
                s[i] += v * z[i]
    if k == 0:
        assert s[0] == 2 * Q(A, B) ** j / (A**4 * B) * sum(
            Q((-1) ** i * comb(j, i), 9 - 2 * j + 2 * i) for i in range(j + 1)
        )
        assert not s[1]
    return s


def chord(T, t, e):
    values = []
    for i in range(1, 6):
        x = t.copy()
        x[e] = i
        values.append(sample(T, x))
    B = values[1][0] - values[0][0]
    A = values[0][0] - B
    assert all(a == A + (i + 1) * B for i, (a, _) in enumerate(values))
    c = Schur(T, t, e)
    r = 1 - c * B / A
    assert 0 < r < 1
    out = []
    for row in zip(*(v for _, v in values)):
        p = polynomial(list(row))
        out.append(
            [
                [
                    str(sum(v * factor(A, B, r, j, k)[i] for j, v in enumerate(p)))
                    for i in range(2)
                ]
                for k in range(3)
            ]
        )
    return [e, A, B, str(c), str(r), out]


def main():
    levels = []
    t = [i * i + i + 1 for i in range(12)]
    for r, T in enumerate(tri.tri(4)):
        if separators(T):
            continue
        rows = [chord(T, t, e) for e in range(12)]
        first = next(q for q in rows if min(tri.diags(T)[q[0]]) >= 3)
        data = [rows[0], first]
        digest = sha256(json.dumps(rows, separators=(",", ":")).encode()).hexdigest()
        levels.append([r, digest, data])
    assert len(levels) == 3
    print(json.dumps(dict(t=t, motions=motions, tests=levels), indent=2))


if __name__ == "__main__":
    main()
