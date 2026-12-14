"""No cycle basis. Test the full exterior matrix and Wick moments on the two tails."""

from flint import fmpq_mat as Mat, fmpq as Q
from math import prod, factorial, comb
from itertools import product
import json


def fixture(family, p):
    if family == "bipartite":
        E = [
            (1, 4),
            (0, 7),
            (0, 6),
            (2, 8),
            (2, 5),
            (2, 6),
            (3, 4),
            (3, 5),
            (3, 6),
            (7, 5),
            (8, 4),
        ]
        internal = list(range(2, 9))
        tangent, normal = 2, [2, 7, 8]
    else:
        E = [(0, 4), (4, 2), (2, 1), (4, 3), (3, 1)]
        internal = [2, 3, 4]
        tangent, normal = 2, [3]
        if family == "inserted":
            E[3:4] = [(4, 7), (4, 6), (5, 3), (6, 8), (5, 6), (7, 5), (8, 3)]
            internal.extend([5, 6, 7, 8])
            normal.extend([7, 8])
    if not p:
        E.append((1, 9))
        internal.append(1)
        normal.append(1)
    return E, internal, tangent, normal, 1 if p else 9


def gaussian(V, q):
    # Symmetric elimination. Each direction has variance weight from a single
    # positive pivot. For q=4 distribute each two-direction difference.
    n = V.nrows()
    C = V
    parts = []
    for j in range(n):
        v = Mat([[C[i, j]] for i in range(n)])
        d = 1 / C[j, j]
        C = C - d * (v * v.transpose())
        parts.append((v, d))
    assert not C
    for i, (v, d) in enumerate(parts):
        if q == 2:
            yield v, d
        else:
            yield v, 3 * d * d - sum(d * c for j, (_, c) in enumerate(parts) if j != i)
            for w, c in parts[i + 1 :]:
                yield v + w, d * c / 2
                yield v - w, d * c / 2


def measure(E, internal, t, b):
    N = Mat([[int(j == w) - int(j == v) for j in internal] for v, w in E])
    Z = Mat([[int(w == b) - int(v == b)] for v, w in E])
    diag = Mat([[Q(int(i == j), a) for j in range(len(t))] for i, a in enumerate(t)])
    L = N.transpose() * diag * N
    H = L.inv()
    J = diag * N * H
    R = diag * Z - J * N.transpose() * diag * Z
    U = L.det() * prod(t)
    U0 = U * (Z.transpose() * R)[0, 0]
    return N, Z, diag, H, J, R, U, U0


def raw(family, p, t):
    E, I, T, F, b = fixture(family, p)
    N, Z, diag, H, J, R, U, U0 = measure(E, I, t, b)
    m, n = len(E), len(I)
    q = m - n
    # Matrix of the original 3E rows, the E vector columns followed by
    # all 3n+p ordered exterior slots. Signs are exactly determinant signs.
    M = Mat(m * 3, m * 3)
    for e in range(m):
        for j in range(n):
            for a in range(3):
                M[3 * e + a, m + 3 * j + a] = N[e, j]
        if p:
            M[3 * e + 1, m * 3 - 1] = Z[e, 0]
    degree_one = [(1, Q(1, 2)), (-1, Q(-1, 2))]
    if q == 4:
        degree_one = [(1, Q(2, 3)), (-1, Q(-2, 3)), (2, Q(-1, 12)), (-2, Q(1, 12))]
    result = Q(0)
    count = 0
    for v, d in gaussian(H / 2, q):
        r = diag * N * v
        for e in range(m):
            M[3 * e + 2, e] = r[e, 0]
        for signs in product((-1, 1), repeat=len(F) - 1):
            sig = (1,) + signs
            for e in range(m):
                M[3 * e + 1, e] = sum(s * J[e, I.index(a)] for s, a in zip(sig, F))
            for theta, c in degree_one:
                for e in range(m):
                    M[3 * e, e] = R[e, 0] + theta * J[e, I.index(T)]
                result += M.det() * prod(sig) * c * d / (2 ** len(signs))
                count += 1
    if family == "bipartite":
        a, b, c, d, e, f, g, h = (
            t[1] + t[9],
            t[2],
            t[3] + t[10],
            t[4],
            t[5],
            t[6],
            t[7],
            t[8],
        )
        num = (a + b) * d * e + a * e * g + b * d * h + d * e * (g + h)
        predicted = c * num * U0
    elif family == "inserted":
        A, B = measure(E[3:10], [5, 6, 7, 8], t[3:10], 3)[-2:]
        predicted = A * B * (t[1] + t[2]) ** 2
    else:
        predicted = 1
    extracted = result * 2 ** (q // 2) * U ** (q - 1)
    assert extracted == (2 * p - 1) * predicted, (family, p, t, extracted, predicted)
    return [
        family,
        p,
        count,
        list(map(int, t)),
        str(U),
        str(U0),
        str(result),
        str(extracted),
    ]


def masses():
    # The two positive shape identities, with common powers of pi suppressed.
    answer = []
    for k in range(28):
        shape = Q(0)
        for i in range(k + 1):
            j = k - i
            shape += (
                comb(k, i)
                * prod(Q(2 * n + 1, 2) for n in range(i))
                * prod(3 + n for n in range(j))
                * Q(4, (i + 2) * (j + 1) * (j + 2))
            )
        shape /= prod(Q(2 * n + 7, 2) for n in range(k))
        predicted = (
            Q(factorial(k), 1)
            / prod(Q(2 * n + 7, 2) for n in range(k))
            * (
                Q(8, 3)
                - (4 - Q(4, 3 * (k + 2))) * Q(comb(2 * k + 2, k + 1), 4 ** (k + 1))
            )
        )
        assert predicted == shape
        # Integral of r^(k+1/2)(1-r)^(1/2) from trigonometric moments.
        C = Q(comb(2 * k + 2, k + 1), 4 ** (k + 1)) - Q(
            comb(2 * k + 4, k + 2), 4 ** (k + 2)
        )
        answer.append([str(shape), str(C)])
    C2 = Q(answer[2][1])
    assert C2 == Q(5, 128)
    assert 6 * C2 / (4 * 80) == Q(3, 4096)
    assert -2 * C2 / (6 * 80) == Q(-1, 6144)
    return answer


if __name__ == "__main__":
    rows = []
    for family, p in product(["unicycle", "inserted", "bipartite"], [1, 0]):
        m = len(fixture(family, p)[0])
        for t in [
            [1] * m,
            list(range(1, m + 1)),
            [(i * i + 7 * i + 3) % 19 + 1 for i in range(m)],
        ]:
            rows.append(raw(family, p, t))
    print(json.dumps(dict(raw=rows, moments=masses()), indent=2))
