"""Fixed discriminant shape after the two crossed tree eliminations."""

import json
from itertools import combinations
from pathlib import Path
import sympy as sp
import adjacent7
from flint import fmpq as Q, fmpq_mat
from math import prod


class D:
    """A rational value and ten exact first partial derivatives."""

    def __init__(self, v, grad=()):
        if isinstance(v, D):
            self.v, self.g = v.v, v.g
        else:
            self.v, self.g = Q(v), tuple(grad) or (Q(0),) * 10

    def __add__(self, o):
        o = D(o)
        return D(self.v + o.v, [i + j for i, j in zip(self.g, o.g)])

    __radd__ = __add__

    def __neg__(self):
        return D(-self.v, [-i for i in self.g])

    def __sub__(self, o):
        return self + -D(o)

    def __rsub__(self, o):
        return o + -self

    def __mul__(self, o):
        o = D(o)
        return D(self.v * o.v, [i * o.v + self.v * j for i, j in zip(self.g, o.g)])

    __rmul__ = __mul__

    def __truediv__(self, o):
        o = D(o)
        a = self.v / o.v
        return D(a, [(i - a * j) / o.v for i, j in zip(self.g, o.g)])

    def __rtruediv__(self, o):
        return D(o) / self

    def __pow__(self, n):
        if n < 0:
            return D(1) / self ** (-n)
        return prod([self] * n)

    def __repr__(self):
        return str(self.v)


def field(a):
    return [D(x, [int(i == j) for j in range(10)]) for i, x in enumerate(a)]


def T(M):
    return list(zip(*M))


def dot(x, y):
    return sum(a * b for a, b in zip(x, y))


def apply(A, x):
    return [dot(row, x) for row in A]


def mul(A, B):
    return [apply(T(B), row) for row in A]


def cong(H, Z):
    return mul(T(Z), mul(H, Z))


def swap(A, B, s=1):
    return [[a + s * b for a, b in zip(m, n)] for m, n in zip(A, B)]


def det(A):
    if not A:
        return 1
    return sum(
        (-1) ** j * x * det([row[:j] + row[j + 1 :] for row in A[1:]])
        for j, x in enumerate(A[0])
    )


def inv(M):
    n = len(M)
    return [
        [
            (-1) ** (i + j)
            * det([row[:i] + row[i + 1 :] for k, row in enumerate(M) if k != j])
            / det(M)
            for j in range(n)
        ]
        for i in range(n)
    ]


def sym(h):
    a, b, c, d, e, f = h
    return [[a, b, c], [b, d, e], [c, e, f]]


def entries(H):
    return [H[i][j] for i in range(3) for j in range(i, 3)]


X = [1, -1, 0]
Y = [0, 0, 1]
U = [1, 0, -1]
V = [0, 1, 0]
m = [1, 0, 1]


def matrix(a, t):
    return [
        [a[3] + int(i == j) * a[i] + a[4] * t[i] * t[j] for j in range(3)]
        for i in range(3)
    ]


def constants(H):
    Z = T([X, Y, apply(inv(H), m)])
    F = T(Z)
    R = apply(F, apply(H, U))[:2]
    W = apply(F, apply(H, V))[:2]
    alpha = R[0] * W[1] + R[1] * W[0]
    return Z, R, W, alpha


def direct(y):
    A = matrix(y[:5], [1, 1, 0])
    B = matrix(y[5:], m)
    H = inv(swap(inv(A), inv(B)))
    Z, R, W, alpha = constants(H)
    M = swap(A, H, -1)
    N = cong(M, Z)
    b = N[1][2]
    q = b / N[0][2]
    K = [[N[i][j] - N[i][2] * N[j][2] / N[2][2] for j in range(2)] for i in range(2)]
    S = inv(K)
    c = N[0][1] - K[0][1]
    jac = (
        (det(A) / det(M)) ** 4
        * (det(Z)) ** (-4)
        * b**3
        * det(K) ** 3
        / (c * c * q**3 * alpha)
    )
    data = entries(H) + [S[0][0], S[1][1], b, q]
    test = fmpq_mat([z.g for z in data]).det()
    assert abs(test * jac.v) == 1
    return [x.v for x in data], abs(jac.v)


def reconstruct(w):
    H = sym(w[:6])
    Z, R, W, alpha = constants(H)
    a, d = w[6:]
    g = (-dot(U, apply(H, V)) - R[0] * W[0] * a - R[1] * W[1] * d) / alpha
    S = [[a, g], [g, d]]
    K = inv(S)
    c = -dot(X, apply(H, Y)) - K[0][1]
    J = inv(Z)

    def build(b, q):
        t = [1, q, b / c]
        B0 = [[K[i][j] if i < 2 and j < 2 else 0 for j in range(3)] for i in range(3)]
        N = swap(B0, [[c * i * j / q for j in t] for i in t])
        M = cong(N, J)
        A = swap(H, M)
        B = swap(H, cong(inv(M), H))
        T1 = [
            A[0][0] - A[0][1],
            A[1][1] - A[0][1],
            A[2][2] - A[0][2],
            A[0][2],
            A[0][1] - A[0][2],
        ]
        T2 = [
            B[0][0] - B[0][2],
            B[1][1] - B[0][1],
            B[2][2] - B[0][2],
            B[0][1],
            B[0][2] - B[0][1],
        ]
        return [q * det(A)] + [q * x for x in T1] + [b * b * x for x in T2]

    return build


def coeff(a, b, c):
    d = (a + c - 2 * b) / 2
    return [a - (b - a - 3 * d) - d, b - a - 3 * d, d]


def shape(data):
    w = field(data[:8])
    H = sym(w[:6])
    lam = (H[0][2] - H[1][2]) / (H[0][1] - H[1][2])
    f = reconstruct(w)

    rows = []
    for q in (1, 2, 3, 4):
        cols = []
        for j, r in enumerate(zip(*(f(x, q) for x in (1, 2, 3, 4)))):
            a, b, c = coeff(*r[:3])
            assert (a + 4 * b + 16 * c - r[3]).v == 0
            if j in (0, 5, 10):
                cols.append(b * b - 4 * a * c)
            else:
                assert c.v == 0 if j <= 5 else a.v == 0
        rows.append(cols)
    roots = []
    for vals in zip(*rows):
        a, b, c = coeff(*vals[:3])
        assert (a + 4 * b + 16 * c - vals[3]).v == 0
        roots.append((a, b, c))
    rho = roots[0][0] / roots[0][1]
    assert all(a.v and b.v and c.v and b.v * b.v != 4 * a.v * c.v for a, b, c in roots)
    values = [lam, roots[0][2] * rho * rho / roots[0][0]]
    for a, b, c in roots[1:]:
        values.extend([b * rho / a, c * rho * rho / a])
    J = fmpq_mat([v.g[1:8] for v in values])
    jac = fmpq_mat([v.g[1:7] for v in values]).det()
    assert jac and J.rank() == 6
    return dict(
        rank=6, minor=str(jac), normalized=list(map(str, values)), scale=str(rho)
    )


def verify_graphs(lengths, data):
    census = json.loads(
        (Path(__file__).resolve().parent.parent / "census/receipt_10.json").read_bytes()
    )["census"]["core_rows"]
    charts = json.loads(Path(__file__).with_name("adjacent7.json").read_bytes())[
        "cores"
    ]
    records = {}
    for k, terminals in ((57, [2, 3, 8, 9]), (65, [5, 8, 9, 6])):
        order = charts[str(k)]["order"]
        labels = order[:5] + [order[i] for i in (5, 7, 6, 8, 9)]
        T = {j: sp.Rational(t) for j, t in zip(labels, lengths)}
        W, V0 = adjacent7.response(census[k]["edges"], T, terminals)
        invH = W[:3, :3].inv()
        assert entries(invH.tolist()) == [sp.Rational(str(x)) for x in data[:6]]
        assert V0 == det(matrix(lengths[:5], [1, 1, 0])) * det(matrix(lengths[5:], m))
        physical = adjacent7.shape(W)
        if k == 65:
            assert (
                adjacent7.shape(W.extract([0, 3, 1, 2], [0, 3, 1, 2]))
                == 1 - 1 / physical
            )
        records[k] = dict(order=labels, V=str(V0), terminals=terminals)
    return records


def poles():
    z, p = sp.symbols("z p")
    for n in range(1, 8):
        f = z**n
        h = f.subs(z, p)
        num = sp.expand(h - f + (h.diff(p) + f.diff(z)) * (z - p) / 2)
        out = sp.cancel(num / (z - p) ** 2)
        assert out == 0 or sp.degree(out, z) <= n - 2
        assert (
            sp.cancel(
                (h.diff(p) + f.diff(z)) / (2 * (z - p)) + (h - f) / (z - p) ** 2 - out
            )
            == 0
        )
    return 7


def main():
    lengths = [3, 5, 8, 12, 7, 4, 9, 6, 2, 11]
    data, jac = direct(field(lengths))
    f = reconstruct(field(data[:8]))
    b, q = map(D, data[8:])
    rows = f(b, q)
    den = [q] * 5 + [b * b] * 5
    assert [(a / c).v for a, c in zip(rows[1:], den)] == lengths
    assert (rows[0] / q).v == det(matrix(lengths[:5], [1, 1, 0]))
    result = dict(
        lengths=lengths,
        graphs=verify_graphs(lengths, data),
        data=list(map(str, data)),
        jacobian=str(jac),
        shapes=shape(data),
        pole_tests=poles(),
    )
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
