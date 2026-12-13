"""Two cubic vertices with one further exchange, all eighteen chambers."""

from collections import Counter
from itertools import combinations, permutations, product
from math import factorial
from functools import cache
import json
import sympy as s

a, b, c, d, k, h = s.symbols("a b c d k h")
edges = (a, b, c, d, k, h)
M = s.Matrix([[a + c + k, -k], [-k, b + d + k]])
J = M.adjugate()
D = s.expand(M.det())
P = s.Matrix([[a, 0, 0], [0, b, 0]])
Q = s.Matrix([[c, 0, 0], [0, d, 0]])
w = J * s.Matrix([c, d])
v = J * s.Matrix([a, b])
G = s.expand(a * w[0] + b * w[1])
Z = s.expand(G + h * D)
m = P.T * w + s.Matrix([0, 0, h * D])
n = Q.T * v + s.Matrix([0, 0, h * D])
A = ((Z * (D * s.diag(a, b, h) - P.T * J * P) - m * m.T) / D).applyfunc(s.cancel)
B = ((Z * (D * s.diag(c, d, h) - Q.T * J * Q) - n * n.T) / D).applyfunc(s.cancel)
F = ((-Z * (P.T * J * Q + s.diag(0, 0, h * D)) + m * n.T) / D).applyfunc(s.cancel)
tree = [(0, 2), (1, 2), (0, 3), (1, 3), (0, 1), (2, 3)]


def check_numerator():
    x, y, z, u, t, r, C = s.symbols("x y z u t r C")

    def L(x, y, z):
        return s.Matrix([2 * z, 0, -x]).cross(s.Matrix([0, 2 * (z - C), -y]))

    disp = s.Matrix([x - u, y - t, 2 * (z - r)])
    assert (
        s.expand(
            disp.dot(L(x, y, z).cross(L(u, t, r)))
            - 8 * C * (x * r - u * z) * (y * (r - C) - t * (z - C))
        )
        == 0
    )
    h1 = s.Matrix([w[1], -w[0]])
    h2 = s.Matrix([-v[1], v[0]])
    zero = s.zeros(1, 3)
    assert (h1.T * J * Q - c * d * D * s.Matrix([[1, -1, 0]])).applyfunc(s.expand) == zero
    assert (h2.T * J * P - a * b * D * s.Matrix([[-1, 1, 0]])).applyfunc(s.expand) == zero
    assert s.expand(h1.dot(J * h2) + D * G) == 0
    ones = s.ones(3, 1)
    assert A * ones == B * ones == F * ones == F.T * ones == s.zeros(3, 1)
    return True


def trees(E):
    n = max(max(t) for t in E) + 1
    out = set()
    for W in combinations(range(len(E)), n - 1):
        cc = list(range(n))
        for edge in W:
            u, v = E[edge]
            i, j = cc[u], cc[v]
            cc = [i if x == j else x for x in cc]
        if len(set(cc)) == 1:
            out.add(frozenset(W))
    return out


def support(p, positive=True):
    out = set()
    for m, t in s.Poly(p, *edges).terms():
        if not t:
            continue
        assert (t == 1 or (not positive and t == -1)) and max(m) == 1
        out.add(frozenset(j for j, x in enumerate(m) if x))
    return out


def check_faces():
    E = tree
    dt = trees([(i, 2 if j == 3 else j) for i, j in E[:5]])
    gt = trees(E[:5])
    zt = trees(E)
    aa = [trees(E[:i] + [(i, 4)] + E[i + 1 :]) for i in (0, 1)] + [trees(E[:5] + [(4, 3)])]
    bb = [trees(E[: i + 2] + [(i, 4)] + E[i + 3 :]) for i in (0, 1)] + [trees(E[:5] + [(2, 4)])]
    assert dt == support(D) and gt == support(G) and zt == support(Z)
    for i in range(3):
        assert aa[i] == support(A[i, i]) and bb[i] == support(B[i, i])
        for j in range(3):
            if i != j:
                assert support(-A[i, j]) <= aa[i] & aa[j]
                assert support(-B[i, j]) <= bb[i] & bb[j]
            assert support(F[i, j], False) <= aa[i] & bb[j]
    rows = []

    def val(P, S):
        return min(len(t & S) for t in P)

    for U, V in product(combinations(range(3), 2), repeat=2):
        counts = Counter()
        for size in range(1, 6):
            for S in map(set, combinations(range(6), size)):
                m = (
                    4 * size
                    + 2 * val(dt, S)
                    - 4 * val(zt, S)
                    - sum(val(aa[i], S) for i in U)
                    - sum(val(bb[j], S) for j in V)
                )
                counts[m + 2 * val(gt, S) - 2 * val(zt, S)] += 1
                for i, j in product(set(U) - {2}, set(V) - {2}):
                    counts[m + 2 * len(S & set(range(4))) - val(aa[i], S) - val(bb[j], S)] += 1
        assert min(counts) > 0
        rows.append(dict(first=U, second=V, slacks=sorted(counts.items())))
    return dict(
        trees=[len(F) for F in (dt, gt, zt, *aa, *bb)],
        tests=sum(v for r in rows for k, v in r["slacks"]),
        faces=rows,
    )


def gaps(i, j):
    v = [0, 0, 0]
    v[i] = -1
    w = [0, 0, 0]
    w[j] = 1
    return s.Matrix([v, w]).T


@cache
def moment(i, j):
    """x^i y^j in a positive quadrant with exponential exp(-(x+y)^2)."""
    return s.Rational(factorial(i) * factorial(j), 2 * factorial(i + j + 1)) * s.gamma(
        s.Rational(i + j + 2, 2)
    )


def term(indices, p, q, f, X, Y, eta, costheta):
    """Three Taylor indices. X,Y linear coefficient pairs, f cross matrix."""
    l, m, n = indices
    x, y, z, u = s.symbols("x y z u")
    left = x * X[0] + y * X[1]
    right = z * Y[0] + u * Y[1]
    mixed = (s.Matrix([[x, y]]) * f * s.Matrix([z, u]))[0]
    poly = (
        (x * y) ** l
        * (z * u) ** m
        * mixed**n
        * (costheta / 2 - (1 - costheta**2) * eta * left * right)
    )
    value = sum(
        c * moment(i, j) * moment(k, r) for (i, j, k, r), c in s.Poly(poly, x, y, z, u).terms()
    )
    return (
        (2 * (1 - p)) ** l
        * (2 * (1 - q)) ** m
        * (-2 * costheta) ** n
        * value
        / (factorial(l) * factorial(m) * factorial(n))
    )


def samples():
    out = []
    subs = {a: 2, b: 3, c: 5, d: 7, k: 11, h: 13}
    aval, bval, fval = [m.subs(subs) for m in (A, B, F)]
    eta = (a * b * c * d * Z / G).subs(subs)
    delta = s.Matrix([[-1, 1, 0]])
    for i, j in permutations(range(3), 2):
        if (i, j) in ((1, 0), (1, 2), (2, 0)):
            continue
        for r, t in permutations(range(3), 2):
            U = gaps(i, j)
            V = gaps(r, t)
            L = U * s.diag(*[1 / s.sqrt(aval[v, v]) for v in (i, j)])
            H = V * s.diag(*[1 / s.sqrt(bval[v, v]) for v in (r, t)])
            p = (L.T * aval * L)[0, 1]
            q = (H.T * bval * H)[0, 1]
            f = L.T * fval * H
            X, Y = delta * L, delta * H
            assert 0 < p < 1 and 0 < q < 1
            gram = (L.T * aval * L).row_join(f).col_join(f.T.row_join(H.T * bval * H))
            assert gram.det() == 0 and (gram + s.eye(4)).det() > 0
            assert sum(X) > 0
            sign = 1 if sum(Y) > 0 else -1
            assert sign * sum(Y) > 0
            for n, m in product(range(3), repeat=2):
                e = term((n, m, 0), p, q, f, X, Y, eta, s.S.Zero)
                expected = (
                    -s.pi * eta * sum(X) * sum(Y) * (1 - p) ** n * (1 - q) ** m / 2 ** (n + m + 6)
                )
                assert s.expand(e - expected) == 0
            out.append(dict(first=(i, j), second=(r, t), sign=-sign))
    assert len(out) == 18 and sum(o["sign"] for o in out) == 0
    return out


if __name__ == "__main__":
    print(
        json.dumps(
            dict(numerator=check_numerator(), convergence=check_faces(), perpendicular=samples()),
            indent=2,
        )
    )
