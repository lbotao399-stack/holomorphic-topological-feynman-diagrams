"""The three-vertex path. Exact Gaussian, moment and Schwinger convergence tests."""

from collections import Counter
from functools import cache
from itertools import combinations, permutations
import json
from math import comb, factorial
import sympy as s

a0, a1, a2, b1, b2, k, l = s.symbols("a0 a1 a2 b1 b2 k l")
conductances = (a0, a1, a2, b1, b2, k, l)
a = s.Matrix([a0, a1, a2])
b = s.Matrix([0, b1, b2])
A = s.diag(*a)
B = s.diag(*b)
M = A + B + s.Matrix([[k + l, -k, -l], [-k, k, 0], [-l, 0, l]])
D = s.expand(M.det())
Delta = s.expand((M - B).det())
J = M.adjugate()
w = J * b
v = J * a
G = s.expand(a.dot(w))
nu = b1 * b2 * k * l
# Slots 0,1,2 in the Gaussian proof place the center first.
Tree = [(0, 3), (1, 3), (2, 3), (1, 4), (2, 4), (0, 1), (0, 2)]
R = []
Rpair = {}
F = []


def check_exterior():
    p, q, u, r, t, z, m, n, h, C = s.symbols("p q u r t z m n h C")

    def lineA(p, u):
        return s.Matrix([2 * u, 0, -p])

    def leaf(r, t, z):
        vec = s.Matrix([r - p, t - q, 2 * (z - u)])
        return vec.cross(lineA(r, z).cross(s.Matrix([0, 2 * (z - C), -t])))

    det = lineA(p, u).dot(leaf(r, t, z).cross(leaf(m, n, h)))
    assert (
        s.expand(det - 16 * C * (p * z - r * u) * (p * h - m * u) * (t * (h - C) - n * (z - C)))
        == 0
    )
    return True


def check_algebra():
    def iszero(p):
        assert s.expand(p) == 0

    assert (J * M - D * s.eye(3)).applyfunc(s.expand) == s.zeros(3)
    r1 = s.Matrix([w[1], -w[0], 0])
    r2 = s.Matrix([w[2], 0, -w[0]])
    r3 = s.Matrix([0, -v[2], v[1]])
    T = s.Matrix([0, 0, 1])
    iszero(r1.dot(J * B * T) - D * b1 * b2 * l)
    iszero(r2.dot(J * B * T) + D * b1 * b2 * k)
    iszero(r1.dot(J * r2) - D**2 * b1 * b2)
    iszero(l * r2.dot(J * r3) - k * r1.dot(J * r3) + 2 * k * l * G * D)
    iszero((G * (D * B - B * J * B) - B * v * v.T * B)[2, 2] - D * b1 * b2 * Delta)
    iszero(D * Delta - k * l * G - (D.subs(b1, 0) - b2 * k * l) * (D.subs(b2, 0) - b1 * k * l))
    coupling = A * w * v.T * B - G * A * J * B
    normal = G * (D * A - A * J * A) - A * w * w.T * A
    for i in range(3):
        f = s.cancel(coupling[i, 2] / D)
        iszero(-b1 * b2 * (r3.T * J * A)[i] - D * f)
        F.append(f)
        R.append(s.cancel(normal[i, i] / D))
        for j in range(3):
            if j != i:
                Rpair[i, j] = s.cancel(-normal[i, j] / D)
    assert s.expand(sum(F)) == 0
    assert all(s.expand(R[i] - sum(Rpair[i, j] for j in range(3) if j != i)) == 0 for i in range(3))
    return True


def trees(edges):
    n = max(max(e) for e in edges) + 1
    out = []
    for chosen in combinations(range(7), n - 1):
        cc = list(range(n))
        for j in chosen:
            u, v = edges[j]
            one, two = cc[u], cc[v]
            cc = [one if c == two else c for c in cc]
        if len(set(cc)) == 1:
            out.append(set(chosen))
    return out


def support(p, positive=True):
    out = []
    for m, c in s.Poly(p, *conductances).terms():
        assert (c == 1 or (not positive and c == -1)) and max(m) == 1
        out.append({i for i, e in enumerate(m) if e})
    return out


def check_faces():
    dt = trees([(u, 3 if v == 4 else v) for u, v in Tree])
    gt = trees(Tree)
    bt = trees(Tree[:4] + [(2, 5)] + Tree[5:])
    rt = [trees(Tree[:i] + [(i, 5)] + Tree[i + 1 :]) for i in range(3)]
    ft = [support(p, False) for p in F]
    equal = lambda x, y: set(map(frozenset, x)) == set(map(frozenset, y))
    assert equal(dt, support(D)) and equal(gt, support(G))
    assert equal(bt, support(b1 * b2 * Delta))
    for i in range(3):
        assert equal(rt[i], support(R[i]))
        assert all(m in rt[i] and m in bt for m in ft[i])

    def val(f, S):
        return min(len(S & m) for m in f)

    rec = []
    for i, j in permutations(range(3), 2):
        assert all(m in rt[i] and m in rt[j] for m in support(Rpair[i, j]))
        first = Counter()
        second = Counter()
        for size in range(1, 7):
            for S in map(set, combinations(range(7), size)):
                a, b, c, d, e, h = map(lambda x: val(x, S), (rt[i], rt[j], bt, dt, gt, ft[i]))
                first[4 * size - 2 * a - b - c - 6 * e + 2 * d + 2 * h] += 1
                second[4 * size - a - b - 2 * c - 4 * e + 2 * len(S & {3, 4, 5, 6})] += 1
        assert min(first) > 0 and min(second) > 0
        rec.append(
            dict(extremes=[i, j], linear=sorted(first.items()), cubic=sorted(second.items()))
        )
    return dict(tree_terms=[len(t) for t in [dt, gt, bt, *rt]], faces=rec)


@cache
def moment(i, j, k):
    """x^i y^j z^k against exp(-(x+y)^2-z^2) in the positive octant."""
    return (
        s.Rational(factorial(i) * factorial(j), 4 * factorial(i + j + 1))
        * s.gamma(s.Rational(i + j + 2, 2))
        * s.gamma(s.Rational(k + 1, 2))
    )


def term(m, n, u, v, p, omega):
    """Coefficient of (-2 tau cos theta)^m/m! in the orthant times the nth gap term.
    D/2 and the projective prefactor are external.
    """

    def integral(d):
        if d < 0:
            return 0
        return sum(
            comb(d, j) * u**j * v ** (d - j) * moment(n + j, n + d - j, m) for j in range(d + 1)
        )

    return (
        (2 * (1 - p)) ** n
        / factorial(n)
        * (
            (1 - (m + 1) * omega) * integral(m + 1)
            + s.Rational(m * (m + 1), 2) * omega * integral(m - 1)
        )
    )


def check_moments():
    u, v, p, omega = s.symbols("u v p omega")
    for n in range(10):
        # The m=0 sum is pi (1-omega)(u+v)/(8(1+p)).
        expected = s.pi * (1 - omega) * (u + v) * (1 - p) ** n / 2 ** (n + 4)
        assert s.expand(term(0, n, u, v, p, omega) - expected) == 0
    angles = []
    for j in range(1, 25):
        t = [s.Rational(1 + (3 * j + 2 * i) ** 3 % 83, 1 + (7 * j + 5 * i) % 13) for i in range(7)]
        subs = dict(zip(conductances, t))
        val = lambda x: s.cancel(x.subs(subs))
        for i, h in permutations(range(3), 2):
            B0 = val(b1 * b2 * Delta)
            X, Y = val(R[i]), val(R[h])
            Z = val(Rpair[i, h])
            C, E = -val(F[i]), val(F[h])
            assert X * Y > Z**2 and Z > 0
            assert s.Matrix([[X, Z, C], [Z, Y, E], [C, E, B0]]).det() > 0
            assert 0 < val(k * l * G / (D * Delta)) < 1
            if j == 1 and i == 1 and h == 2:
                args = (
                    C / s.sqrt(X * B0),
                    E / s.sqrt(Y * B0),
                    Z / s.sqrt(X * Y),
                    val(k * l * G / (D * Delta)),
                )
                angles = [str(s.simplify(term(m, n, *args))) for m in range(3) for n in range(2)]
    return dict(leading_gap_terms=10, gram_samples=144, example_moments=angles)


if __name__ == "__main__":
    out = dict(
        exterior=check_exterior(),
        gaussian=check_algebra(),
        convergence=check_faces(),
        moments=check_moments(),
    )
    print(json.dumps(out, indent=2))
