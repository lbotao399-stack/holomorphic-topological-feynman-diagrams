"""Three exterior integrations at fixed response on marked triangular cores 0 and 3."""

from collections import Counter
from itertools import product, combinations
import json
from math import prod
from pathlib import Path
import networkx as nx
import sympy as s

from seven5 import laplacian

here = Path(__file__).resolve().parent
H, G, K, z, v, w, r, u, C, D = s.symbols("H G K z v w r u C D", positive=True)
half = s.Rational(1, 2)


def first():
    d = (v + w) * z + v * w
    f = (G - v + K - w) * (H - z) + (G - v) * (K - w)
    T = {0: z / d, 1: v / d, 2: w / d, 3: (H - z) / f, 4: (G - v) / f, 5: (K - w) / f}
    return (
        T,
        1 / (d * f),
        1 / (d * f) ** 3,
        [5, 6, 7],
        [H, G, K, z, v, w],
        [13, 11, 17, 3, 4, 5],
        [K, G, H],
    )


def second():
    R = u * (v + w) + v * w
    A = R / u
    B = D - w
    E = R / v
    d = A * B + (A + B) * z
    T = {0: z / d, 7: B / d, 10: A / d, 2: 1 / (C - v), 6: 1 / (E - z), 8: w / R}
    V = R / (u * v * (C - v) * (E - z) * d)
    J = R / (u**2 * v**2 * d**3 * (C - v) ** 2 * (E - z) ** 2)
    assert (
        s.factor(s.Matrix([A, E, w / R]).jacobian([u, v, w]).det() + R / (u**2 * v**2))
        == 0
    )
    return T, V, J, [0, 3, 7], [u, C, D, z, v, w], [2, 10, 19, 2, 3, 5], [D, C, u]


def verify(k, data):
    T, V, J, terminals, variables, point, conductances = data
    E = json.loads((here / "fractions5.json").read_text())["cores"][k]["edges"]
    cases = json.loads((here / "triangle5.json").read_text())["cores"][str(k)]
    arms = cases["lengths"]
    marks = json.loads((here / "fold.json").read_text())["five"][str(k)]["marked"]
    counts = {int(j): n for j, n in marks.items() if int(j) in T}
    assert sum(counts.values()) == cases["counts"]["exterior"]
    assert sorted(set(T) | set(arms)) == list(range(12))
    iv = sorted(set(sum((E[j] for j in T), [])) - set(terminals))
    sub = dict(zip(variables, point))
    t = {j: e.subs(sub) for j, e in T.items()}
    assert min(t.values()) > 0
    jac = s.Matrix(list(T.values())).jacobian(variables).subs(sub).det()
    assert abs(jac) == J.subs(sub)
    L = laplacian(E, t)
    H0 = L.extract(iv, iv)
    X = L.extract(terminals, iv)
    assert prod(t.values()) * H0.det() == V.subs(sub)
    W = L.extract(terminals, terminals) - X * H0.inv() * X.T
    assert [-W[i, j] for i, j in combinations(range(3), 2)] == [
        h.subs(sub) for h in conductances
    ]
    tau = W[:2, :2].det()
    cots = []
    for cut in combinations(range(12), 5):
        g = nx.Graph(e for j, e in enumerate(E) if j not in cut)
        if len(g) == 8 and nx.is_tree(g):
            cots.append(cut)
    ix = sorted(set(range(8)) - set(iv) - {terminals[-1]})
    for p in product([1, 2], repeat=6):
        extra = dict(zip(arms, p))
        dims = t | extra
        U = sum(prod(dims[j] for j in c) for c in cots)
        M = laplacian(E, extra)
        for i, j in product(range(3), repeat=2):
            M[terminals[i], terminals[j]] += W[i, j]
        assert U == V.subs(sub) * prod(p) * M.extract(ix, ix).det()
    return dict(
        terminals=terminals,
        conductances=list(map(str, conductances)),
        exterior_marks=counts,
        interior_marks=sum(marks.values()) - sum(counts.values()),
        V=str(V.subs(sub)),
        jacobian=str(abs(jac)),
        terminal_tree=int(tau),
        cotrees=len(cots),
        checks=64,
    )


def identities():
    tests = Counter()

    def check(k, expr):
        assert s.cancel(expr) == 0, expr
        tests[k] += 1

    A = v + w
    vp, wp = G - v, K - w
    B = vp + wp
    a = v * w / A
    L = H + vp * wp / B
    Q = s.cancel(A * B * (L + a))
    check("pole", B * (L + a) - Q / A)
    check("pole", H * (L + a) / (a * (L - H)) - H * Q / (v * w * vp * wp))
    check("pole", a.subs(v, r * w) / A.subs(v, r * w) - r / (1 + r) ** 2)
    phi = (1 + r) * (H * (G + K) + G * K)
    psi = H * (1 + r) ** 2 + r**2 * K + G
    X = Q.subs(v, r * w)
    check("ray", X - w * (phi - psi * w))
    U = (H * A + v * w) * vp * wp
    T = (H * B + vp * wp) * v * w
    for j, Y in [(H, U), (s.S.Zero, T)]:
        ratio = (j + a) / (L - j)
        check("unmarked", ratio * A * B * Y - (A * B * (j + a)) ** 2)
        assert s.degree(Y, w) == 2
    # Transport of the three basic measures. Test d_s h+d_w(Fh) after division by h.
    for coord, h2, F in (
        (v, 1 / (A * B), -s.S.One),
        (r, psi / X, s.diff(phi / psi, r) * w * psi / phi),
        (r, 1 / (w * w * B.subs(v, r * w)), -w / (1 + r)),
    ):
        check("transport", (h2.diff(coord) + F * h2.diff(w)) / h2 + 2 * F.diff(w))
    R = u * (v + w) + v * w
    A = R / u
    B = D - w
    E = R / v
    J = A + B
    N = u * D + v * D + u * v
    a = A * B / J
    check("third", u * J + v * B - N)
    check("third", E + a - E * N / (u * J))
    check("third", E / a - u * J / (v * B))
    check("third", E / (E + a) - u * J / N)
    check("third", R / (E + a) - u * v * J / N)
    return dict(tests)


def control():
    # The first two integrals in the cube test.
    a, x, y, t = s.symbols("a x y t", positive=True)
    V = a * (x + y) + x * y
    prim = -2 / ((a + y) * s.sqrt(V))
    assert s.simplify(prim.diff(x) - V ** (-3 * half)) == 0
    F = 4 / a * (s.atan(s.sqrt(y / a)) - s.atan(s.sqrt(a + (1 + a) * y) / a))
    assert s.simplify(s.expand(F.diff(y) - prim.subs(x, 1) + prim.subs(x, 0))) == 0
    theta = 2 * s.atan(1 / s.sqrt(a)) - s.atan(s.sqrt(1 + 2 * a) / a)
    assert s.simplify(F.subs(y, 1) - F.subs(y, 0) - 4 * theta / a) == 0
    assert (
        s.simplify(theta.diff(a) + (1 / s.sqrt(a) - 1 / s.sqrt(1 + 2 * a)) / (1 + a))
        == 0
    )
    results = []
    for i, j, bound in [(1, 1, s.oo), (3, 2, 1)]:
        X = i * t**2 / (1 + j * t**2)
        g = s.simplify(X.diff(t) * X ** (3 * half) / ((2 - X) * s.sqrt(i - j * X)))
        assert s.cancel(g - 2 * i**2 * t**4 / ((2 + t * t) * (1 + j * t * t) ** 2)) == 0
        results.append(s.integrate(g, (t, 0, bound)))
    val = 4 * s.pi / 3 - 8 * (results[0] - results[1]) / 3
    val = s.simplify(val.subs(s.atan(s.sqrt(2) / 2), s.pi / 2 - s.atan(s.sqrt(2))))
    assert (
        s.simplify(
            val - (8 * s.pi + s.Rational(4, 3) - 18 * s.sqrt(2) * s.atan(s.sqrt(2)))
        )
        == 0
    )

    def beta(a, b):
        return s.gamma(a) * s.gamma(b) / s.gamma(a + b)

    bare = beta(2, 3 * half) * beta(half, 3 * half) * 3 * beta(2, 2)
    inner = s.simplify(bare / (s.Rational(2, 3) ** (3 * half) * s.Rational(1, 3) ** 2))
    assert s.simplify(inner / 3 ** (15 * half) - s.pi * s.sqrt(2) / 4860) == 0
    return dict(
        cube=str(val),
        six=str(inner),
        nine=str(s.factor(val * inner / 3 ** (15 * half))),
    )


if __name__ == "__main__":
    print(
        json.dumps(
            dict(
                cores={0: verify(0, first()), 3: verify(3, second())},
                identities=identities(),
                control=control(),
            ),
            indent=2,
        )
    )
