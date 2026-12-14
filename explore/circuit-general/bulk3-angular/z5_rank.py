"""Exact support classification in every balanced direction at 129 and 150."""

from fractions import Fraction as Q
from itertools import combinations, product
from math import gcd, lcm, isqrt
from flint import fmpq_mat as M, fmpz_mat as Z, fmpz_poly as P
from pathlib import Path
import json
from collections import Counter


def prim(v):
    den = lcm(*(int(x.q) for x in v))
    u = [int(x * den) for x in v]
    g = gcd(*u)
    return [x // g for x in u] if g else u


HERE = Path(__file__).resolve().parent


def conversion(file):
    obj = json.loads(Path(file).read_text())

    def conv(z):
        assert set(z) <= set(["1", "z3", "z5", "z7"])
        return [Q(z.get(k, 0)) for k in ("1", "z3", "z5", "z7")]

    from flint import fmpq

    K = conv(obj["bare"])

    def J(v):
        w = conv(v)
        return [fmpq(str(w[j] * K[0] - w[0] * K[j])) for j in range(1, 4)]

    assert K[0]
    E = []
    for raw in obj["currents"]:
        a, b, c = map(J, raw)
        A = [x - y - z for x, y, z in zip(a, b, c)]
        C = [y - z for y, z in zip(b, c)]
        E.append(prim(A + a + C))
    ar = []
    bc = []
    for i, row in enumerate(E):
        if Z([E[j][:3] for j in ar + [i]]).rank() > len(ar):
            ar.append(i)
        if Z([E[j][3:] for j in bc + [i]]).rank() > len(bc):
            bc.append(i)
    assert ar == [0, 1] and bc == [0, 1, 3]
    T = M([E[i][:3] + [0] * 6 for i in ar] + [[0] * 3 + E[i][3:] for i in bc])
    W = M(E) * T.transpose() * (T * T.transpose()).inv()
    assert W * T == M(E) and W.rank() == 5
    A = M([E[i][:3] for i in ar])
    B = M([E[i][3:6] for i in bc])
    C = M([E[i][6:] for i in bc])
    return A, B, C, [prim(r) for r in W.tolist()]


def cross(x, y):
    return [x[i - 2] * y[i - 1] - x[i - 1] * y[i - 2] for i in range(3)]


def dot(x, y):
    return sum(a * b for a, b in zip(x, y))


def null(D):
    return [int((-1) ** i * Z([c[:i] + c[i + 1 :] for c in D]).det()) for i in range(5)]


def cubic(B, C):
    coeff = [0] * 4
    for t in product((0, 1), repeat=3):
        coeff[sum(t)] += int(M([(B, C)[j].tolist()[i] for i, j in enumerate(t)]).det())
    d = gcd(*coeff) * (-1 if coeff[0] < 0 else 1)
    a, b, c, d = [v // d for v in coeff]
    if not d:
        assert b * b < 4 * a * c
        return dict(cubic=[a, b, c, d], quadratic_discriminant=b * b - 4 * a * c)
    delta = (
        b * b * c * c
        - 4 * a * c**3
        - 4 * b**3 * d
        - 27 * a * a * d * d
        + 18 * a * b * c * d
    )
    assert delta < 0
    p = next(
        p
        for p in range(2, 200)
        if all(p % r for r in range(2, isqrt(p) + 1))
        and d % p
        and all((a + b * i + c * i * i + d * i**3) % p for i in range(p))
    )
    return dict(cubic=[a, b, c, d], discriminant=delta, no_root_prime=p)


def tangent(S, U, A, B, C):
    # Test a rational point on the tangent at (s,x,y)=(1,0,0).
    H = M([U[i][:2] for i in S]) * A
    T = M([U[i][2:] for i in S])
    V, L = T * B, T * C

    def poly(J):
        p = [0] * 4
        for t in product((0, 1), repeat=3):
            p[sum(t)] += M([(H, J)[j].tolist()[i] for i, j in enumerate(t)]).det()
        return p

    x, y = poly(L)[1], -poly(V)[1]
    p = poly(x * V + y * L)
    assert p[0] == p[1] == 0 and p[2] and p[3]
    assert (-p[3] / p[2] * H + x * V + y * L).det() == 0


def padded(U, good, index):
    edges = json.loads((HERE.parent / "fiveloop/enum_d3.json").read_text())["bulk3"][
        index
    ]["edges"]
    output = []
    for size in (7, 8):
        total = 0
        success = []
        for Y in combinations(range(16), size):
            z = list(range(12))
            for j, (a, b) in enumerate(edges):
                if j in Y:
                    continue
                z = [z[b] if t == z[a] else t for t in z]
            if len(set(z[-4:])) != 4:
                continue
            total += 1
            if Z([U[i] for i in Y]).rank() == 5:
                success.append(Y)
            else:
                assert not any(S in good for S in combinations(Y, 4))
        output.append(
            dict(
                size=size,
                separated=total,
                rank_preserving=len(success),
                first=success[:1],
            )
        )
    return output


def classify(index):
    A, B, C, U = conversion(HERE / f"current_{index}.json")
    N = A.transpose() * (A * A.transpose()).inv()
    ell = M([[v] for v in cross(*A.tolist())])

    def image(v):
        r = prim([x[0] for x in (B * v).tolist()] + [x[0] for x in (C * v).tolist()])
        return r[:3], r[3:]

    X, Y = image(ell)
    assert any(cross(X, Y))

    def terms(a, b):
        V, W = image(N * M([[a], [b]]))
        const = cross(V, W)
        linear = [u + v for u, v in zip(cross(X, W), cross(V, Y))]
        return V, W, [const, linear, cross(X, Y)]

    # A rational kernel eliminating both positive powers in the test.
    _, _, (a, b, c) = terms(1, 0)
    v = cross(b, c)
    assert dot(a, v) != 0
    scalar = gcd(*v)
    linear_kernel = [1, 0] + [i // scalar for i in v]
    hist = Counter()
    good = set()
    real = set()
    bad = set()

    def test(S):
        D = [U[i] for i in S]
        if Z([r[:2] for r in D]).rank() < 2:
            return "symmetric_failure"
        if Z([r[2:] for r in D]).rank() < 3:
            return "antisymmetric_failure"
        if Z(D).rank() < 4:
            return "dependent"
        w = null(D)
        assert any(w) and all(dot(row, w) == 0 for row in D)
        V, W, triple = terms(*w[:2])
        r = [dot(w[2:], t) for t in triple]
        d = r[1] ** 2 - 4 * r[2] * r[0]
        assert d and r[2]
        # Coprimality for each of the two roots, even over the algebraic closure.
        R = P(r)
        a, b = ([P([v, x]) for v, x in zip(F, G)] for F, G in [(V, X), (W, Y)])
        g = R
        for f in cross(a, b):
            g = g.gcd(f)
        assert g.degree() == 0
        if d < 0:
            return "nonreal_pair"
        return "rational_pair" if isqrt(d) ** 2 == d else "real_quadratic_pair"

    for S in combinations(range(16), 4):
        category = test(S)
        hist[category] += 1
        if category in ("real_quadratic_pair", "nonreal_pair"):
            good.add(S)
            if category == "nonreal_pair":
                real.add(S)
        elif category != "dependent":
            bad.update(combinations(S, 3))
    extra = [S for S in combinations(range(16), 3) if S not in bad]
    for S in extra:
        tangent(S, U, A, B, C)
    bases = [S for S in combinations(range(16), 5) if Z([U[i] for i in S]).rank() == 5]
    return dict(
        index=index,
        anti=cubic(B, C),
        A=A.tolist(),
        B=B.tolist(),
        C=C.tolist(),
        mixed_test=[X, Y],
        linear_kernel=linear_kernel,
        four_counts=dict(hist),
        tangent_tests=extra,
        rational=[len(good), min(good)],
        real=[len(real), min(real)],
        algebraic=[len(bases), min(bases)],
        padded=padded(U, good, index),
    )


if __name__ == "__main__":
    print(json.dumps([classify(i) for i in (129, 150)], default=int, indent=1))
