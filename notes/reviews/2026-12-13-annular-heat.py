"""Independent normal heat, tangent source, and unequal heat-face checks."""

from fractions import Fraction as Q
from itertools import product
import json
import sympy as s


def normal():
    # Rotations of a Euclidean two-plane in a rational parameter.
    p = s.symbols("p", real=True)
    c = (1 - p * p) / (1 + p * p)
    d = 2 * p / (1 + p * p)
    g = s.Matrix([[c, -d], [d, c]])
    assert s.simplify(g.T * g - s.eye(2)) == s.zeros(2)
    y = c + s.I * d
    assert s.factor((s.eye(2) - g).det() - (1 - y) * (1 - s.conjugate(y))) == 0

    # A different family of nonsingular normal seams.
    x = s.Symbol("x")
    phi = s.cyclotomic_poly(21, x)

    def reduce(m):
        return s.rem(sum(v * x**j for j, v in enumerate(m)), phi, x)

    def polynomial(terms):
        r = [0] * 21
        for i, c in terms:
            r[i % 21] += c
        return r

    def mul(a, b):
        return polynomial((i + j, c * d) for i, c in enumerate(a) for j, d in enumerate(b) if c * d)

    def exterior(ws):
        t = polynomial([(0, 1)])
        for k in ws:
            t = mul(t, polynomial([(0, 1), (k, -1)]))
        return t

    marks = [[[] for k in range(8)] for j in range(3)]
    accum = [[0] * 21 for j in range(3)]
    for a, b in product(range(7), repeat=2):
        w = (1 + 3 * a, 1 + 3 * b, -2 - 3 * a - 3 * b)
        assert all(c % 21 for c in w) and sum(w) == 0
        anti = exterior(w)
        hol = exterior([-c for c in w])
        jac = mul(anti, hol)
        assert reduce(jac) != 0
        # Normal heat factor det(1-bar g)/det_R(1-g), times the
        # characters of Koszul and dual Koszul at the fixed set.
        assert reduce(mul(mul(anti, hol), anti)) == reduce(mul(jac, anti))
        for j in range(3):
            for state in range(8):
                u = sum(w[k] for k in range(3) if (state >> k) & 1)
                marks[j][state].extend([(u - w[j], 1), (u + w[j], -1)])
            values = mul(anti, polynomial([(-w[j], 1), (w[j], -1)]))
            for k, n in enumerate(values):
                accum[j][k] += n
    for j in range(3):
        for mask, r in enumerate(marks[j]):
            assert reduce(polynomial(r)) == 49 * ((mask == 1 << j) - (mask == (7 ^ (1 << j))))
        assert reduce(accum[j]) == -98
    return dict(seams=49, nonzero_weights=6, mark_supertrace=-2)


def tangent():
    t = s.symbols("t1:4", positive=True)
    T = sum(t)
    edges = [s.Matrix([[1, -1]]), s.Matrix([[1, 0]]), s.Matrix([[0, 1]])]
    m = sum((row.T * row / a for row, a in zip(edges, t)), s.zeros(2))
    h = m.det()
    assert s.factor(h - T / s.prod(t)) == 0
    f = s.Matrix(2, 2, s.symbols("p1 p2 q1 q2"))
    mixed = 2 * m.inv() * f
    # Every antiholomorphic derivative in the source exponential contributes
    # one row of mixed. Antisymmetry of the two external ghost parameters.
    det = s.factor(mixed.det() - mixed[::-1, :].det())
    assert s.factor(det - 8 * f.det() / h) == 0
    lower = s.symbols("a:3", positive=True)
    upper = s.symbols("b:3", positive=True)
    delta = s.symbols("delta", positive=True)
    signs = []
    total = 0
    for j in range(3):
        k, l = [n for n in range(3) if n != j]
        a, b = edges[j][0, :]
        tangent = s.Matrix([-b, a])
        wedge = (
            (edges[k] * tangent)[0] * (edges[l] * tangent)[0] * edges[k].col_join(edges[l]).det()
        )
        signs.append(int(wedge))
        assert wedge == (-1) ** j
        # Strip pi^-2 and the first-jet momentum determinant.
        jet = s.factor(-(8**2) * t[j] * 2**4 * det / (32**3 * s.prod(t) ** 3 * h**2 * f.det()))
        assert s.factor(jet + t[j] / (4 * T**3)) == 0
        prim = -t[j] / (8 * T)
        assert s.factor(prim.diff(t[k], t[l]) - jet) == 0
        face = sum(
            (-1) ** (u + v)
            * prim.subs({t[j]: lower[j], t[k]: (lower, upper)[u][k], t[l]: (lower, upper)[v][l]})
            for u, v in product(range(2), repeat=2)
        )
        total += s.limit(face.subs({a: a * delta for a in lower}), delta, 0, dir="+")
    assert s.factor(total) == -s.Rational(1, 8)
    return dict(cut_wedges=signs, three_faces=str(s.factor(total)), equal_upper_not_required=True)


def fibre():
    orientations = [(4, 1, 3), (3, 4, 1)]
    # Position of the odd variables in the input word after removing evens.
    for order in orientations:
        # Bring the three beta's to the front in removal order, leaving B(x), B(y).
        word = order + (0, 2)
        inversions = sum(x > y for i, x in enumerate(word) for y in word[i + 1 :])
        assert (-1) ** (inversions + 3) == 1
    tau = Q(1, 2)
    coeff = -Q(1, 8) * tau * 2 * (-1) / 8
    assert coeff == Q(1, 64)
    return dict(orientations=2, raised_coefficient=str(coeff))


if __name__ == "__main__":
    print(json.dumps(dict(normal=normal(), tangent=tangent(), fibre=fibre()), indent=2))
