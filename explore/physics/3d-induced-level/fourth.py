"""Symbolic fourth differential at spin six, abelian theory with two charges.

All matrices have cochains as columns. The charge ratio z is indeterminate.
Only powers of z occur in denominators of the resulting certificates.
"""
from fractions import Fraction
from itertools import permutations
import json
from pathlib import Path
import sys

import sympy as sp
from sympy.polys.matrices import DomainMatrix

import ilevel
from fanengine import fan_graph

sys.path.insert(0, str(Path(__file__).resolve().parents[3] / 'code'))
from htk import graph, sp_reduce

z = sp.Symbol('z')
zero = sp.zeros
column = sp.Matrix


def moments():
    """Compute the signed Taylor series, then restore root derivatives."""
    a, b = sp.symbols('a b')
    fan = graph.fan(4)
    assert list(fan.edges) == fan_graph(4)[0]
    edges = [i for i, (_, j) in enumerate(fan.edges) if j == 5]
    shifts = {e: [sp.Symbol('s%d' % e)] for e in edges}
    f, g = sp_reduce(fan, prefer="large").taylor(
        [[a], [0], [0], [0], [b]], shifts, 1, T=1, check=2)
    assert sp.expand(f / sp.pi**2) == a**2*b**2/180
    k = sp.expand(-g / sp.pi**2)
    weights = []
    for e in edges:
        part = k.coeff(shifts[e][0])
        u, v = [int(6300 * part.coeff(a, i).coeff(b, 5-i)) for i in (3, 2)]
        assert part.expand() == ((u*a + v*b)*a**2*b**2/6300).expand()
        weights.append([u, v])
    return weights


def fourth(m, alg, ops, weights):
    """All nonzero candidate contractions on relative (2,4) at J=6."""
    root = [alg.letters[i] for i in m]
    if sum(n == 'B' for n, _, _ in root) != 3:
        return 0
    assert [r[0] for r in root[:4]] == ['B', 'B', 'B', 'c']
    flavour = root[4][0][1:]
    vertex, coupling = alg.th.I_list[int(flavour)]
    edges, _ = fan_graph(4)
    value = Fraction(0)
    for perm in permutations(range(3)):
        for j in (1, 2):
            # Slot j propagates along the path. The remaining endpoint
            # matter slots face the dual root slots.
            turns = [3+j, *perm, 6-j]
            pairs = []
            for i in range(5):
                if i < 4:
                    pairs.append(((i, j), (i+1, 3-j)))
                k = 3-j if i == 0 else j if i == 4 else 0
                pairs.append(((i, k), (5, turns[i])))
            if root[3][2] == 2:
                moment = {(2, 0, 0, 0, 2): Fraction(1, 180)}
            else:
                t, = [k for k, s in enumerate(turns) if root[s][2]]
                u, v = weights[t]
                moment = {(3, 0, 0, 0, 2): Fraction(u, 6300),
                          (2, 0, 0, 0, 3): Fraction(v, 6300)}
            piece = ops.eng._term([vertex]*5 + [root], [coupling]*5,
                                  edges, pairs, None, moment)
            for word, coeff in piece.items():
                assert word == tuple(('c', 0, k) for k in (1, 2, 3))
                value += coeff
    return value / 2


def panels(ratio, kernels, weights):
    th, gw = ilevel.make('U1_1,%d' % ratio)
    alg = ilevel.Alg(th, 24, gw)
    ops = ilevel.Ops(alg, kernels)
    letters = [x for x in alg.letters if x != ('c', 0, 0)]
    sectors = {(r//4, a): v for (f, r, a), v in
               ilevel.enumerate_sectors(alg, letters).items() if f == (0, 0)}

    def matrix(r, a, k):
        source = sectors.get((r, a), [])
        target = sectors.get((r+1, a-k), [])
        block = zero(len(target), len(source))
        for j, m in enumerate(source):
            image = ops.q2(m) if k else ops.q0(m)
            for word, coeff in image.items():
                if coeff:
                    block[target.index(word), j] = coeff
        return block

    def label(m):
        return ' '.join('%s.%d' % (alg.letters[i][0], alg.letters[i][2]) for i in m)

    blocks = {'p': (2, 4, 0), 'q': (2, 4, 2), 'g': (2, 2, 0), 'h': (2, 2, 2),
              'b': (1, 4, 0), 'd': (1, 4, 2), 't': (1, 6, 2), 'l': (1, 6, 0),
              'low': (0, 4, 0), 'high': (3, 4, 0)}
    full = {name: matrix(*triple) for name, triple in blocks.items()}
    labels = {k: [label(m) for m in value] for k, value in sectors.items()}
    values = [fourth(m, alg, ops, weights) for m in sectors[2, 4]]
    assert values == [Fraction(u, 75) for u in
                      [1, -1, ratio**5, -ratio**5] + [0]*26]
    return full, labels


def interpolate():
    weights = moments()
    kernels = ilevel.load_K(4)
    table = {}
    for node in range(1, 5):
        table[node], labels = panels(node, kernels, weights)
        if node == 1:
            order = labels
        else:
            assert order == labels
    matrices = {}
    for k, a in table[1].items():
        polys = (sp.prod((z-j)/(i-j) for j in table if i != j) * row[k]
                 for i, row in table.items())
        matrices[k] = sum(polys, zero(*a.shape)).applyfunc(sp.expand)
    return matrices, order, weights


def assert_zero(a):
    assert all(sp.cancel(e) == 0 for e in a)


def pivots(a):
    return list(DomainMatrix.from_Matrix(a).to_field().rref()[1])


def square(a, at=2):
    test = a.subs(z, at)
    cols = pivots(test)
    rows = pivots(test[:, cols].T)
    return rows, cols


def inverse(a):
    return DomainMatrix.from_Matrix(a).to_field().inv().to_Matrix()


def witness(a, labels, denominator):
    from math import lcm
    denominator *= lcm(*(int(w.q) for v in a for w in
                         sp.Poly(sp.cancel(v*denominator), z).all_coeffs()))
    result = []
    for v, label in zip(a, labels):
        v = sp.cancel(v*denominator)
        assert v.is_polynomial(z) and all(w.is_Integer for w in sp.Poly(v, z).all_coeffs())
        if v:
            result.append([label, str(v)])
    return dict(denominator=str(denominator), numerators=result)

def main():
    m, order, weights = interpolate()
    low, b, p, high = (m[k] for k in ('low', 'b', 'p', 'high'))
    g, q, h, d, l, t = (m[k] for k in ('g', 'q', 'h', 'd', 'l', 't'))
    x = zero(30, 1)
    for term, value in [('B.0 B.0 p0.1 p1.1 s0.0 s1.0', 1),
                        ('B.0 B.0 B.0 c.1 p0.1 s0.0', sp.Rational(1, 3)),
                        ('B.0 B.0 B.0 c.1 p1.1 s1.0', -sp.Rational(1, 3))]:
        x[order[2, 4].index(term)] = value
    f = sp.Matrix([[1, -1, z**5, -z**5] + [0]*26])/75
    for relation in [b*low, p*b, high*p, p*x, g*d+q*b, h*d+f*b]:
        assert_zero(relation)

    # Rank lower bounds here have no exceptional nonzero ratios.
    ranks = []
    for a, at, expected in [(low, 2, 2), (b, 2, -1728*z**5),
                            (p, 2, 15552*z**10), (high, 2, 4*z**3),
                            (b.row_join(x), -1, 864*z**4)]:
        i, j = square(a, at)
        det = a[i, j].det(method='domain-ge')
        assert sp.expand(det) == expected
        ranks.append(dict(shape=a.shape, rows=i, columns=j, determinant=str(expected)))

    # Eliminate the sole possible incoming d2.
    assert l == column([[5*z, -5]])
    i, j = square(b)
    delta = t*column([1, z])
    preimage = inverse(b[i, j])*delta[i, :]
    assert_zero(b[:, j]*preimage - delta)

    # The chosen 52 by 52 block may degenerate when z is 1 or -1.
    # Verify the resulting polynomial identities without that restriction.
    i, j = square(g)
    assert len(i) == 52
    w = inverse(g[i, j])
    y = (-w*(q*x)[i, :]).applyfunc(sp.cancel)
    c = (h[:, j]*w).applyfunc(sp.cancel)
    assert_zero(g[:, j]*y + q*x)
    assert_zero(c*g[i, :] - h)
    direct = sp.factor((f*x)[0])
    lift = sp.factor((h[:, j]*y)[0])
    total = sp.factor(direct+lift)
    assert sp.cancel(direct-(z**5-1)/225) == 0
    assert sp.cancel(total+(z**4-1)*(z**3+1)/(6*z)) == 0
    return dict(spokes=weights, dimensions={k: a.shape for k, a in m.items()},
                minors=ranks, input=order[2, 4], direct=str(direct),
                correction=str(lift), total=str(total),
                specializations={str(r): str(total.subs(z, r)) for r in (2, -2, 3, 1, -1)},
                incoming=witness(preimage, [order[1, 4][k] for k in ranks[1]["columns"]], 3),
                primitive=witness(y, [order[2, 2][k] for k in j], 180*z**2),
                descent=witness(c, [order[3, 2][k] for k in i], 30*z))


if __name__ == '__main__':
    print(json.dumps(main(), indent=2))
