"""Exact spoke cuts, convergence tests, sharpness witnesses and a physical wheel."""
from collections import Counter
from fractions import Fraction as F
from math import comb
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
sys.path[:0] = [str(ROOT / "code"), str(HERE.parent / "cores"),
                str(HERE.parent / "topological-completion")]
from cached_half_tables import parameter_caches
import gutil
import half_wheel
import halfq


def edges(n):
    return tuple([(0, i+1) for i in range(n)] + [(i+1, (i+1) % n+1) for i in range(n)])


def cut(powers, q):
    n = len(powers)//2
    value = halfq.wheel_value(powers[:n], powers[n:], q)
    # An unexpected pole, logarithm or odd zeta channel fails the comparison.
    assert all(len(key) == 1 and key[0][0] == "sqrtpi" and key[0][1] % 2 == 0 for key in value)
    return {key[0][1]//2: v for key, v in value.items()}


def exact_controls():
    for n, q, expected_orbits in [(4, F(5, 2), 4), (4, F(7, 2), 57), (6, F(5, 2), 7)]:
        graph = edges(n)
        autos = gutil.edge_automorphisms(graph)
        orbits = set()
        accepted = total = 0
        for a in gutil.compositions(int(n*q), 2*n, 1, int(q)):
            total += 1
            allowed = gutil.convergent(graph, a, q)
            try:
                actual = half_wheel.integrate(a[:n], a[n:], q)
            except ValueError:
                assert not allowed, a
                continue
            assert allowed, a
            accepted += 1
            rep = gutil.orbit_rep(a, autos)
            if rep not in orbits:
                assert actual == cut(rep, q), (n, q, a)
                orbits.add(rep)
        assert len(orbits) == expected_orbits
        print(n, q, "convergent/labelled", accepted, total, "independent cut orbits", len(orbits), flush=True)
    assert half_wheel.integrate((1,)*4, (1, 2)*2, F(5, 2)) == {2: F(56, 3), 4: F(-16, 9)}
    assert half_wheel.integrate((1, 2)*3, (1,)*6, F(5, 2)) == {3: 64, 5: F(-64, 3), 7: F(68, 45)}


def ibp():
    graph = edges(4)
    cotrees = gutil.cotrees(graph)
    lower = F(5, 2)
    checked = dimensions = 0
    for base in ((1,1,1,1,1,2,1,2), (2,1,1,1,1,1,2,1), (1,2,1,1,2,1,1,1),
                 (1,1,1,2,2,1,1,1)):
        if not gutil.convergent(graph, base, lower):
            continue
        raised = []
        for tree in cotrees:
            a = tuple(b + (i in tree) for i, b in enumerate(base))
            raised.append(half_wheel.integrate(a[:4], a[4:], lower+1))
        bare = half_wheel.integrate(base[:4], base[4:], lower)
        for k in (2, 4):
            assert sum(v.get(k, 0) for v in raised) == bare.get(k, 0)
            for i in range(8):
                marked = sum(v.get(k, 0) for tree, v in zip(cotrees, raised) if i in tree)
                assert lower * marked == base[i] * bare.get(k, 0)
        checked += 8
        dimensions += 1
    assert (checked, dimensions) == (24, 3)
    print("parametric IBP rows", checked, "dimension shifts", dimensions, flush=True)


def sharpness():
    # Recombine successive spherical multiplicities to insert all missing
    # integer roots. In x=s^2 their unnormalized quotients form a Newton basis.
    from math import factorial, prod
    for n in range(4, 17, 2):
        m = n//2
        rational_spoke = (n-1,)*(n-1) + (n-1-m,)
        rational = half_wheel.integrate(rational_spoke, (1,)*n, F(2*n-1, 2))
        assert set(rational) == {m} and rational[m] > 0
        for u in range(2, m+1):
            length = m-u+1
            roots = [F(2*j+1, 2)**2 for j in range(length, 2*length)]
            differences = [prod(x-j*j for j in range(1, length)) for x in roots]
            combination = Counter()
            for offset in range(length):
                k = length + 1 + offset
                q = k + F(1, 2)
                spoke = (k, k-1)*(u-1) + (k,)*(2*length-1) + (k-length,)
                actual = half_wheel.integrate(spoke, (1,)*n, q)
                _, gamma = half_wheel.indices(spoke, (1,)*n, q)
                scale = differences[0] * factorial(2*k-1) / gamma
                for w, value in actual.items():
                    combination[w] += scale * value
                differences = [(right-left)/(roots[i+offset+1]-roots[i])
                               for i, (left, right) in enumerate(zip(differences, differences[1:]))]
            assert combination[m+2*u-2] and all(not c or w <= m+2*u-2 for w, c in combination.items())
        print(n, "spokes, triangular rank", m, flush=True)


def physical():
    from htk.bulk_kernels import evaluate_bulk
    from htk.graph import Graph
    from htk.topological_polynomial import BulkPolynomial, rational
    original = ((0,5), (5,1), *edges(4)[1:])
    graph = Graph(6, original)
    sources = [[0], [0], [0], [0], [1], [-1]]
    word = ((1,0), (5,0))
    actual = evaluate_bulk(graph, sources, H=1, T=1, word=word)
    expected = {2: F(-463, 166320), 4: F(11, 53760)}
    assert dict(actual.coefficients) == {"sqrtpi^%d" % (2*k): v for k, v in expected.items()}
    assert actual.evidence["radial_histograms"] == 1572
    other = evaluate_bulk(graph, sources, H=1, T=1, word=((0,0), (5,0)))
    first = evaluate_bulk(graph, sources, H=1, T=1, word=((5,0),))
    for label in actual.coefficients.keys() | other.coefficients.keys() | first.coefficients.keys():
        assert other.coefficients.get(label, 0) - actual.coefficients.get(label, 0) == first.coefficients.get(label, 0)

    # Independent Gaussian polarization, explicit integral over the split
    # spoke, and momentum-space cuts of the ungrouped radial integrands.
    density = BulkPolynomial(graph, sources, H=1, T=1, method="gaussian_minor")
    density.check_at((2,5,3,7,11,13,17,19,23))
    numerator, q = density.inserted(word)
    autos = gutil.edge_automorphisms(edges(4))
    coefficients = Counter()
    for exponent, coefficient in numerator.to_dict().items():
        i, j, *rest = map(int, exponent)
        a = (i+j+2, *(k+1 for k in rest))
        beta = F(1, (i+j+1)*comb(i+j, i))
        coefficients[gutil.orbit_rep(a, autos)] += rational(coefficient)*beta
    coefficients = {a: c for a, c in coefficients.items() if c}
    assert len(coefficients) == actual.evidence["weighted_scalar_orbits"] == 3473
    result = Counter()
    with parameter_caches(maxsize=4500):
        for a, coefficient in sorted(coefficients.items()):
            val = cut(a, q)
            assert val == half_wheel.integrate(a[:4], a[4:], q), a
            for k, v in val.items():
                result[k] += coefficient*v
    assert dict(result) == expected
    print("second current", q, "numerator terms", len(numerator), "spoke cuts",
          len(coefficients), "result", dict(result), flush=True)


if __name__ == "__main__":
    exact_controls()
    ibp()
    sharpness()
    physical()
