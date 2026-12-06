"""Exact two-loop current moments in the original edge and source variables.

Bitriangle(edges).moment(p) returns the coefficients of the integral of
prod(y_e**p_e) divided by pi. Source coordinates are lambda_0, lambda_1,
lambda_2, with vertex 3 grounded. The check compares whole polynomials
to the series-parallel Taylor integrals for all six labelled graphs.
"""
from fractions import Fraction
from functools import cache
from itertools import combinations_with_replacement
from math import factorial
from pathlib import Path
import sys

from flint import fmpq_mpoly_ctx

ROOT = Path(__file__).resolve().parents[3]
sys.path[:0] = [str(ROOT / "code"), str(ROOT / "explore/circuit-general/cores")]
from htk import Graph, brute
from numer import tree_current_polys


@cache
def half_gamma(k):
    """Gamma(k+1/2)/sqrt(pi), for a nonnegative integer k."""
    if k < 0:
        raise ValueError("divergent scalar term")
    return Fraction(factorial(2*k), 4**k * factorial(k))


@cache
def split(i, j):
    return Fraction(factorial(i) * factorial(j), factorial(i+j+1))


@cache
def projective_scalar(i, j, k, l, degree):
    """The two paths have exponents (i,j) and (k,l); the middle edge is fixed."""
    a, c = i+j, k+l
    return (split(i, j) * split(k, l) * half_gamma(degree-a) *
            half_gamma(degree-c) * half_gamma(a+c-degree+1) /
            half_gamma(degree+2))


class Bitriangle:
    def __init__(self, edges):
        graph = Graph(4, edges)
        ends = tuple(i for i in range(4) if graph.degree(i) == 2)
        if (len(edges) != 5 or len(ends) != 2 or
                len({tuple(sorted(edge)) for edge in edges}) != 5 or
                any(i == j for i, j in edges)):
            raise ValueError("expected five distinct edges of K4 with one edge removed")
        self.paths = tuple(tuple(e for e, edge in enumerate(edges) if v in edge)
                           for v in ends)
        context = fmpq_mpoly_ctx.get(("t0","t1","t2","t3","t4","l0","l1","l2"))
        variables = context.gens()
        self.sources = variables[5:] + (-sum(variables[5:]),)
        unit_sources = [(1,0,0), (0,1,0), (0,0,1), (-1,-1,-1)]
        polynomials = tree_current_polys(graph, unit_sources)
        self.currents = []
        for e in range(5):
            current = context.constant(0)
            for v, time_terms in enumerate(polynomials[e]):
                current += self.sources[v] * context.from_dict(
                    {alpha + (0,0,0): value for alpha, value in time_terms.items()})
            self.currents.append(current)
        # The derivation fixes the two degree-two sources. The native ordered
        # graph at positive equal times fixes its orientation under relabelling.
        sources = (1,2,3,-6)
        times = (1,)*5
        u = brute.symanzik_U(graph, times)
        density = brute.density(graph, times, [(n,) for n in sources], T=1)
        sign = density.coeff * 2 * u**2 / (sources[ends[0]] * sources[ends[1]])
        assert sign in (-1,1) and density.radicand == u
        self.prefactor = int(sign) * self.sources[ends[0]] * self.sources[ends[1]] / 2

    def moment(self, powers):
        if len(powers) != 5 or any(type(n) is not int or n < 0 for n in powers):
            raise ValueError("five nonnegative integer edge exponents are required")
        poly = self.prefactor
        for current, exponent in zip(self.currents, powers):
            poly *= current**exponent
        degree = sum(powers)
        left, right = self.paths
        answer = {}
        for exponent, value in poly.to_dict().items():
            term = tuple(map(int, exponent))
            scalar = projective_scalar(term[left[0]], term[left[1]],
                                       term[right[0]], term[right[1]], degree)
            key = term[5:]
            answer[key] = answer.get(key, 0) + scalar * Fraction(int(value.p), int(value.q))
        return {k: v for k, v in answer.items() if v}


def main():
    sys.path.insert(0, str(ROOT / "explore/physics/3dN2-supercharge"))
    from ht3d import load_kernels
    checked = coefficient_slots = 0
    for edges, (reference, order) in load_kernels(4).items():
        graph = Bitriangle(edges)
        for d in range(order+1):
            for word in combinations_with_replacement(range(5), d):
                powers = tuple(word.count(i) for i in range(5))
                actual = graph.moment(powers)
                expected = {k: v for k,v in reference.get(powers, {}).items() if v}
                assert actual == expected, (edges, powers)
                checked += 1
                coefficient_slots += (d+4)*(d+3)//2
    print(f"{checked} full source polynomials, {coefficient_slots} exact coefficient slots")

    # At the bivalent vertex 0 its two outgoing currents sum to lambda_0.
    # The two degree-seven integrals thus determine a degree-six integral.
    edges = ((0,1), (0,2), (1,2), (1,3), (2,3))
    graph = Bitriangle(edges)
    base = (2,0,1,2,1)
    expected = {(i+1,j,k): v for (i,j,k),v in graph.moment(base).items()}
    actual = {}
    for edge in (0,1):
        powers = tuple(p+int(i == edge) for i,p in enumerate(base))
        for k,v in graph.moment(powers).items():
            actual[k] = actual.get(k,0)+v
    assert {k:v for k,v in actual.items() if v} == expected and expected
    print("Degree-seven current conservation holds as a polynomial in all sources.")


if __name__ == "__main__":
    main()
