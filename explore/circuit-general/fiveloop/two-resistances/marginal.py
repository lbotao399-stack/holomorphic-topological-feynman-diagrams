"""Exact integration over two original resistances of a five-loop C^2 kernel."""

import argparse
from fractions import Fraction as F
from functools import lru_cache
from math import comb, factorial
from pathlib import Path
import random
import sys

from flint import fmpq, fmpq_mat

ROOT = Path(__file__).resolve().parents[4]
sys.path[:0] = [str(ROOT / "code"), str(ROOT / "explore/circuit-general/atlas")]
from graphs_enum import admissible
from htk.graph import Graph
from htk.treeflow import tree_flow


def beta(a, b):
    if a <= 0 or b <= 0:
        raise ValueError(f"Nonintegrable beta powers {a}, {b}")
    return F(factorial(a-1)*factorial(b-1), factorial(a+b-1))


def moment(i, j, q, A, B, C, D):
    """Integrate x^i y^j/(Axy+Bx+Cy+D)^q. Return rational and log coefficients."""
    A, B, C, D = map(F, (A, B, C, D))
    m, n = i+1, q-i-1
    if min(m, n, j+1, q-j-1) <= 0:
        raise ValueError("Nonintegrable single-resistance exponent")
    scale = beta(m, n) * D**(j+1-n)/(C**(j+1)*B**m)
    eta = 1 - A*D/(B*C)
    if eta == 0:
        return scale*beta(j+1, q-j-1), F(0)
    if eta == 1:
        return scale*beta(j+1, n-j-1), F(0)
    if not 0 < eta < 1:
        raise ValueError("Kirchhoff transfer determinant has the wrong sign")
    rational = logarithm = F(0)
    for u in range(q-j-1):
        h = j+u
        outer = (-1)**u*comb(q-j-2, u)/eta**(h+1)
        for ell in range(h+1):
            coeff = outer*(-1)**ell*comb(h, ell)
            exponent = ell-m+1
            if exponent:
                rational += coeff*(1-(1-eta)**exponent)/exponent
            else:
                logarithm += coeff
    return scale*rational, scale*logarithm


@lru_cache(maxsize=1)
def graphs():
    return [Graph(g.number_of_nodes(), sorted(tuple(sorted(e)) for e in g.edges()))
            for g in admissible(2, 5)]


def historical_sources(index):
    rng = random.Random(1000+index)
    return [[rng.randint(-3, 3) for _ in range(2)] for _ in range(graphs()[index].nv-1)]


def as_flint(value):
    value = F(value)
    return fmpq(value.numerator, value.denominator)


def fraction(value):
    return F(int(value.p), int(value.q))


class Kernel:
    def __init__(self, graph, sources):
        if graph.loops != 5 or graph.ne != 11:
            raise ValueError("This determinant requires an admissible five-loop graph on C^2")
        self.graph = graph
        self.C = fmpq_mat(graph.cycle_matrix())
        self.transpose = self.C.transpose()
        self.flow = fmpq_mat([[as_flint(x) for x in row] for row in tree_flow(graph, sources)])
        if self.flow.ncols() != 2:
            raise ValueError("Each source must have two components")
        self.vandermonde = fmpq_mat([[k**i for i in range(5)] for k in range(1, 6)]).inv()

    def at(self, times):
        if len(times) != self.graph.ne or any(t <= 0 for t in times):
            raise ValueError("Give eleven positive original resistances")
        diagonal = fmpq_mat(11, 11)
        for i, time in enumerate(times):
            diagonal[i, i] = as_flint(time)
        weighted = self.C*diagonal
        M = weighted*self.transpose
        U = M.det()
        current = self.flow - self.transpose*M.solve(weighted*self.flow)
        # Omit the final column. The sign (-1)^10 is positive.
        exterior = fmpq_mat([[self.C[r, e]*current[e, j] for e in range(10)]
                             for j in range(2) for r in range(5)]).det()
        numerator = exterior*U**5/diagonal[10, 10]
        return U, numerator

    def polynomial(self, times, first, second):
        if first == second or not {first, second} <= set(range(11)):
            raise ValueError("Select two distinct original edge indices from 0 through 10")
        if len(times) != 11 or any(t <= 0 for i, t in enumerate(times) if i not in (first, second)):
            raise ValueError("Give positive values for the nine remaining resistances")
        times = list(times)
        samples = fmpq_mat(5, 5)
        values = {}
        for i in range(5):
            times[first] = i+1
            for j in range(5):
                times[second] = j+1
                U, samples[i, j] = self.at(times)
                if i < 2 and j < 2:
                    values[i+1, j+1] = fraction(U)
        A = values[2, 2]-values[1, 2]-values[2, 1]+values[1, 1]
        B = values[2, 1]-values[1, 1]-A
        C = values[1, 2]-values[1, 1]-A
        D = values[1, 1]-A-B-C
        if A < 0 or min(B, C, D) <= 0:
            raise ValueError("This pair requires a different graph or convergence sector")
        coeff = self.vandermonde*samples*self.vandermonde.transpose()
        return (A, B, C, D), {(i, j): fraction(coeff[i, j])
                               for i in range(5) for j in range(5) if coeff[i, j]}


def integrate(polynomial, kirchhoff):
    A, B, C, D = kirchhoff
    rational = logarithm = F(0)
    for (i, j), coeff in polynomial.items():
        a, b = moment(i, j, 7, A, B, C, D)
        rational += coeff*a
        logarithm += coeff*b
    # A zero log coefficient needs no logarithm, including the series-edge limit.
    return rational, logarithm, F(B*C, A*D) if logarithm else F(1)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("index", type=int, choices=range(70), metavar="INDEX")
    parser.add_argument("first", type=int)
    parser.add_argument("second", type=int)
    parser.add_argument("--times", nargs=11, type=F, default=[F(1)]*11,
                        help="other nine resistances; entries on the two integrated edges are ignored")
    args = parser.parse_args()
    kernel = Kernel(graphs()[args.index], historical_sources(args.index))
    kirchhoff, numerator = kernel.polynomial(args.times, args.first, args.second)
    rational, coefficient, argument = integrate(numerator, kirchhoff)
    print(f"{rational} + ({coefficient}) log({argument})" if coefficient else rational)


if __name__ == "__main__":
    main()
