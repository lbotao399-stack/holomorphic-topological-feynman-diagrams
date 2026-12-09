"""Exact signed subrules of the three-point tensor interval cubature.

For total polynomial degree d, an even monomial uses at most floor(d/2)
noncentral coordinates. The three-point rule's noncentral mass is 5/9;
its exact binomial moments determine a smaller signed orbit rule.
"""
from fractions import Fraction
from functools import lru_cache
from math import comb

from flint import fmpq, fmpq_mat


@lru_cache(maxsize=None)
def orbit_rule(intervals, total_degree):
    maximum = min(intervals, total_degree//2)
    if maximum >= intervals:
        return None
    selected = sorted(sorted(range(intervals+1), key=lambda k: (comb(intervals,k)*2**k,k))
                      [:maximum+1])
    matrix = fmpq_mat([[fmpq(comb(j,k),comb(intervals,k)) for j in selected]
                       for k in range(maximum+1)])
    values = matrix.solve(fmpq_mat([[fmpq(5,9)**k] for k in range(maximum+1)]))
    weights = tuple(Fraction(int(values[j,0].p),int(values[j,0].q))
                    for j in range(len(selected)))
    if any(sum(weight*Fraction(comb(j,k),comb(intervals,k))
               for j,weight in zip(selected,weights)) != Fraction(5,9)**k
           for k in range(maximum+1)):
        raise ArithmeticError("The exact signed orbit moments failed.")
    nodes = sum(comb(intervals,j)*2**j for j in selected)
    if nodes >= 3**intervals:
        return None
    return tuple(zip(selected,weights))


def node_count(intervals, rule):
    return sum(comb(intervals,j)*2**j for j,_ in rule)


def node_weights(intervals, rule):
    return {j:weight/(comb(intervals,j)*2**j) for j,weight in rule}
