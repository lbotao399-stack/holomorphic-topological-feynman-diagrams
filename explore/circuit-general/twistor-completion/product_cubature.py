"""Source-independent exact subrules using the affine determinant's total degree."""
from collections import defaultdict
from fractions import Fraction
from functools import lru_cache
from itertools import product
from math import prod

from htk.dirichlet import simplex_rule
from interval_cubature import orbit_rule, node_weights


@lru_cache(maxsize=None)
def compressed_rule(dimensions, total_degree):
    """Return original tensor-row indices and their exact rational weights.

Each block has degree at most five and uses the original degree-five rule.
An interval has its original three Gauss nodes. Higher-dimensional simplices
use the existing nested Grundmann--Moeller rules of degrees one, three and
five. A level-s difference annihilates block degree below 2s, so differences
with level sum above floor(total_degree/2) cannot contribute.
"""
    if not dimensions:
        return None
    dimensions = tuple(dimensions)
    if all(d == 1 for d in dimensions):
        rule = orbit_rule(len(dimensions),total_degree)
        if rule is None:
            return None
        weights = node_weights(len(dimensions),rule)
        result = tuple((index,weights[sum(node != 1 for node in nodes)])
                       for index,nodes in enumerate(product(range(3),repeat=len(dimensions)))
                       if sum(node != 1 for node in nodes) in weights)
        return {"method":"exact binomial orbit moments", "tensor_nodes":3**len(dimensions),
                "nodes":result}
    counts, differences = [], []
    for dimension in dimensions:
        if dimension == 1:
            counts.append(3)
            differences.append(({1:Fraction(1)},
                                {0:Fraction(5,18),1:Fraction(-5,9),2:Fraction(5,18)}))
            continue
        full = simplex_rule(dimension,4).nodes
        location = {point:index for index,(point,weight) in enumerate(full)}
        counts.append(len(full))
        previous = {}
        levels = []
        for level in range(3):
            current = {location[point]:weight for point,weight in simplex_rule(dimension,2*level).nodes}
            difference = {index:current.get(index,Fraction(0))-previous.get(index,Fraction(0))
                          for index in current.keys() | previous.keys()}
            levels.append({index:weight for index,weight in difference.items() if weight})
            previous = current
        differences.append(tuple(levels))
    accumulated = defaultdict(Fraction)
    for levels in product(*(range(len(block)) for block in differences)):
        if sum(levels) > total_degree//2:
            continue
        factors = [block[level].items() for block,level in zip(differences,levels)]
        for entries in product(*factors):
            index,weight = 0,Fraction(1)
            for count,(node,value) in zip(counts,entries):
                index = count*index+node
                weight *= value
            accumulated[index] += weight
    result = tuple(sorted((index,weight) for index,weight in accumulated.items() if weight))
    if len(result) >= prod(counts):
        return None
    return {"method":"nested exact simplex differences", "tensor_nodes":prod(counts),
            "nodes":result}
