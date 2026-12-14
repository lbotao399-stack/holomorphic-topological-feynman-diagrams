"""Check the horizontal equations by row reduction with conserving data."""
from itertools import product
from math import prod
import json

from flint import nmod_mat

prime = 1000003
# Each column of the three momenta has sum -1. The final potential
# coordinates vanish since the last normalized vector uses e_4.
momenta = [
    (1, 2, 3, 5, 7),
    (11, 17, 13, 19, 2),
    (-13, -20, -17, -25, -10),
]
covectors = [(3, 1, 4, 5, 0), (8, 2, 7, 1, 0), (3, 5, 6, 9, 0)]


def basis(i):
    if i < 5:
        return [{(i + k) % 5: 1} for k in range(1, 5)]
    return [{j: 1, 4: -1} for j in range(4)]


def reduce_equation(eq, pivots):
    while eq:
        j = min(eq)
        t = eq.pop(j) % prime
        if not t:
            continue
        if j not in pivots:
            inv = pow(t, -1, prime)
            pivots[j] = {k: (v*inv) % prime for k, v in eq.items() if v % prime}
            return
        for k, value in pivots[j].items():
            eq[k] = (eq.get(k, 0) - t*value) % prime


def solve(m):
    """One equation per bivector component and vector input tuple."""
    n = 4**m
    pivots = {}
    for row in product(range(4), repeat=m):
        equations = {}
        for i in range(m):
            directions = basis(i)
            offset = n*i + sum(t*4**k for k, t in enumerate(row) if k != i)
            for j, x in enumerate(directions):
                unknown = offset + j*4**i
                for a, v in x.items():
                    for b, w in directions[row[i]].items():
                        if a != b:
                            eq = equations.setdefault((min(a,b), max(a,b)), {})
                            eq[unknown] = eq.get(unknown, 0) + (v*w if a < b else -v*w)
        for key in sorted(equations, reverse=True):
            reduce_equation(equations[key], pivots)
    if m < 6:
        assert len(pivots) == n*m
        return len(pivots)
    # Back-substitute only the final response block, with the other
    # unknowns pivoting before it.
    free = sorted(set(range(6*n)).difference(pivots))
    assert free[0] >= 5*n and len(free) == 128
    expressions = {k: {k: 1} for k in free}
    for i in range(6*n-1, 5*n-1, -1):
        if i in expressions:
            continue
        eq = {}
        for j, factor in pivots[i].items():
            for k, c in expressions[j].items():
                eq[k] = (eq.get(k, 0) - c*factor) % prime
        expressions[i] = {k: x for k, x in eq.items() if x}
    return expressions, free, len(pivots)


def evaluate(expressions, free, d, a):
    result = []
    for row in product(range(4), repeat=5):
        k = sum(t*4**j for j,t in enumerate(row))
        multiplier = prod(d[(j+t+1) % 5] for j,t in enumerate(row))
        line = {}
        for j in range(4):
            for y, val in expressions[5*4096+k+j*1024].items():
                line[y] = (line.get(y, 0)+multiplier*a[j]*val) % prime
        result.append([line.get(x,0) for x in free])
    return result


if __name__ == "__main__":
    assert all(sum(col) == -1 for col in zip(*momenta))
    small = [solve(m) for m in (2, 4, 5)]
    expr, free, rank = solve(6)
    matrices = [evaluate(expr, free, d, a) for d,a in zip(momenta,covectors)]
    zero = [0]*len(free)
    one, two, three = matrices
    joint = nmod_mat([x+y+zero for x,y in zip(one,two)] +
                     [zero+y+z for y,z in zip(two,three)], prime)
    reduced, dim = joint.transpose().rref()
    if dim != 384:
        print("Rank", dim, flush=True)
    assert dim == 384
    columns = [next(i for i, x in enumerate(line) if x) for line in reduced.tolist()[:dim]]
    rows = joint.tolist()
    minor = int(nmod_mat([rows[i] for i in columns], prime).det())
    assert minor != 0
    print(json.dumps(dict(prime=prime, small_ranks=small, sixth_rank=rank,
                          nullity=len(free), conserving_rank=dim,
                          determinant=minor, joint=3*rank+dim), indent=2))
