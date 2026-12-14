"""Exact positive-jet functional without vanishing wave momenta."""
from fractions import Fraction as Q
from itertools import combinations
from math import comb, prod
import json

nodes = [Q(-1)] + [t for j in range(2,6) for t in (Q(j),Q(1,j))]
weights = [prod(y/(y-x) for y in nodes if y != x) for x in nodes]


def powers(d, n):
    if n == 1:
        yield (d,)
        return
    for i in range(d+1):
        for rest in powers(d-i,n-1):
            yield (i,)+rest


def main():
    assert len(set(nodes)) == 9 and prod(nodes) == -1
    coeff = [sum(w*x**k for x,w in zip(nodes,weights)) for k in range(10)]
    assert coeff == [1]+[0]*8+[-1]
    # Choose the member of each complementary pair containing coordinate 0.
    pairs = [s for d in range(1,7) for s in combinations(range(1,7),d)]
    assert len(pairs) == 63
    passed = active = 0
    for p in powers(9,7):
        v = 1 + sum((-1)**len(s)*coeff[sum(p[i] for i in s)] for s in pairs)
        assert v == int(all(p))
        passed += 1
        active += int(v)
    assert [Q(1-(-1)**k,2) for k in range(3)] == [0,1,0]
    # Generic perturbation, nine varying vector polarizations, one fixed potential.
    for k in range(33):
        v = sum((-1)**(i-1)*comb(33,i)*i**k for i in range(1,34))
        assert v == int(k == 0)
    n = 2*(1+len(pairs)*len(nodes))
    return dict(nodes=list(map(str,nodes)), weights=list(map(str,weights)),
                checked=passed, retained=active, samples=n,
                evaluations=[n*k for k in (60,77)], interpolation_degree=32)


if __name__ == '__main__':
    print(json.dumps(main(),indent=2))
