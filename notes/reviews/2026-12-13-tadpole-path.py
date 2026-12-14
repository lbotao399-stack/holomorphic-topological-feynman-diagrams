"""Check the angular walk sum and the law of the first path current."""
import json
import sys
from fractions import Fraction as Q
from math import comb, prod
from pathlib import Path

base = Path(__file__).resolve().parents[2] / 'explore/physics/3d-induced-level'
sys.path[:0] = [str(base), str(base/'tadpole-moments')]
import moments
from coulomb import moment, polynomial


def poch(x, d):
    return prod((x + i for i in range(d)), start=Q(1))


def check(ds):
    n, d = len(ds), sum(ds)
    walk_value = Q(str(moments.normalized(ds)))
    coeff = polynomial(ds)
    assert set(coeff) == set(range(2*d + 1)) and min(coeff.values()) > 0
    result = []
    for a in range(13):
        # Direct uniform and Dirichlet moments of W + U H.
        numerator = Q(0)
        for k, c in coeff.items():
            alpha = Q(n+k-1, 2)
            for j in range(a+1):
                numerator += (c*comb(a, j)*poch(alpha, a-j)
                              *poch(Q(3, 2), j)/(j+1))
        predicted = walk_value*numerator/(sum(coeff.values())*poch(n+d+Q(1, 2), a))
        assert predicted == moment(ds, a)
        if a in (0, 1, 12):
            result.append(str(predicted))
    return dict(powers=ds, mean_0_1_12=result)


if __name__ == '__main__':
    tests = [(2,0,1,0,2,0,1,0), (3,0,0,0,2,0,0,1,0,1),
             (0,1,0,2,1,0,3,0,0,0,1,0),
             (1,0,0,2,0,1,0,1,0,1,0,1,0,0,0,1)]
    tests.extend([(0,)*i for i in (2, 4, 8, 12, 16)])
    print(json.dumps([check(ds) for ds in tests], indent=2))
