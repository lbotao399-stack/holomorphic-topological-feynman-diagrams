"""Batch triangle moments at q = 15/2 for the two simple four-loop cores."""
from fractions import Fraction as F
from functools import cache, lru_cache
from math import factorial, lcm
from pathlib import Path
import sys
import numpy as np

sys.path.insert(0,str(Path(__file__).resolve().parents[3]/'circuit-general/cores'))
import gutil
import cores
import odd_three_point as triangle

Q = F(15,2)
PRISM = ((0,1),(0,2),(0,3),(1,4),(1,5),(2,3),(2,5),(3,4),(4,5))
ORDER = (1,2,5,4,3,8,0,6,7)
PERM = (0,2,3,1,5,4)
K33 = ((0,1),(0,3),(0,5),(1,2),(1,4),(2,3),(2,5),(3,4),(4,5))
K33_ORDER = (0,1,2,3,5,6,4,7,8)
K33_PERM = (0,2,4,1,3,5)
assert tuple(K33[i] for i in K33_ORDER) == tuple(tuple(sorted((K33_PERM[a],K33_PERM[b]))) for a,b in cores.K33)
assert tuple(PRISM[i] for i in ORDER) == tuple(tuple(sorted((PERM[a],PERM[b]))) for a,b in cores.PRISM)


@cache
def integer_star(beta):
    polynomial = triangle._unit_star(beta,Q)
    den = lcm(*(v.denominator for v in polynomial.values()))
    return tuple((a,b,c,int(v*den)) for (a,b,c),v in polynomial.items() if v), den


@lru_cache(maxsize=8192)
def two_stars(left,right):
    p,d = integer_star(left)
    t,e = integer_star(right)
    coeff = {}
    for a,b,c,v in p:
        for x,y,z,w in t:
            key = a+x,b+y,c+z
            coeff[key] = coeff.get(key,0)+v*w
    return tuple((*k,v) for k,v in coeff.items() if v),d*e


@cache
def measure(a,b,c):
    u,v = triangle._with_measure(a,b,c,Q)
    den = lcm(u.denominator,v.denominator)
    return int(u*den),int(v*den),den


@cache
def kernel(stars,x,y):
    # Integer arithmetic until the final two channels. Group equal denominators.
    if len(stars)==1:
        terms,d = integer_star(stars[0])
    else:
        terms,d = two_stars(*stars)
    groups = {}
    for i,j,k,w in terms:
        u,v,e = measure(i+x,j+y,k)
        row = groups.setdefault(e,[0,0])
        row[0] += u*w
        row[1] += v*w
    denom = lcm(*groups)
    return tuple(sum(row[j]*(denom//e) for e,row in groups.items()) for j in range(2))+(d*denom,)


@cache
def period(edges,alpha):
    if edges == PRISM:
        p = tuple(alpha[i] for i in ORDER)
        a,b,c = p[6:]
        u,v,d = kernel((p[:3],p[3:6]),-2*b,-2*c)
        weight = factorial(a-1)*factorial(b-1)*factorial(c-1)
        return F(u*weight,d), F(v*weight,d)
    assert edges == K33
    alpha = tuple(alpha[i] for i in K33_ORDER)
    stars = sorted((tuple(Q-a for a in row) for row in zip(alpha[:3],alpha[3:6],alpha[6:])),
                   key=lambda b: (len(integer_star(b)[0]),b))
    terms,d = two_stars(stars[0],stars[1])
    groups = {}
    for a,b,c,w in terms:
        for x,y,z,t in integer_star(stars[2])[0]:
            u,v,e = measure(a+x,b+y,c+z)
            row = groups.setdefault(e,[0,0])
            row[0] += u*w*t
            row[1] += v*w*t
    denom = lcm(*groups)
    return tuple(F(sum(row[j]*(denom//e) for e,row in groups.items()),
                   d*denom*integer_star(stars[2])[1]) for j in range(2))


@cache
def tests(edges):
    # All proper cyclic subsets. Positive powers handle the remaining forests.
    rows = [(mask,rank) for mask,rank in gutil.subset_ranks(edges) if rank]
    return (np.array([[(mask>>i)&1 for mask,_ in rows] for i in range(9)],dtype=np.int16),
            np.array([15*rank for _,rank in rows],dtype=np.int16))


def integrate(edges,grouped,worker):
    edges = tuple(edges)
    incidence,bounds = tests(edges)
    vectors = np.asarray(list(grouped),dtype=np.int16)
    assert vectors.min() >= 1 and np.all(vectors.sum(axis=1)==30)
    margin = int(np.min((2*vectors)@incidence-bounds))
    assert margin > 0
    # Fresh, separately classified read-only worker call on deterministic controls.
    ordered = list(grouped)
    controls = sorted(set([ordered[0],ordered[len(ordered)//2],ordered[-1]]))
    for alpha in controls:
        expected,_ = worker.integrate(edges,'15/2',{alpha:F(1)})
        assert set(expected) <= {'sqrtpi^4','sqrtpi^8'}
        assert tuple(F(expected.get(k,0)) for k in ('sqrtpi^4','sqrtpi^8')) == period(edges,alpha)
    total = [F(0),F(0)]
    for alpha,weight in grouped.items():
        u,v = period(edges,alpha)
        total[0] += weight*u
        total[1] += weight*v
    return dict(zip(('sqrtpi^4','sqrtpi^8'),map(str,total))), dict(
        weighted_scalar_orbits=len(grouped),cyclic_inequalities=len(grouped)*len(bounds),
        minimum_margin=str(F(margin,2)),worker_controls=controls,pole='15/2')
