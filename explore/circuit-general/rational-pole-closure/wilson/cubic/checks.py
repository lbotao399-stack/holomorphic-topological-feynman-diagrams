"""Exact checks of all-angle direct cubic exchanges for arbitrary jets."""
from collections import Counter
from itertools import permutations
from math import factorial
from fractions import Fraction as F
from pathlib import Path
import json
import sys
from cubic import (Q,probability,endpoint,reflect,transform,t,p,f)
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'perpendicular'))
import moments as perp


def q(a):
    return Q(a.numerator,a.denominator)


def translated(a,b,c,s):
    R,L = transform(a,b,c)
    start = F(1) if s.denominator==1 else F(1,2)
    v = 2*s*s
    z = (F(1,6) if start==1 else F(1,2))*v
    w = 1-2*s-v*sum((start+k)**-2 for k in range(int(s+1-start)))
    return R(q(s))*q(z),R(q(s))*q(w)+L(q(s))


def direct(a,b,c,s):
    N = a+b+c
    h = factorial
    num = F(h(a+c-1)*h(a+b-1)*h(N-1),h(a-1)*h(b-1)*h(c-1))
    series = perp.Series()
    shifts = tuple(range(b,N))+tuple(range(c,N))
    series.put(num,N,*(r+s for r in shifts))
    r,w,x = series.total(F(1) if s.denominator==1 else F(1,2))
    assert not x
    return q(r),q(w)


def bare():
    # pi^2 times the previously integrated probability of no inversions.
    theta = p/2-f
    h = (p*p/3+1+(3*theta**2-6*p*theta+2*p*p)*(1+t*t)
         +3*(p-theta)*t-theta*(p-theta)*(2*p-theta)*t*(1+t*t))
    return (h/6,(2*p*p-3*theta*p-2*h+reflect(h))/12,
            (3*theta*p-p*p+h-2*reflect(h))/12,reflect(h)/6)


def check():
    counts = Counter()
    prior = bare()
    left = (0,1,2)
    orders = tuple(permutations(left))
    for J in range(8):
        for u in range(J+1):
            for v in range(J+1-u):
                m = (u+1,v+1,J-u-v+1)
                if J<=4:
                    for n in range(9):
                        assert direct(*m,F(n,2)) == translated(*m,F(n,2))
                        counts['independent integer and half moments'] += 1
                rows = []
                for w in orders:
                    h = probability(m,left,w)
                    rows.append(h)
                    assert h==probability(m,w,left)==probability(m,w[::-1],left[::-1])
                    assert reflect(h)==probability(m,left,w[::-1])
                    assert h==probability(tuple(m[i] for i in w),left,
                                          tuple(w.index(i) for i in left))
                    if J==0:
                        assert h==prior[sum(i>j for l,j in enumerate(w) for i in w[:l])]
                        counts['bare symbolic identities'] += 1
                    y,z,r = perp.probability(m,left,w)
                    assert not r and h.compose(0*t,0*t,p) == q(y)*p*p+q(z)
                    counts['perpendicular identities'] += 1
                    rhs = sum(m[i]*probability(tuple(v+(k==i) for k,v in enumerate(m)),
                                               left,w) for i in left)
                    assert rhs==sum(m)*h
                    counts['whole-line derivative identities'] += 1
                    if w!=left:
                        assert not endpoint(h)
                        counts['nonmatching parallel limits'] += 1
                    if w!=left[::-1]:
                        assert not endpoint(reflect(h))
                        counts['nonmatching antiparallel limits'] += 1
                    assert h.degrees()[0]==2*J+3
                    counts['sharp degree checks'] += 1
                assert sum(rows)==endpoint(rows[0])
                counts['marginal sums'] += 1
                # Delete one independent point from both orderings.
                for pair in ((0,1),(1,0)):
                    value = sum(probability(m,left[:i]+(2,)+left[i:-1],
                                pair[:k]+(2,)+pair[k:]) for i in left for k in left)
                    angle = p/2+f if pair==(0,1) else p/2-f
                    assert value == p*angle/2
                    counts['two-exchange marginals'] += 1
    values = {}
    for m in ((1,2,1),(4,2,3),(1,1,10),(5,7,11)):
        values[str(m)] = {''.join(str(i+1) for i in w):
            str(probability(m,left,w).compose(1+0*t,p/4,p)) for w in orders}
    return dict(checks=dict(counts),pi_squared_probability_at_pi_over_four=values)


if __name__=='__main__':
    print(json.dumps(check(),indent=2))
