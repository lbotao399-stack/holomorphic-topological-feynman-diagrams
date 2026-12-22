from collections import Counter
from math import comb
from fractions import Fraction as F

v=[(0,0),(1,0),(1,1)]
def add(x,y):return x[0]+y[0],x[1]+y[1]
def times(a,x):return a*x[0],a*x[1]
def sub(x,y):return add(x,times(-1,y))
def raw_score(i,j,k):
    p=Counter()
    d=sub(v[k],v[j])
    x=sub(times(2,v[i]),add(v[j],v[k]))
    for e in (-1,1):
        p[times(3*e,d)]+=2
        for f in (-1,1):
            p[add(times(e,x),times(2*f,d))]-=1
    return p
scores=[raw_score(i,j,k) for i,j,k in [(0,1,2),(1,0,2),(2,0,1)]]
for S,expected in [({0},95),({2},91),({0,2},91)]:
    raw=Counter()
    for i,score in enumerate(scores):
        for (a,b),n in score.items():
            for q in (-1,1) if i in S else (0,):
                # Substitute old v=u*w, multiply u^7*w^3, add weight u^q.
                raw[a+b+7+q,b+3]+=n
    expanded=Counter()
    for (a,b),c in raw.items():
        assert a>=0 and b>=0
        for i in range(a+1):
            for j in range(b+1):
                expanded[i,j]+=c*comb(a,i)*comb(b,j)
    assert min(expanded.values())>=0
    assert sum(c!=0 for c in expanded.values())==expected
assert 2<F(32,15)<F(5,2)
print("exact shape-weighted ratio: three coefficient checks passed")
