
"""Exact combinatorial checks for saturated-pentagon position IBP gaps."""
from collections import Counter
from fractions import Fraction as F
from itertools import permutations
from math import comb

import k5_q7 as base

CYCLE={(0,3),(0,4),(1,2),(1,4),(2,3)}
HIGH=tuple(j for j,e in enumerate(base.K5) if e in CYCLE)
LOW=tuple(j for j,e in enumerate(base.K5) if e not in CYCLE)


def comps(n,t):
    if n==1:
        if t>0:yield (t,)
        return
    for i in range(1,t-n+2):
        for tail in comps(n-1,t-i):yield (i,*tail)


def expected(m):
    return (comb(m+2,4)+4*int((m+3)%5==0)+5*comb((m-2)//2+2,2))//10


def saturated(a,m):
    return Counter(v for i,e in enumerate(base.K5) if a[i]==m for v in e)


def check(m):
    q=F(2*m+1,2)
    tests=base.rules(base.K5)
    reps=set()
    margin=None
    for lo in comps(5,m+3):
        a=[m]*10
        for j,b in zip(LOW,lo):a[j]=b
        assert max(lo)<m and sum(a)==6*q
        small=min(sum(a[i] for i in S)-q*L for S,L in tests)
        assert small>0
        margin=small if margin is None else min(margin,small)
        for x,y in permutations(range(10),2):
            if not set(base.K5[x])&set(base.K5[y]):continue
            b=a[:];b[x]+=1;b[y]-=1
            if min(b)<1 or max(b)>m:continue
            assert len(saturated(b,m))==5
        if m >= 3:
            e = max(LOW, key=lambda j: a[j])
            low = [n - int(j in HIGH or j == e) for j,n in enumerate(a)]
            assert tuple(j for j,n in enumerate(low) if n == m-1) == HIGH
            assert base.conv(tuple(low), q-1, tests)
            marked_targets = []
            for C in base.COTREES:
                if e not in C:
                    continue
                upper = [n + int(j in C) for j,n in enumerate(low)]
                if upper.count(m) >= 5:
                    marked_targets.append(upper)
            assert marked_targets == [a]
        reps.add(base.orbit(tuple(a)))
    assert len(reps)==expected(m)
    print(m,len(reps),"min strict margin",margin,"marked bypass verified" if m>=3 else "first pole")
    if m==6:
        assert list(map(lambda a:"".join(map(str,a)),sorted(reps))) == [
            "1166616615","1166616624","1166616633","1166626623","1166626632",
            "1166626641","1166636631","1266626613","1266626622","1266636621"]


if __name__=="__main__":
    for m in range(2,11):check(m)
