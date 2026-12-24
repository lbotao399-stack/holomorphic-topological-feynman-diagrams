
"""Local q13 reconstruction from singleton IBP, without enumerating q13."""
from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from itertools import permutations
import sys
import k5_q7 as base
from k5_q13_span_rank import direct_context

q=F(13,2)
base.q=q
tests=base.rules(base.K5)
where={e:i for i,e in enumerate(base.K5)}
orders=[]
for v,j in permutations(range(5),2):
    d=where[tuple(sorted((v,j)))]
    ops=tuple((where[tuple(sorted((v,k)))],where[tuple(sorted((j,k)))])
              for k in range(5) if k not in (v,j))
    orders.append((d,ops))

@lru_cache(maxsize=None)
def converges(a):
    return sum(a)==39 and min(a)>=1 and max(a)<=6 and base.conv(a,q,tests)

@lru_cache(maxsize=None)
def direct(a):
    if not direct_context(a,q,1):return None
    return base.direct(a)[1]


def neighbours(target):
    """A row can contain the target on the diagonal or after one directed shift."""
    bases={target}
    for r,z in permutations(range(10),2):
        if not set(base.K5[r])&set(base.K5[z]):continue
        a=list(target);a[r]+=1;a[z]-=1
        if min(a)<1 or max(a)>6:continue
        a=base.orbit(tuple(a))
        if converges(a):bases.add(a)
    for a in sorted(bases):
        for d,ops in orders:
            if a[d]>=6 or any(a[r]<=1 or a[t]>=6 for r,t in ops):continue
            row=Counter({a:int(2*(-3*q+2*a[d]+sum(a[r] for r,_ in ops)))})
            for r,t in ops:
                for z,n in ((d,-1),(t,1)):
                    b=list(a);b[r]-=1;b[z]+=1
                    b=base.orbit(tuple(b))
                    if not converges(b):break
                    row[b]+=int(n*2*(q-a[z]-1))
                else:continue
                break
            else:
                row={b:c for b,c in row.items() if c}
                if target in row:
                    yield row


def immediate(target):
    target=base.orbit(target)
    assert converges(target) and not direct_context(target,q,1)
    witnesses={}
    for row in neighbours(target):
        if any(a!=target and not direct_context(a,q,1) for a in row):continue
        # Normalize projective coefficient vectors before tallying them.
        divisor=row[target]
        row={a:F(c,divisor) for a,c in row.items()}
        key=tuple(sorted(row.items()))
        if key in witnesses:continue
        ans=tuple(-sum(c*direct(a)[k] for a,c in row.items() if a!=target)
                  for k in range(2))
        witnesses[key]=ans
        if len(witnesses)>=2:break
    assert witnesses and len(set(witnesses.values()))==1,witnesses
    return next(iter(witnesses.values())),len(witnesses)



SAMPLES = {
    "1144623666": (F(1579,1081344000),F(595053,1374389534720)),
    "1145623665": (F(-49759,6488064000),F(893667,944892805120)),
    "1145632656": (F(181,86507520),F(-226785,1511828488192)),
    "1145632665": (F(3,450560),F(-942285,1511828488192)),
    "1235442666": (F(49,2162688000),F(818249,15118284881920)),
    "1236466416": (F(78607,6488064000),F(-177729,236223201280)),
}

if __name__=="__main__":
    for key in sys.argv[1:] or SAMPLES:
        ans,n=immediate(tuple(map(int,key)))
        if key in SAMPLES:assert ans==SAMPLES[key] and n==2
        print(key,*ans,"distinct normalized local rows",n)
