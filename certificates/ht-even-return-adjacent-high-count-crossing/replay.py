from collections import defaultdict
from fractions import Fraction as F
from math import comb, factorial
from pathlib import Path
import json,sys
A=json.loads(Path(sys.argv[1]).read_text())
C=[[{k:F(v) for k,v in row.items()} for row in c] for c in A['rows']]
I={k:tuple(map(F,v)) for k,v in A['outwardPrimitiveIntervals'].items()}
from functools import cache
@cache
def mon(k,n,j,l,u):
    return sum(F(comb(k,h)*comb(j,h),comb(n,h))*l**(k-h)*(u-l)**h for h in range(min(k,j)+1))
def bound(terms,l,u):
    n=max(k for k,q,d in terms)
    S=[]
    for j in range(n+1):
        L=defaultdict(F)
        for k,p,d in terms:
            h=mon(k,n,j,l,u)*d
            for key,v in p.items():L[key]+=h*v
        b=[sorted((v*o,v*p)) for k,v in L.items() for o,p in [I[k]]]
        S.append(tuple(map(sum,zip(*b))) if b else (F(0),F(0)))
    return min(l for l,u in S),max(u for l,u in S)
R=[(k,c[0],F(1)) for k,c in enumerate(C)]
D=[(k-1,c[0],F(k)) for k,c in enumerate(C) if k]
D2=[(k-2,c[0],F(k*(k-1))) for k,c in enumerate(C) if k>=2]
S=[(k,c[1],F(1)) for k,c in enumerate(C) if len(c)>1]
T=S+[(j+2,c,d/12) for j,c,d in D2]

l,h=F('3.63151'),F('3.86287')
assert bound(R,l,l)[0]>0>bound(R,h,h)[1]
ans=[];N=48
for j in range(N):
    a,b=l+(h-l)*F(j,N),l+(h-l)*F(j+1,N)
    p=bound(R,a,b)
    if p[0]>0 or p[1]<0:continue
    dd=bound(D,a,b);t=bound(T,a,b)
    assert dd[1]<0<t[0]
    ans.extend(-x/y for x in t for y in dd)
assert ans and F('7.72149')<min(ans)<=max(ans)<F('19.58567')
print('positive common raw crossing-source limit strictly between 7.72149 and 19.58567')
print('separately link fixed-critical a2 sign proof for the side of gauge approach')
