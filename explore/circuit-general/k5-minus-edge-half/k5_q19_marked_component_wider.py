
from k5_q15_geometry import orbit,converges,INC
from k5_q7 import COTREES
from collections import Counter,defaultdict
LOW="1299968274 1389958365 1389968364 1389978363 2279937648 2279937738 2279946558 2279946648 2279946738 2279946828 2279955558 2279955648 2279955738 2279955828 2279964648 2279964738 2388678393 2388948366 2388958365 2388968364 2388978363 3369837648 3369837738 3369846558 3369846648 3369846738 3369855558 3369855648 3369855738 3369864648 3369864738 3369873738"
T={tuple(map(int,a)) for a in LOW.split()}
L=defaultdict(set)
for a in T:
 for C in COTREES:
  b=tuple(x-(i in C) for i,x in enumerate(a))
  if converges(b,17):L[orbit(b)].add(a)
print("LOWER SOURCE CENSUS",len(L),Counter(len(t) for t in L.values()),flush=True)
print("predecessors by target",[(a,sum(a in z for z in L.values())) for a in sorted(T)],flush=True)

from fractions import Fraction as F
from hashlib import sha256
from base64 import b64decode
from zlib import decompress
from pathlib import Path
import sys
p=Path(sys.argv[1]).read_bytes().strip()
if b"\n" not in p:p=decompress(b64decode(p))
p=p.rstrip()+b"\n"
q=Path(sys.argv[2]).read_bytes().rstrip()+b"\n"
assert sha256(p).hexdigest()=="251f94c622462786c5d5aeb40732787f49c5d88c9de2c14c2987827813b0de45"
assert sha256(q).hexdigest()=="9fb8a1577d503b1d7a4db21fb977a0e243964c923f0151229b4ed8ceb978f702"
K={tuple(map(int,s)) for s in (p+q).decode().split()}
assert len(K)==31714 and not T&K
K.update(tuple(map(int,x)) for x in "1289973954 1289973963 1289973972 1289988372 2288838882 2288928828 2378793882".split())
assert len(K)==31721
RAT={tuple(map(int,k)):F(p,q) for k,p,q in [["1299968274",1,1],["1389958365",-1,13],["1389968364",1,13],["1389978363",-1,13],["2279937648",1,1],["2279937738",-1,1],["2279946558",1,1],["2279946648",-1,1],["2279946738",1,1],["2279946828",-1,1],["2279955558",-1,1],["2279955648",1,1],["2279955738",-1,1],["2279955828",1,1],["2279964648",-1,1],["2279964738",1,1],["2388678393",1,13],["2388948366",-1,13],["2388958365",1,13],["2388968364",-1,13],["2388978363",1,13],["3369837648",1,13],["3369837738",-1,13],["3369846558",1,13],["3369846648",-1,13],["3369846738",1,13],["3369855558",-1,13],["3369855648",1,13],["3369855738",-1,13],["3369864648",-1,13],["3369864738",1,13],["3369873738",-1,13]]}
ST=Counter();First=None
assert len(RAT)==32 and set(RAT)==T
def d(a,n):return tuple(sum(a[i] for i in S)-n for S in INC)
def vectors(a):
    R=[Counter() for _ in range(11)]
    for C in COTREES:
        b=tuple(x+(i in C) for i,x in enumerate(a))
        assert converges(b,19)
        y=orbit(b);R[10][y]+=1
        for j in C:R[j][y]+=1
    return R
def prune(R):
    return {b:F(c) for b,c in R.items() if c and b not in K and min(d(b,19))>0}
def ratio(a,j):return F(1) if j==10 else F(2*a[j],17)
def show(a,W,N,label):
    assert set(N)<=T and any(N.values())
    z=sum((c*RAT[b] for b,c in N.items()),F(0))
    ST[label,len(N),bool(z)]+=1
    if z:print('WIDER COMPONENT SEED',a,sorted(W.items()),sorted(N.items()),z,'lower amplitude',sum((ratio(a,j)*c for j,c in W.items()),F(0)),flush=True)
P=[];stats=Counter();roots0={}
for a in sorted(L):
    U=vectors(a);V=[prune(R) for R in U]
    for j,R in enumerate(V):
        if R:P.append((a,j,R))
        if R and set(R)<=T:show(a,{j:F(1)},R,"DIRECT PROJECTED")
    X=[(R.copy(),{j:F(1)}) for j,R in enumerate(V) if R]
    def subtract(X,Y,k):
        for b,c in Y.items():
            x=X.get(b,F(0))-k*c
            if x:X[b]=x
            elif b in X:del X[b]
    root=tuple(map(int,"1299968274"))
    while True:
        Z={b for R,W in X for b in R if b not in T}
        if not Z:break
        b=min(Z,key=lambda b:(sum(b in R for R,W in X),b))
        pri=min((len(R),i) for i,(R,W) in enumerate(X) if b in R)[1]
        R,W=X.pop(pri);c=R[b]
        for S,Y in X:
            if b not in S:continue
            k=S[b]/c
            subtract(S,R,k);subtract(Y,W,k)
    left=[(R,W) for R,W in X if R]
    stats[len(left)]+=1
    for R,W in left:show(a,W,R,"LOCAL EXACT TARGET SUPPORT")
print("MARKED PILOT source count",len(L),"rows",len(P),"union target-only",dict(stats),flush=True)
print("MARKED PILOT support widths",Counter(len(r) for a,j,r in P),"unknown universe",len({b for a,j,R in P for b in R}),flush=True)

print("WIDER 773 COMPATIBLE",sorted(ST.items()),flush=True)
