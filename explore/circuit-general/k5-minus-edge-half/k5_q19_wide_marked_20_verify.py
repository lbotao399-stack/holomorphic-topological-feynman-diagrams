
from itertools import product,combinations
from collections import Counter,defaultdict
from hashlib import sha256
from k5_q15_geometry import orbit,converges,INC,POS
E=tuple(combinations(range(5),2))
def d(a,n):return tuple(sum(a[i] for i in S)-n for S in INC)
def rel(a,n,v,j):
    f=POS[tuple(sorted((v,j)))]
    K=tuple((POS[tuple(sorted((v,k)))],POS[tuple(sorted((j,k)))]) for k in range(5) if k not in (v,j))
    D=-3*n+4*a[f]+2*sum(a[r] for r,t in K);assert D%2
    R=Counter()
    for r,t in K:
        for w,sgn in ((f,-1),(t,1)):
            b=list(a);b[r]-=1;b[w]+=1;b=tuple(b)
            if not converges(b,n):return None
            R[orbit(b)]+=sgn*(n-2*a[w]-2)
    return D,tuple(sorted((b,c) for b,c in R.items() if c))

from fractions import Fraction as F
def cuts():
 L=[]
 for mask in range(1,(1<<10)-1):
  A=[i for i in range(10) if mask>>i&1];uf=list(range(5));rk=0
  def grab(k):
   while uf[k]!=k:k=uf[k]
   return k
  for i in A:
   v,j=E[i];v,j=grab(v),grab(j)
   if v!=j:rk+=1;uf[v]=j
  L.append((A,len(A)-rk))
 assert len(L)==1022
 return L
P=cuts()
def full(a,n,v,j):
 f=POS[tuple(sorted((v,j)))]
 R=rel(a,n,v,j)
 assert R is not None
 U=Counter(dict(R[1]));U[a]+=R[0]
 V=[a]
 for k in range(5):
  if k in (v,j):continue
  r=POS[tuple(sorted((v,k)))];t=POS[tuple(sorted((j,k)))]
  for u in (f,t):
   y=list(a);y[r]-=1;y[u]+=1;V.append(tuple(y))
 assert len(V)==7
 margin=min(2*sum(y[i] for i in S)-n*h for y in V for S,h in P)
 assert margin>0
 return U,margin


from pathlib import Path
from base64 import b64decode
from zlib import decompress
import sys
from k5_q7 import COTREES
p=Path(sys.argv[1]).read_bytes().strip()
if b"\n" not in p:p=decompress(b64decode(p))
p=p.rstrip()+b"\n"
q=Path(sys.argv[2]).read_bytes().rstrip()+b"\n"
assert sha256(p).hexdigest()=="251f94c622462786c5d5aeb40732787f49c5d88c9de2c14c2987827813b0de45"
assert sha256(q).hexdigest()=="9fb8a1577d503b1d7a4db21fb977a0e243964c923f0151229b4ed8ceb978f702"
z=Path(sys.argv[3]).read_bytes().rstrip()+b"\n"
assert sha256(z).hexdigest()=="e002a6315f010efd72b78fde7d67abc94e888be2217186a7325dc9191d17be09"
K=set((p+q+z).decode().split());assert len(K)==31721
from functools import lru_cache
@lru_cache(None)
def cut(a,n):
    assert converges(a,n)
    m=min(2*sum(a[i] for i in S)-n*h for S,h in P)
    assert m>0
    return m
def mark(a,j):
    cut(a,17);U=Counter()
    for C in COTREES:
        if j!=10 and j not in C:continue
        b=tuple(x+(i in C) for i,x in enumerate(a))
        cut(b,19);U[orbit(b)]+=1
    return U,F(1) if j==10 else F(2*a[j],17)

from ast import literal_eval
import re
rec={}
for line in Path(sys.argv[4]).read_text().splitlines():
    f=re.fullmatch(r"CROSS EXACT CERT (\([^)]*\)) (\[.*\]) lower (\[.*\])",line)
    assert f,line
    target="".join(map(str,literal_eval(f[1])));rows=literal_eval(f[2]);ls=literal_eval(f[3])
    rec[target]=rows,ls
assert len(rec)==20
cut_mins=[];rhs=[]
for target,(rr,expectedLower) in sorted(rec.items()):
    R=Counter();lo=Counter()
    for t,x in rr:
        x=F(x)
        if not isinstance(t[0],str):
            a,v,j=t;Q,margin=full(a,19,v,j);cut_mins.append(margin)
            for b,c in Q.items():R[b]+=x*c
        else:
            name,a,j,*u=t
            Q,c=mark(a,j)
            for b,z in Q.items():R[b]+=x*z
            lo[a]+=x*c
            if name=="difference":
                X,d0=mark(a,u[0]);lo[a]-=x*d0
                for b,z in X.items():R[b]-=x*z
            else:assert name=="mark"
    assert {a:c for a,c in lo.items() if c}=={a:F(c) for a,c in expectedLower}
    U={"".join(map(str,a)):c for a,c in R.items() if c and min(d(a,19))>0 and "".join(map(str,a)) not in K}
    assert U=={target:1}
    for a,c in sorted(lo.items()):
        if c:rhs.append(f"{target}\t17\t{''.join(map(str,a))}\t{c}\n")
    for a,c in sorted(R.items()):
        t="".join(map(str,a))
        if c and t!=target:rhs.append(f"{target}\t19\t{t}\t{-c}\n")
print("ALL TWENTY EXACT PHYSICAL CERTIFICATES",len(rec),"manifest sha",sha256(''.join(rhs).encode()).hexdigest(),
      "unique exhaustive mark cuts",cut.cache_info().currsize,"min position strict margin",min(cut_mins))
if "--emit-rhs" in sys.argv:print("RHS_BEGIN\n"+''.join(rhs)+"RHS_END",flush=True)
