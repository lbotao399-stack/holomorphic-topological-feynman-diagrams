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
body=Path(sys.argv[1]).read_bytes().strip()
if b"\n" not in body:body=decompress(b64decode(body))
body=body.rstrip()+b"\n"
assert sha256(body).hexdigest()=="251f94c622462786c5d5aeb40732787f49c5d88c9de2c14c2987827813b0de45"
seed=set(body.decode().split())
s="1488779283";t="1488679383";a=tuple(map(int,s))
R,margin=full(a,19,2,3)
Z={"".join(map(str,b)):c for b,c in R.items() if c}
expected={"1388779383":-13,"1389797823":1,"1488679383":-13,"1488689283":3,"1488779274":11,"1488779283":-11,"1488779373":-13}
assert Z==expected and t not in seed
assert set(expected)-{t} <= seed
print("ACTUAL VERIFIED fresh singleton",t,"source",s,"v,j",2,3,"all-cut margin",margin,"physical relation",sorted(Z.items()))

