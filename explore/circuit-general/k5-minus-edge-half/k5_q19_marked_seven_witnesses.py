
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
K=set((p+q).decode().split());assert len(K)==31714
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
L0="1178827728"
W1=("m",L0,3);W2=("m",L0,4);POS1=("p","2288838882",1,0)
recipe={
    "1289973954":[(F(1),("m","1268872458",9))],
    "1289973963":[(F(1),("m","1268872368",9))],
    "1289973972":[(F(1),("m","1268872278",9))],
    "1289988372":[(F(1),("p","2289837882",0,1)),(F(1,8),POS1),(F(1,8),W1),(-F(1,8),W2)],
    "2288838882":[(-F(1,24),POS1),(-F(1,24),W1),(F(1,24),W2)],
    "2288928828":[(-F(1),W1),(F(1),W2)],
    "2378793882":[(F(1),("p","2378838828",1,0)),(F(1,8),POS1),(F(1,8),W1),(-F(1,8),W2)],
}
H=sha256();body=[]
for target,rr in sorted(recipe.items()):
    R=Counter();A=Counter()
    for q,(kind,s,*args) in rr:
        a=tuple(map(int,s))
        if kind=="m":
            U,c=mark(a,*args);A[s]+=q*c
        else:
            U,_=full(a,19,*args)
        for y,z in U.items():R[y]+=q*z
    Z={"".join(map(str,a)):c for a,c in R.items() if c and min(d(a,19))>0 and "".join(map(str,a)) not in K}
    assert Z=={target:F(1)}
    for k,v in sorted(A.items()):
        if v:body.append(f"{target}\t17\t{k}\t{v}\n");H.update(body[-1].encode())
    S=Counter({min(d(a,19))>0:0 for a in R})
    for a,c in sorted(R.items()):
        s="".join(map(str,a))
        if c and s!=target:
            body.append(f"{target}\t19\t{s}\t{-c}\n");H.update(body[-1].encode())
            S[min(d(a,19))>0]+=1
    print("REPLAYED",target,"lower",sorted((s,v) for s,v in A.items() if v),"rhs pinned/direct",S[True],S[False])
print("exact lower-plus-upper RHS manifest SHA256",H.hexdigest(),"unique cut-tested tuples",cut.cache_info().currsize)

if '--emit-rhs' in sys.argv:print('RHS_BEGIN\n'+''.join(body)+'RHS_END',flush=True)
