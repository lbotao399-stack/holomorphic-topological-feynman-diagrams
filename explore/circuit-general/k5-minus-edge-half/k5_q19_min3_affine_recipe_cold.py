#!/usr/bin/env python3
"""Cold min3 affine-recipe replay, using plain independent Laurent integration."""
from collections import Counter
from fractions import Fraction as F
from hashlib import sha256
from itertools import combinations,permutations
from pathlib import Path
from time import monotonic
from zlib import compress, decompress
from base64 import b64decode,b64encode
from functools import lru_cache
import sys
import numpy as np
from k5_q15_geometry import E,INC,POS,converges,orbit
from odd_three_point import _position_integral
from math import prod
from halfq import gamma
from functools import lru_cache
from itertools import permutations
from odd_three_point import _position_integral, _with_measure
from collections import Counter
from time import monotonic
G=tuple(gamma(F(i,2))[0] if i else F(1) for i in range(39))
P19={e:i for i,e in enumerate(E)}
def weight(B,i,j):return B[P19[tuple(sorted((i,j)))]]
@lru_cache(None)
def bessel2(S):
 t=sum(S);V=tuple(t-x-19 for x in S);assert all(v%2 for v in V)
 K=tuple((abs(v)-1)//2 for v in V);H=tuple(-(v+1)//2 for v in V)
 return K,H,F(1)/G[38-t]
def entry(S,T,f):
 O=[];X=-T[1];Y=-T[2]
 p=f*prod(G[t] for t in T)
 for Z in S:
  K,H,g=bessel2(Z);O.append(K);X+=H[1];Y+=H[0];p*=g
 O=tuple(sorted(O));K=O,X,Y
 return (prod(prod(v+1 for v in z) for z in O),K),p,S,T
def candidate(a):
 if not converges(a,19):raise ArithmeticError(a)
 B=tuple(19-2*x for x in a);d=tuple(sum(a[k] for k in S)-19 for S in INC)
 f=tuple(prod(G[B[k]] for k in I)/prod(G[2*d[v]] for v in range(5) if v!=u) if all(d[v]>0 for v in range(5) if v!=u) else None for u,I in enumerate(INC))
 best=None
 if min(d)>0:
  for k,(i,j) in enumerate(E):
   if a[k]!=d[i]+d[j]:continue
   for u in range(5):
    if u in (i,j):continue
    rem=tuple(v for v in range(5) if v not in (i,j,u))
    for v,w in (rem,rem[::-1]):
     L=((weight(B,i,v),weight(B,i,w),19-2*d[j]),(weight(B,j,v),weight(B,j,w),19-2*d[i]),(2*d[v],2*d[w],2*a[k]))
     H=(weight(B,v,w),0,0)
     Z=entry(L,H,f[u])
     if best is None or Z<best:best=Z
 elif min(d)==0:
  g=prod(G[x] for x in B)
  for w in range(5):
   if d[w]!=0:continue
   for c in range(5):
    if c==w:continue
    T=tuple(v for v in range(5) if v not in (w,c))
    if any(d[v]<=0 for v in T):continue
    for p in permutations(T):
     L=(tuple(2*d[v] for v in p),tuple(weight(B,v,w) for v in p))
     H=tuple(weight(B,i,j) for i,j in combinations(p,2))
     fac=g/prod(G[x] for x in sum(L,())+H)
     Z=entry(L,H,fac)
     if best is None or Z<best:best=Z
 assert best is not None
 return best

N=111444;U=5700
if len(sys.argv)>=3 and not sys.argv[1].startswith("--"):
 raw=Path(sys.argv[1]).read_bytes();res=Path(sys.argv[2]).read_bytes()
else:
 z=sys.stdin.buffer.read(N+U);assert len(z)==N+U
 raw=decompress(b64decode(z[:N],validate=True));res=decompress(b64decode(z[N:],validate=True))
assert sha256(raw).hexdigest()=="75828659c106e049d287a4bedcc84ae2c8d15e2dce8a1962d627eaadf975c364"
assert sha256(res).hexdigest()=="23c218e91b5e489e4194b5e6875810d8d71f6dc1814145669ee8f297fa2c6b44"
C5={'2299929924','2299929933','2299939932'}
target=set(res.decode().splitlines())-C5
assert len(target)==1455
R=[tuple(l.split('\t')) for l in raw.decode().splitlines()]
ix={a:i for i,(a,c,m) in enumerate(R)}
assert len(R)==len(ix)==10089 and target<=ix.keys()
n=19
def lab(a):return ''.join(map(str,a))
def unpack(a):return tuple(map(int,a))
def deficits(a):return tuple(sum(a[k] for k in I)-n for I in INC)
def move(a,r,u):
 b=list(a);b[r]-=1;b[u]+=1;return tuple(b)
RAW=set()
def full(source,v,j):
 a=unpack(source)
 assert converges(a,n) and orbit(a)==a and 0<=v<5 and 0<=j<5 and v!=j
 K=tuple(k for k in range(5) if k not in (v,j));f=POS[tuple(sorted((v,j)))]
 D=-3*n+4*a[f]+2*sum(a[POS[tuple(sorted((v,k)))]] for k in K)
 Q=Counter({source:D});RAW.add(a)
 for k in K:
  r=POS[tuple(sorted((v,k)))];s=POS[tuple(sorted((j,k)))]
  for u,c in ((f,-1),(s,1)):
   b=move(a,r,u);RAW.add(b)
   Q[lab(orbit(b))]+=c*(n-2*a[u]-2)
 return {b:d for b,d in Q.items() if d}
def direct_kind(a):
 d=deficits(a)
 if min(d)==0:return 0
 if min(d)>0 and any(a[k]==d[v]+d[w] for k,(v,w) in enumerate(E)):return 1
 return -1
keep=set(target);Q={};base=set()
for i,(a,c,m) in reversed(list(enumerate(R))):
 if a not in keep:continue
 a0=unpack(m)
 D=full(lab(a0[:-2]),a0[-2],a0[-1]);c=int(c)
 assert D.pop(a)==c!=0
 Q[a]=(c,D)
 for b,j in D.items():
  if b in ix:
   assert ix[b]<i
   keep.add(b)
  else:
   assert direct_kind(unpack(b))>=0
   base.add(b)
assert set(Q)==keep
print("RECIPE",len(target),len(keep),len(base),sum(direct_kind(unpack(b))==0 for b in base),flush=True)
Cu=np.zeros((10,1022),dtype=np.int16);cyc=np.zeros(1022,dtype=np.int16)
for z in range(1,1023):
 U=list(range(5));rank=size=0
 def find(x):
  while U[x]!=x:x=U[x]
  return x
 for d,(i,j) in enumerate(E):
  if z>>d&1:
   size+=1;Cu[d,z-1]=2;i,j=find(i),find(j)
   if i!=j:U[i]=j;rank+=1
 cyc[z-1]=size-rank
RR=sorted(RAW)
margin=min(int((np.array(RR[k:k+256],dtype=np.int16)@Cu-n*cyc).min()) for k in range(0,len(RR),256))
assert margin>0
print("CUTS",len(RR),margin,flush=True)
start=monotonic();Y={};q=F(19,2)
for i,b in enumerate(sorted(base)):
 a=unpack(b)
 K,f,S,T=candidate(a)
 g=f*prod(G[38-sum(B)] for B in S)/prod(G[x] for x in T)
 S=tuple(tuple(F(x,2) for x in B) for B in S);T=tuple(F(x,2) for x in T)
 Y[b]=tuple(g*y for y in _position_integral(S,T,q))
 if i%2000==0:print("BASE",i,len(base),monotonic()-start,flush=True)
for a,c,m in R:
 if a not in Q:continue
 c,D=Q[a]
 Y[a]=tuple(-sum((x*Y[b][i] for b,x in D.items()),F(0))/c for i in (0,1))
out=''.join(f"{a}\t{Y[a][0]}\t{Y[a][1]}\n" for a in sorted(target))
H=sha256(out.encode()).hexdigest()
assert H=="ad8ce670798b3d2221e2e5ff721726376afec2ddbcdc3067f9aabe6229d0e987"
print("MIN3_PROPAGATED",len(target),H,monotonic()-start,flush=True)
if "--emit" in sys.argv:
 d=b64encode(compress(out.encode(),9)).decode()
 for i in range(0,len(d),16000):print("SEG",i//16000,d[i:i+16000],flush=True)

