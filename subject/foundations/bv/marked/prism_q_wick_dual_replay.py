from itertools import combinations,product
from collections import Counter,defaultdict
import numpy as np
E=((0,1),(0,2),(0,3),(1,2),(1,4),(2,5),(3,4),(3,5),(4,5))
m=5
U0=[i for i in range(9) if i!=m]
basis=[]
for i,j in E:
 b=np.zeros(5,dtype=np.int64)
 if i<5:b[i]=1
 if j<5:b[j]=-1
 basis.append(b)
forest=[]
for S in combinations(range(9),4):
 cs=[set([i]) for i in range(6)]
 lab=list(range(6))
 for ee in S:
  i,j=E[ee];a,b=lab[i],lab[j]
  if a==b:break
  cs[a]|=cs[b]
  for v in cs[b]:lab[v]=a
  cs[b].clear()
 else:
  cc=[H for H in cs if H and 5 not in H]
  assert len(cc)==1
  cut=np.array([int(i in cc[0]) for i in range(5)])
  vals=[int(b@cut) for b in basis]
  mon=sum(8**i for i in range(9) if i not in S)
  forest.append((vals,mon))
pol={}
for i in range(9):
 for j in range(i,9):
  po={u:v[i]*v[j] for v,u in forest if v[i]*v[j]}
  fact=8**i+(8**j if j!=i else 0)
  pol[i,j]={u-fact:c for u,c in po.items()}
terms=Counter()
for Du in combinations(U0,4):
 Db=tuple(e for e in U0 if e not in Du)
 A=np.zeros((10,10),dtype=np.int64);row=0
 for e,b in enumerate(basis):
  if e==m:
   A[row,::2]=b;A[row+1,1::2]=b;row+=2
  elif e in Du:
   A[row,1::2]=b;row+=1
  else:
   A[row,::2]=b;row+=1
 s=round(np.linalg.det(A))
 if not s:continue
 for H_A in combinations(Du,2):
  p0=[tuple(sorted((1,e))) if e in H_A else tuple(sorted((8,e))) for e in Du]
  a,b,c,d=Db
  for p1 in [((a,b),(c,d)),((a,c),(b,d)),((a,d),(b,c))]:
   term=tuple(sorted(p0+list(p1)))
   terms[term]+=s
terms={T:c for T,c in terms.items() if c and all(pol[k] for k in T)}
print("FORESTS",len(forest),"TERMS",len(terms),"POL distinct",len(set(k for T in terms for k in T)))

from functools import lru_cache
def pack(po):
    it=sorted(po.items())
    return np.array([a for a,b in it],dtype=np.int64),np.array([b for a,b in it],dtype=np.int64)
def mul(A,B):
    x,a=A;y,b=B
    rows=len(x)*len(y)
    if rows>7_000_000:
      blocks=[]
      for k in range(0,len(x),max(1,2_000_000//len(y))):
       n=max(1,2_000_000//len(y))
       blocks.append(mul((x[k:k+n],a[k:k+n]),B))
      return combine(blocks)
    return compress(np.add.outer(x,y).reshape(-1),np.multiply.outer(a,b).reshape(-1))
def compress(x,a):
    s=np.argsort(x); x=x[s];a=a[s]
    k=np.r_[0,np.where(x[1:]!=x[:-1])[0]+1]
    v=np.add.reduceat(a,k);nz=v!=0
    return x[k][nz],v[nz].astype(np.int64)
def combine(L):
    if len(L)==1:return L[0]
    return compress(np.concatenate([x for x,a in L]),np.concatenate([a for x,a in L]))
@lru_cache(maxsize=150)
def prefix(T):
    if len(T)==1:return pack(pol[T[0]])
    return mul(prefix(T[:-1]),prefix(T[-1:]))
parts=[]
for n,(T,c) in enumerate(sorted(terms.items())):
 T=tuple(sorted(T,key=lambda j:(len(pol[j]),j)))
 x,a=prefix(T)
 shift=sum(8**i+(8**j if i!=j else 0) for i,j in T)
 parts.append((x+shift,a*c))
 if len(parts)>=8:parts=[combine(parts)]
 if n%20==0:print("COLLECT",n,len(x),len(parts[0][0]),prefix.cache_info(),flush=True)
x,a=combine(parts)
print("FINAL",len(x),int(sum(abs(a))),np.max(abs(a)),flush=True)
K=np.stack([(x//8**i)%8 for i in range(9)],axis=1)
assert np.all(K.sum(axis=1)==30)
print("exponent ranges",K.min(axis=0),K.max(axis=0),flush=True)
print("pole top/bottom minmax",[(int(K[:,indices].sum(axis=1).min()),int(K[:,indices].sum(axis=1).max())) for indices in ((0,1,3),(6,7,8))],flush=True)

from heapq import heapify,heappop,heappush
U=[]
for S in combinations(range(9),5):
 A=np.array([basis[i] for i in S])
 if round(np.linalg.det(A))!=0:U.append(sum(8**i for i in range(9) if i not in S))
lead=max(U);ld=[(lead//8**i)%8 for i in range(9)]
def divide(N):
 rem=N.copy();Q={}; heap=[-k for k in rem];heapify(heap)
 qstep=0
 while heap:
    k=-heappop(heap)
    y=rem.get(k,0)
    if not y:continue
    if any(k//8**i%8<ld[i] for i in range(9)):
       return None,qstep,k,y
    d=k-lead
    Q[d]=y
    for f in U:
       j=d+f;r=rem.get(j)
       if r is None:heappush(heap,-j);r=0
       rem[j]=r-y
    qstep+=1
 return Q,qstep,0,0
N={int(k):int(v) for k,v in zip(x,a)}

for n in range(1,4):
 D,steps,off,val=divide(N)
 assert D is not None
 print("DIV",n,steps,flush=True)
 N=D
K=np.stack([(np.array(list(N))//8**i)%8 for i in range(9)],axis=1)
a=np.array(list(N.values()))
assert np.all(K.sum(axis=1)==18)
print("DIVRANGES",K.min(axis=0),K.max(axis=0),len(K),flush=True)

import hashlib,json
def digest(data):
 return hashlib.sha256(json.dumps(data,separators=(",",":")).encode()).hexdigest()
polyrows=[[list(map(int,row)),int(v)] for row,v in sorted(zip(map(tuple,K),a))]
print("REDUCED_DIGEST",digest(polyrows),flush=True)
import sys,time
import os
from pathlib import Path
repo_cores=Path(__file__).resolve().parents[4] / "explore" / "circuit-general" / "cores"
sys.path.insert(0,os.environ.get("HT_CORE_DIR",str(repo_cores)))
import odd_three_point as solver
import cores,gutil
from itertools import permutations
from fractions import Fraction as R
from math import prod
oo=(0,1,3,6,7,8,2,4,5)
KK=K[:,oo]
pairs=list(combinations(range(3),2))
nn=[]
for p in permutations(range(3)):
   rm=tuple(pairs.index(tuple(sorted((p[i],p[j])))) for i,j in pairs)
   for fl in (False,True):
      rr=tuple(p)+tuple(3+i for i in p)
      if fl:rr=rr[3:]+rr[:3]
      nn.append(rr+tuple(6+i for i in rm))
weights=8**np.arange(9)
canon=np.min(np.stack([KK[:,idx]@weights for idx in nn]),axis=0)
c,aa=compress(canon,a)
orbitrows=[[list(int(key//(8**i)%8) for i in range(9)),int(v)] for key,v in zip(c,aa)]
print("ORBIT_DIGEST",digest(orbitrows),flush=True)
print("ORBITS",len(c),"coeff total",int(aa.sum()),flush=True)
q=R(9,2); out=[R(0),R(0)]
start=time.time()
for n,(key,v) in enumerate(zip(c,aa)):
   powers=tuple(int(key//(8**i)%8) for i in range(9))
   assert gutil.convergent(cores.PRISM,powers,q),("nonconvergent monomial",n,powers)
   y=solver.integrate("prism",powers,q)
   for j in range(2):out[j]+=int(v)*y[j]
   if n%500==0:print("SOLVER",n,float(out[0]),float(out[1]),round(time.time()-start,1),flush=True)
print("FINAL Q", [-v for v in out],flush=True)
print("FLOAT Q", -float(out[0])-np.pi**2*float(out[1]),flush=True)

assert tuple(-v for v in out)==(R(-58,63),R(17,180))
# Independent aggregation order: turn each orbit into its terminal side-density
# monomials, collect those rational coefficients first, integrate only once.
from collections import Counter
terminal=Counter()
for powers,v in orbitrows:
    stars=(tuple(powers[:3]),tuple(powers[3:6]))
    direct=tuple(powers[6:])
    pol={(int(-2*direct[1]),int(-2*direct[2]),0):
             R(v)*prod(solver.gamma(a)[0] for a in direct)}
    for st in stars:pol=solver._multiply(pol,solver._unit_star(st,q))
    terminal.update(pol)
terminal={m:v for m,v in terminal.items() if v}
sw=[R(0),R(0)]
for (i,j,k),v in terminal.items():
    for ch,w in enumerate(solver._with_measure(i,j,k,q)):sw[ch]+=v*w
assert sw==out
termrows=[[list(k),[v.numerator,v.denominator]] for k,v in sorted(terminal.items())]
print("TERMINAL_DIGEST",digest(termrows),"monomials",len(termrows),"channels",sw,flush=True)
