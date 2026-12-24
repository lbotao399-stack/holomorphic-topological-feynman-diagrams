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
    return np.array([a for a,b in it],dtype=np.int32),np.array([b for a,b in it],dtype=np.int32)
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
    return x[k][nz],v[nz].astype(np.int32)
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

from numpy.polynomial.hermite import hermgauss
nodes,weights=hermgauss(3)
I=np.array(list(product(range(3),repeat=5)))
U=nodes[I];Wt=np.prod(weights[I],axis=1)/np.pi**2.5
B=np.array(basis)
rng=np.random.default_rng(2026)
for kk in range(10):
 ss=np.exp(rng.uniform(-1.1,1.1,size=9)); ss[m]=1
 L=(B.T*ss)@B
 P=np.linalg.inv(L)
 tt=1/ss
 detD=np.linalg.det(L)/np.prod(ss)
 f=a.astype(float)@np.exp(K@np.log(tt))
 predicted=16*f/detD**6
 Yu=U@np.linalg.cholesky(P).T
 Ue=Yu@B.T
 def gaussian(t):
    ZV=B@P@(B[1]+t*B[8])
    M=np.zeros((len(U),10,10))
    k=0
    for e,b in enumerate(B):
        if e==m:
            M[:,k,::2]=b;M[:,k+1,1::2]=b;k+=2
        else:
            M[:,k,::2]=Ue[:,e,None]*b;M[:,k,1::2]=-2*ZV[e]*b;k+=1
    return Wt@np.linalg.det(M)
 g0=gaussian(0);g1=(gaussian(1)+gaussian(-1))/2-g0;g2=(gaussian(2)+gaussian(-2))/2-g0
 independent=(16*g1-g2)/3
 err=abs(predicted-independent)
 print("WICKCHECK",kk,predicted,independent,err,flush=True)
 assert err<2e-9
