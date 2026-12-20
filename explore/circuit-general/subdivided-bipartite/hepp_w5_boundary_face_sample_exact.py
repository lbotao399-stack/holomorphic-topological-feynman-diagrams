from collections import Counter
from itertools import combinations
from math import factorial,prod
from fractions import Fraction as F
from functools import lru_cache
import sys
import sympy as S
import numpy as np
E0=[(0,1),(0,2),(0,3),(0,4),(0,5),(1,2),(2,3),(3,4),(4,5),(5,6),(6,1)]
f=int(sys.argv[1]) if len(sys.argv)>1 else 0
assert f in (0,1,3,4,5,6,7,8,9,10)
r,s=E0[f]
E=[tuple(r if v==s else v for v in edge) for i,edge in enumerate(E0) if i!=f]
ax=2-(f<2);N=10;allx=tuple(range(N));ix=tuple(e for e in allx if e!=ax)
VV=sorted({v for edge in E for v in edge});B=S.Matrix([[int(v==a)-int(v==b) for a,b in E] for v in VV[1:]])
orig=[-3,2,0,1,-2,0,1]
org=[(x+int(i==0),int(i==3)-int(i==0)) for i,x in enumerate(orig)]
org[r]=tuple(a+b for a,b in zip(org[r],org[s]))
src=S.Matrix([org[v] for v in VV[1:]])
BD=5;WB={i:1<<(BD*j) for j,i in enumerate(ix)};WB[ax]=0;HM=1<<(BD*9)
@lru_cache(None)
def dd(mat):
 a=[list(r) for r in mat];d=1;sg=1
 for j in range(len(a)-1):
  z=next((k for k in range(j,len(a)) if a[k][j]),None)
  if z is None:return 0
  if z!=j:a[j],a[z]=a[z],a[j];sg=-sg
  p=a[j][j]
  for k in range(j+1,len(a)):
   for l in range(j+1,len(a)):a[k][l]=(p*a[k][l]-a[k][j]*a[j][l])//d
   a[k][j]=0
  d=p
 return sg*a[-1][-1]
def d(M):return dd(tuple(tuple(int(a) for a in x) for x in M.tolist()))
TR=B.rref()[1];CA=[]
for i in allx:
 if i in TR:continue
 row=[0]*N;row[i]=1
 for j,x in zip(TR,-B[:,TR].inv()*B[:,i]):row[j]=int(x)
 CA.append(row)
C=S.Matrix(CA)
def cd(e):return d(C[:,e])
@lru_cache(None)
def num(a,b):
 R={}
 for p in combinations(allx,4):
  c=cd((*p,a))*cd((*p,b))
  if c:R[sum(WB[i] for i in p)]=c
 return R
Y=[{} for e in allx];U={}
for t in combinations(allx,5):
 T=B[:,t]
 if not d(T):continue
 mask=sum(WB[i] for i in allx if i not in t)
 U[mask]=1
 for i,v in zip(t,(T.inv()*src).tolist()):
  for j,a in enumerate(v):
   if a:Y[i][mask+j*HM]=int(a)
def acc(A,B,s=1):
 for k,w in B.items():A[k]=A.get(k,0)+s*w
def mul(A,B):
 out={}
 for i,x in A.items():
  for j,y in B.items():
   k=i+j;out[k]=out.get(k,0)+x*y
 return {k:v for k,v in out.items() if v}

times=list(map(S.Rational, (2,3,5,7,11,13,17,19,23,29)));times[ax]=S.Rational(1)
D=S.diag(*[1/t for t in times]);G=(B*D*B.T).inv()
V0=D*B.T*G
cov=V0*B*D/2
sig=[]
for A in combinations(ix,4):
 H=tuple(i for i in ix if i not in A)
 k=cd((ax,*A))*cd(H)*(-1)**sum(i>j for i in A for j in H)
 if k:
  a,b,c,d_0=A
  k*=cov[a,b]*cov[c,d_0]+cov[a,c]*cov[b,d_0]+cov[a,d_0]*cov[b,c]
  if k:sig.append((H,k))
for source in [src[:,0],S.Matrix((1,1,-1,2,-3)),S.Matrix((1,9,2,-1,4))]:
 y=V0*source
 v=sum(k*prod(y[e] for e in h) for h,k in sig)
 print('face',f,'direct covariance nonzero terms',len(sig),'bare grounded point',v,flush=True)
 assert (v==0)==(f in (0,1,3,4,5,8)),(f,v)

