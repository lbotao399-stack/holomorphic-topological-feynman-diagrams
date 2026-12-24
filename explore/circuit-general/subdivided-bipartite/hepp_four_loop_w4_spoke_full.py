"""Exact T=1 four-loop cone-path completed scalar by termwise SP beta reduction."""
from itertools import combinations,permutations,combinations_with_replacement
from math import prod,factorial
from collections import Counter
from fractions import Fraction as Q
from functools import lru_cache
import sympy as S

E=((0,2),(0,3),(0,4),(1,2),(2,3),(3,4),(4,1),(0,5),(5,1))
V=range(6);n=4;N=len(E);scope=tuple(range(N))
powers=tuple(1<<(6*i) for i in scope)
B=S.Matrix([[int(v==a)-int(v==b) for a,b in E] for v in V if v])
@lru_cache(None)
def small_det(matrix):
 b=[list(r) for r in matrix];sg=1;d=1
 for i in range(len(b)-1):
  j=next((j for j in range(i,len(b)) if b[j][i]),None)
  if j is None:return 0
  if i!=j:b[i],b[j]=b[j],b[i];sg=-sg
  q=b[i][i]
  for j in range(i+1,len(b)):
   for k in range(i+1,len(b)):b[j][k]=(q*b[j][k]-b[j][i]*b[i][k])//d
   b[j][i]=0
  d=q
 return sg*b[-1][-1]
def complement(T):return tuple(k for k in scope if k not in T)
def det_matrix(M):return small_det(tuple(tuple(int(a) for a in row) for row in M.tolist()))
trees={}
for T in combinations(scope,5):
 if det_matrix(B[:,T]):
  trees[T]=B[:,T].inv()
T=next(iter(trees))
Q0=B[:,T].inv()
CC=[]
for e in complement(T):
 co=[0]*N;co[e]=1
 for j,v in zip(T,-Q0*B[:,e]):co[j]=int(v)
 CC.append(co)
C=S.Matrix(CC)
def Cdet(T):return det_matrix(C[:,T])
Nf={}
for e,f in combinations(scope,2):
 p={}
 for K in combinations(complement((e,f)),3):
  w=Cdet((*K,e))*Cdet((*K,f))
  if w:p[sum(powers[i] for i in K)]=w
 Nf[e,f]=p
def mult(a,b):
 c={}
 for i,x in a.items():
  for j,y in b.items():
   k=i+j;c[k]=c.get(k,0)+x*y
 return {k:v for k,v in c.items() if v}
def app(a,b,s=1):
 for k,w in b.items():a[k]=a.get(k,0)+s*w
def haf(A):
 a,b,c,d=A
 H=mult(Nf[a,b],Nf[c,d])
 app(H,mult(Nf[a,c],Nf[b,d]))
 app(H,mult(Nf[a,d],Nf[b,c]))
 return {k:v for k,v in H.items() if v}

import odd_three_point as otp
from math import lcm
from itertools import permutations
RR=[]
for A in combinations(range(1,N),4):
 T=tuple(i for i in range(1,N) if i not in A)
 k=Cdet(A)*Cdet(T)*(-1)**sum(a>t for a in A for t in T)
 if k:
  H=haf(A)
  if H:RR.append((T,H,k))
q=Q(15,2)
PERM=tuple((p,tuple(list(combinations((0,1,2),2)).index(tuple(sorted((p[i],p[j])))) for i,j in combinations((0,1,2),2))) for p in permutations((0,1,2)))
def unpack(k):return tuple((k>>(6*i))&63 for i in scope)
@lru_cache(None)
def scalar_key(z):
 a=list(z+1 for z in unpack(z));a[0]=30-sum(a[1:])
 assert min(a)>0 and max(a)<q
 f=Q(factorial(a[7]-1)*factorial(a[8]-1),factorial(a[7]+a[8]-1))
 w=[a[7]+a[8],*a[:7]]
 assert max(w)<q
 stars=((w[0],w[4],w[7]),(w[2],w[5],w[6]))
 direct=(w[1],w[3],0)
 k=min((tuple(direct[i] for i in dp),tuple(sorted(tuple(t[i] for i in p) for t in stars))) for p,dp in PERM)
 return k,f

def point(L,chk=False):
 assert sum(L)==0
 LB=S.Matrix(L[1:]);scale=S.ilcm(*(v.q for v in LB))
 ll=[int(v*scale) for v in LB]
 Y=[{} for i in scope]
 for T,mat in trees.items():
  mask=sum(powers[e] for e in complement(T))
  for e,row in zip(T,mat.tolist()):
   u=sum(int(a)*b for a,b in zip(row,ll))
   if u:Y[e][mask]=u
 P={}
 for T,H,D in RR:
  F=H
  for e in sorted(T,key=lambda e:len(Y[e])):F=mult(F,Y[e])
  app(P,F,D)
 P={k:v for k,v in P.items() if v}
 if chk:
  t=list(map(S.Rational,(1,2,3,5,7,11,13,17,19)))
  U=(C*S.diag(*t)*C.T).det();W=S.diag(*[1/x for x in t]);Lg=(B*W*B.T).inv()
  y=W*B.T*Lg*S.Matrix(ll);cov=W*B.T*Lg*B*W/2;R=0
  for A in combinations(range(1,N),4):
   T=tuple(i for i in range(1,N) if i not in A);a,b,c,d=A
   R+=Cdet(A)*Cdet(T)*(-1)**sum(a>t for a in A for t in T)*(cov[a,b]*cov[c,d]+cov[a,c]*cov[b,d]+cov[a,d]*cov[b,c])*prod(y[i] for i in T)
  assert sum(S.Integer(v)*prod(x**p for x,p in zip(t,unpack(k))) for k,v in P.items())==4*R*U**6
 G=Counter()
 for k,v in P.items():
  CK,f=scalar_key(k);G[CK]+=v*f
 G={k:v for k,v in G.items() if v}
 print('source packed / orbits',L,len(P),len(G),flush=True)
 X=[Q(0),Q(0)]
 for (d,st),v in G.items():
  z=otp.three_terminal(st,d,q)
  for i,r in enumerate(z):X[i]+=v*r
 X=tuple(r/(4*int(scale)**4) for r in X)
 print('source completed pi^2/pi^4',L,X,flush=True)
 return X

def basis(L):
 z=(L[1],L[3],L[2]+L[4],L[5]);d=L[2]-L[4]
 return [z[i]*z[j] for i,j in combinations_with_replacement(range(4),2)]+[d*d]
from random import Random
R=Random(732)
T=[];rows=[];vals=[]
while len(T)<11:
 t=tuple(R.choice((-1,0,0,1,2)) for j in range(5))
 L=(-sum(t),*t)
 if not L[5]*(L[2]-L[4]):continue
 r=basis(L)
 if S.Matrix(rows+[r]).rank()<=len(rows):continue
 rows.append(r);T.append(L)
 u=point(L,len(T)==1)
 vals.append([x/(L[5]*(L[2]-L[4])) for x in u])
coef=S.Matrix(rows).inv()*S.Matrix(vals)
print('all-source spoke-subdivided W4 pi^2/pi^4 coefficients',list(coef[:,0]),list(coef[:,1]),flush=True)
L=(2,-1,1,0,-3,1)
assert tuple(L[5]*(L[2]-L[4])*(S.Matrix([basis(L)])*coef)[0,j] for j in range(2))==point(L,True)
