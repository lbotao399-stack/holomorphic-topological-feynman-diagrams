"""Exact T=1 four-loop cone-path completed scalar by termwise SP beta reduction."""
from itertools import combinations
from math import prod,factorial
from collections import Counter
from fractions import Fraction as Q
from functools import lru_cache
import sympy as S

E=((0,1),(0,2),(1,2),(3,4),(3,5),(4,5),(0,3),(1,4),(2,5))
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
 stars=(tuple(a[:3]),tuple(a[3:6]));direct=tuple(a[6:])
 return min((tuple(direct[i] for i in dp),tuple(sorted(tuple(s[i] for i in p) for s in stars))) for p,dp in PERM)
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
 for k,v in P.items():G[scalar_key(k)]+=v
 G={k:v for k,v in G.items() if v}
 print('source packed / orbits',L,len(P),len(G),flush=True)
 X=[Q(0),Q(0)]
 for (d,st),v in G.items():
  z=otp._position_integral(st,d,q)
  for i,r in enumerate(z):X[i]+=v*r
 X=tuple(r/(4*int(scale)**4) for r in X)
 print('source completed pi^2/pi^4',L,X,flush=True)
 return X
p0,p1,r0,r1,r2=S.symbols('p0 p1 r0 r1 r2')
pra=S.Matrix((p0,p1,-p0-p1));r=S.Matrix((r0,r1,r2));one=S.ones(3,1)
def pw(a,n):return a.applyfunc(lambda x:x**n)
def mul(a,b):return a.multiply_elementwise(b)
def det(a,b,c):return S.expand(S.Matrix.hstack(a,b,c).det())
BB=[det(one,pra,mul(pw(pra,2),r)),det(one,pra,pw(r,3)),det(one,r,pw(pra,3)),det(one,r,mul(pra,pw(r,2))),det(one,pw(r,2),mul(pra,r))]
def basis(L):
 p=[L[i]+L[i+3] for i in range(3)]
 q0=[L[i]-L[i+3] for i in range(3)]
 return [f.subs({p0:p[0],p1:p[1],r0:q0[0],r1:q0[1],r2:q0[2]},simultaneous=True) for f in BB]
T=[(-1,0,0,0,0,1),(-2,0,0,1,0,1),(-2,0,1,0,0,1),(-2,0,1,0,1,0),(-1,-1,0,0,1,1)]
R=S.Matrix([basis(L) for L in T]);assert R.det()
coeff=R.inv()*S.Matrix([point(L,i==0) for i,L in enumerate(T)])
expected=S.Matrix([[S.Rational(a,2520),S.Rational(b,40320)] for a,b in zip((113,-36,-36,44,83),(-192,55,55,-73,-119))])
assert coeff==expected
print('all source coefficients',coeff,flush=True)
L=(2,-1,1,0,-3,1)
assert tuple((S.Matrix([basis(L)])*coeff)[0,j] for j in range(2))==point(L,True)
