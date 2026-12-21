
from fractions import Fraction as F
from itertools import combinations
from functools import lru_cache
from math import factorial,comb,prod
from htk.graph import Graph
E=[(0,1),(1,2),(2,3),(0,4),(5,6),(6,7),(1,5),(3,5),(0,6),(2,6),(1,7),(4,7),(3,4)]
Aflag=[int(0 in e or 7 in e) for e in E[:-1]]
C=Graph(8,E).cycle_matrix();n=len(C)
CC=list(zip(*C))
def det(A):
 A=[list(r) for r in A];sg=1;v=1;n=len(A)
 for j in range(n-1):
  k=next((i for i in range(j,n) if A[i][j]),None)
  if k is None:return 0
  if k!=j: A[j],A[k]=A[k],A[j];sg=-sg
  d=A[j][j]
  for i in range(j+1,n):
   for l in range(j+1,n):
    z=A[i][l]*d-A[i][j]*A[j][l]
    assert z%v==0;A[i][l]=z//v
  v=d
 return sg*A[-1][-1]
def plus(A,B):
 out=[0]*max(len(A),len(B))
 for i,x in enumerate(A):out[i]+=x
 for i,x in enumerate(B):out[i]+=x
 return out
def mul(A,B):
 out=[0]*(len(A)+len(B)-1)
 for i,x in enumerate(A):
  for j,y in enumerate(B):out[i+j]+=x*y
 return out
def fac(A,a):return [a*x for x in A]
def pm(A,B):
 out=[[] for i in range(len(A)+len(B)-1)]
 for i,x in enumerate(A):
  for j,y in enumerate(B):out[i+j]=plus(out[i+j],mul(x,y))
 return out

import sympy as S
from collections import defaultdict
x=S.symbols('s')
P=lambda a:S.Poly(a,x,domain=S.ZZ)
zero=P(0);dz=(zero,zero,zero)
def dp(A,B):return tuple(a+b for a,b in zip(A,B))
def dm(A,B):return A[0]*B[0],A[0]*B[1]+A[1]*B[0],A[0]*B[2]+A[2]*B[0]
def df(A,a):return tuple(x*a for x in A)
def coin(d,a,b):
 z=P(x**d)
 return z,z if a else zero,z if b else zero
f1=E.index((0,1));f2=E.index((0,4))
D=[[dz for f in E] for e in E]
for I in combinations(range(12),5):
 d=sum(Aflag[i] for i in I); z=coin(d,f1 in I,f2 in I)
 w=[(-1)**j*det([[r[i] for i in I] for k,r in enumerate(C) if k!=j]) for j in range(n)]
 q=[sum(x*y for x,y in zip(w,c)) for c in CC]
 for e,v in enumerate(q):
  if v:
   for f,y in enumerate(q):
    if y:D[e][f]=dp(D[e][f],df(z,v*y))
U=dz;K=D[-1][-1]
for I in combinations(range(12),6):
 if det([[r[i] for i in I] for r in C]):
  U=dp(U,coin(sum(Aflag[i] for i in I),f1 in I,f2 in I))
R={(0,4),(1,5),(3,5),(0,6),(2,6),(1,7)}
gg=[int(e in R)*1000 if e!=(3,4) else 1 for e in E]
adj=[{sum(e)-i for e in E if i in e} for i in range(8)]
orbit={}
def perms(L):
 i=len(L)
 if i==8:
  mp=[]; ss=[]
  for v,w in E:
   a,b=L[v],L[w];mp.append(E.index((min(a,b),max(a,b))));ss.append(1 if a<b else -1)
  chi=(-1)**sum(a>b for i,a in enumerate(mp) for b in mp[i+1:])
  g=[0]*13
  for j,e in enumerate(mp):g[e]=ss[j]*gg[j]
  lam=[0]*8
  for e,z in zip(E,g):lam[e[0]]+=z;lam[e[1]]-=z
  key=min(tuple(lam),tuple(-z for z in lam))
  w,h=orbit.get(key,(0,g));orbit[key]=(w+chi,h)
  return
 for j in range(8):
  if j not in L and len(adj[i])==len(adj[j]) and all((k in adj[i])==(w in adj[j]) for k,w in enumerate(L)):perms(L+[j])
perms([])
H0=[]
V=[r[-1] for r in D]
TT=[coin(i,j==f1,j==f2) for j,i in enumerate(Aflag)]
for w,g in orbit.values():
 Y=[]
 for i in range(13):
  a=df(U,g[i])
  for j in range(12):
   if g[j]:a=dp(a,df(dm(D[i][j],TT[j]),-g[j]))
  Y.append(a)
 H0.append((w,[[Y[i],df(dm(Y[-1],V[i]),-1)] for i in range(12)]))
KK=[[[D[i][j],df(dm(V[i],V[j]),-1)] for j in range(12)] for i in range(12)]
def pm(A,B):
 out=[dz for i in range(len(A)+len(B)-1)]
 for i,a in enumerate(A):
  for j,b in enumerate(B):out[i+j]=dp(out[i+j],dm(a,b))
 return out
@lru_cache(None)
def haf(I):
 if not I:return [(P(1),zero,zero)]
 a,*J=I;out=[dz for _ in range(len(I)//2+1)]
 for i,b in enumerate(J):
  Q=pm(KK[a][b],haf(tuple(J[:i]+J[i+1:])))
  out=[dp(a,b) for a,b in zip(out,Q)]
 return out
Z=[dz for _ in range(10)]
for I in combinations(range(12),6):
 J=tuple(j for j in range(12) if j not in I)
 a=det([[r[i] for i in I] for r in C]);b=det([[r[i] for i in J] for r in C])
 if not a*b:continue
 sign=(-1)**sum(i>j for i in I for j in J)*a*b
 for w,H in H0:
  z=haf(I)
  for j in J:z=pm(z,H[j])
  Z=[dp(a,df(b,sign*w)) for a,b in zip(Z,z)]
out=[S.Poly(0,x,domain=S.QQ) for i in range(3)]
for j in range(1,6):
 B=S.factorial(j-1)/S.prod(S.Rational(3,2)+i for i in range(j))
 A=Z[j]
 for _ in range(5-j):A=dm(A,K)
 for i,k in enumerate(A):out[i]+=S.Poly(B*x**5*k.as_expr(),x,domain=S.QQ)
pref=F(1,8*16*1000**6*108**10*18*144**5)
ret=[]
for T in out:
 assert all(31<=q[0]<=55 for q,w in T.terms())
 A=sum(abs(F(v))*F(factorial(k-31)*factorial(55-k),factorial(25)) for (k,),v in T.terms())
 ret.append(pref*A)
F0=F(238574617830087433,977738065920000000000000)
assert ret[0]==F0
D1=8*ret[1]+4*ret[2]
print('gradient abs norms over sqrt3',ret)
print('D1/F0',float(D1/F0),'classes',float(ret[1]/F0),float(ret[2]/F0))

Babs=F(62636198734263056209783916918007787006081,4527141061918611831107212800000000000000000)
assert D1==76*F0
h=F(1,14000)
lower=F0/(1+h)**88-(76*h*F0+Babs*((1+h)**76-1-76*h))/(1-h)**88
assert lower>F(15,100)*F0
assert (2*h)**10*lower*F(17,10)>F(22,10**47)
print('wider positive box radius',h,'relative density lower',float(lower/F0))

