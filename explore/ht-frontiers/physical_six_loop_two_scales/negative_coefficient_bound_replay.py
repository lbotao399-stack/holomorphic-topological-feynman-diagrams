
from fractions import Fraction as F
from itertools import combinations
from functools import lru_cache
from math import factorial,comb,prod
from htk.graph import Graph
E=[(0,1),(1,2),(2,3),(0,4),(5,6),(6,7),(1,5),(3,5),(0,6),(2,6),(1,7),(4,7),(3,4)]
Aflag=[int(0 in e or 7 in e) for e in E[:-1]]
AA=iter([816,5440,16,17,6256,272]); BB=iter([56,20,28,1,2,4]); W=[next(AA) if a else next(BB) for a in Aflag]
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
D=[[[0]*6 for f in E] for e in E]
for I in combinations(range(12),5):
 d=sum(Aflag[i] for i in I); wprod=prod(W[i] for i in I)
 w=[(-1)**j*det([[r[i] for i in I] for k,r in enumerate(C) if k!=j]) for j in range(n)]
 q=[abs(sum(x*y for x,y in zip(w,c))) for c in CC]
 for e,x in enumerate(q):
  if x:
   for f,y in enumerate(q):
    if y:D[e][f][d]+=x*y*wprod
R={(0,4),(1,5),(3,5),(0,6),(2,6),(1,7)}
g=[1000 if e!=(3,4) else 1 for e in E]
U=[0,0,8704*574291101,8704*213058914372,8704*3567064552880]; K=[0,0,2176*871415841,2176*52164422548]
V=[r[-1] for r in D]
Y=[]
for i in range(13):
 a=fac(U,g[i])
 for j in range(12):
  if g[j]:a=plus(a,[0]*Aflag[j]+fac(D[i][j],g[j]*W[j]))
 Y.append(a)
H=[[Y[i],mul(Y[-1],V[i])] for i in range(12)]
@lru_cache(None)
def haf(I):
 if not I:return [[1]]
 i,*R=I
 out=[[] for k in range(len(I)//2+1)]
 for j,r in enumerate(R):
  w=pm([D[i][r],mul(V[i],V[r])],haf(tuple(R[:j]+R[j+1:])))
  out=[plus(a,b) for a,b in zip(out,w)]
 return out
Z=[[] for _ in range(10)]
tuples=0
for I in combinations(range(12),6):
 J=tuple(i for i in range(12) if i not in I)
 if det([[r[i] for i in I] for r in C])*det([[r[i] for i in J] for r in C])==0:continue
 tuples+=1
 w=haf(I)
 for j in J:w=pm(w,H[j])
 Z=[plus(a,b) for a,b in zip(Z,w)]
P=[]
for j in range(1,6):
 B=F(factorial(j-1))/prod(F(3,2)+k for k in range(j))
 w=Z[j]
 for _ in range(5-j):w=mul(w,K)
 P=plus(P,[F(0)]*5+fac(w,B))

from math import isqrt
H=[F(0)]*25
for k in range(25):
 for j in range(25-k):H[k+j]+=P[k+31]*comb(24-k,j)*(-1)**j
H=[v/(k+1) for k,v in enumerate(H)]
def integ(x):
 r=F(0)
 for v in reversed(H):r=r*x+v
 return r*x
def qq(t):return 8704*(3567064552880*t*t+213058914372*t*(1-t)+574291101*(1-t)**2)
def ll(t):return 2176*(52164422548*t+871415841*(1-t))
def upper(q,l):
 sc=10**30
 rt=isqrt((q.numerator*sc**2)//q.denominator)
 return F(sc,rt)/q**10/l**5
hi=F(0); Nbin=1024
for i in range(Nbin):
 a,b=F(i,Nbin)**2,F(i+1,Nbin)**2
 w=integ(b)-integ(a);assert w>0
 hi+=w*upper(qq(a),ll(a))
hi*=F(272**6*4**6,8*10**18)
N=F(148,10**17)
print('majorant upper',float(hi),'ratio bound',float(hi/N),'sufficient radius',float(N/(400*hi)))
assert hi<F(328,10**9)

