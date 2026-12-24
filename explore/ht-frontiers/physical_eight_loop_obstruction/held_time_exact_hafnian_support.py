from itertools import combinations
from functools import lru_cache
import sympy as S
from htk.graph import Graph
E=sorted({(0,1),(1,2),(2,3),(3,4),(0,4),(5,6),(6,7),(1,5),(3,5),(0,6),(2,6),(1,7),(4,7),(0,8),(8,9),(1,9),(5,8),(4,9)}-{(0,1),(3,4)})+[(3,4)]
A={0,1,2,3,8,9}
I=[e for e,(u,v) in enumerate(E) if (u in A)==(v in A)]
J=[e for e in range(len(E)) if e not in I]
B=S.Matrix(Graph(10,E).incidence()); C=S.Matrix(Graph(10,E).cycle_matrix())
assert len(I)==8
D=1000
M0=C*S.diag(*[D if e in I or e==16 else 1 for e in range(17)])*C.T
Ci=C[:,I]

from itertools import product
from math import comb
import sys
P=int(sys.argv[1]) if len(sys.argv)>1 else 1000003
e=E.index((8,9))
assert e in I and e not in [E.index(t) for t in ((0,8),(1,2),(2,3),(5,6))]
deltaM=D*C[:,e]*C[:,e].T
class J:
 __slots__=('a','b','c')
 def __init__(self,a,b=0,c=0):self.a=int(a)%P;self.b=int(b)%P;self.c=int(c)%P
 def __add__(x,y):
  if not isinstance(y,J):y=J(y)
  return J(x.a+y.a,x.b+y.b,x.c+y.c)
 __radd__=__add__
 def __neg__(x):return J(-x.a,-x.b,-x.c)
 def __sub__(x,y):return x+-y
 def __rsub__(x,y):return -x+y
 def __mul__(x,y):
  if not isinstance(y,J):y=J(y)
  return J(x.a*y.a,x.a*y.b+x.b*y.a,x.a*y.c+x.b*y.b+x.c*y.a)
 __rmul__=__mul__
 def __pow__(x,k):
  k=int(k)
  if not k:return J(1)
  v=k*pow(x.a,k-1,P)
  d=0 if k==1 else (k*(k-1)//2)*pow(x.a,k-2,P)
  return J(pow(x.a,k,P),v*x.b,v*x.c+d*x.b*x.b)
 def __bool__(x):return bool(x.a or x.b or x.c)
def rat(x):
 x=S.Rational(x);return int(x.p)*pow(int(x.q),-1,P)%P
A3=[E.index((0,8)),E.index((1,2)),E.index((2,3)),E.index((5,6))]
bits=list(product(range(2),repeat=4))
def adjcube(Mc):
 vals={}
 for b in bits:
  M=Mc-sum((D*C[:,e]*C[:,e].T for e,t in zip(A3,b) if not t),S.zeros(8))
  vals[b]=Ci.T*(M.inv()*M.det())*Ci
 return {b:sum(((-1)**sum(x-y for x,y in zip(b,k))*v for k,v in vals.items() if all(y<=x for x,y in zip(b,k))),S.zeros(8)) for b in bits}
def forms(M0):
 def calc(z,w):
  M=M0-D*(C[:,A3[0]]*C[:,A3[0]].T+C[:,A3[1]]*C[:,A3[1]].T)+(z-1)*D*C[:,A3[2]]*C[:,A3[2]].T+(w-1)*D*C[:,A3[3]]*C[:,A3[3]].T
  Q=D*C[:,A3[0]]*C[:,A3[0]].T;R=D*C[:,A3[1]]*C[:,A3[1]].T
  a=M.det(); b=(M+Q).det()-a; c=(M+R).det()-a
  d=(M+Q+R).det()-a-b-c
  L=D*a*(C[:,A3[0]].T*M.inv()*C[:,A3[1]])[0]
  assert b*c-a*d==L**2
  return (a,b,c,d,L)
 A=calc(0,0); Z=tuple(b-a for a,b in zip(A,calc(1,0))); W=tuple(b-a for a,b in zip(A,calc(0,1)))
 ZW=tuple(d-a-b-c for a,b,c,d in zip(A,Z,W,calc(1,1)))
 return A,Z,W,ZW
forms0,forms1=forms(M0),forms(M0+deltaM)
from collections import defaultdict
D0,D1=adjcube(M0),adjcube(M0+deltaM)
for t in range(5):
 F={k:(D0[k]+t*(D1[k]-D0[k])).tolist() for k in bits}
 @lru_cache(None)
 def haf(I):
  if not I:return {(0,0,0,0):1}
  i,*RR=I;O=defaultdict(int)
  for j,k in enumerate(RR):
   R=haf(tuple(RR[:j]+RR[j+1:]))
   for a in bits:
    x=int(F[a][i][k])
    if x:
     for b,y in R.items(): O[tuple(v+z for v,z in zip(a,b))]+=x*y
  return {a:x for a,x in O.items() if x}
 H=haf(tuple(range(8)))
 print(t,len(H),tuple(max(k[i] for k in H) for i in range(4)),flush=True)
 assert all(max(k[i] for k in H)<=3 for i in range(4))
