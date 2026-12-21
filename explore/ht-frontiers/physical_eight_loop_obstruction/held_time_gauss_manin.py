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
 __slots__=('a','b')
 def __init__(self,a,b=0):self.a=int(a)%P;self.b=int(b)%P
 def __add__(x,y):
  if not isinstance(y,J):y=J(y)
  return J(x.a+y.a,x.b+y.b)
 __radd__=__add__
 def __neg__(x):return J(-x.a,-x.b)
 def __sub__(x,y):return x+-y
 def __rsub__(x,y):return -x+y
 def __mul__(x,y):
  if not isinstance(y,J):y=J(y)
  return J(x.a*y.a,x.a*y.b+x.b*y.a)
 __rmul__=__mul__
 def __pow__(x,k):
  k=int(k)
  if not k:return J(1)
  return J(pow(x.a,k,P),k*pow(x.a,k-1,P)*x.b)
 def __bool__(x):return bool(x.a or x.b)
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
D0,D1=adjcube(M0),adjcube(M0+deltaM)
F={k:[[J(D0[k][i,j],D1[k][i,j]-D0[k][i,j]) for j in range(8)] for i in range(8)] for k in bits}
def times(A,B):
 out={}
 for a,x in A.items():
  for b,y in B.items():
   k=tuple(i+j for i,j in zip(a,b));out[k]=out.get(k,0)+x*y
 return out
@lru_cache(None)
def haf(I):
 if not I:return {(0,0,0,0):J(1)}
 i,*R=I;O={}
 for j,k in enumerate(R):
  V=times({s:F[s][i][k] for s in bits if F[s][i][k]},haf(tuple(R[:j]+R[j+1:])))
  for s,v in V.items():O[s]=O.get(s,0)+v
 return O
H=haf(tuple(range(8)))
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
A,Z,W,ZW=[[J(x,y-x) for x,y in zip(a,b)] for a,b in zip(forms0,forms1)]
nu=S.Rational(11,2)
const={}
for i,j in product(range(4),repeat=2):
 B=S.factorial(j)/S.prod(nu-k for k in range(1,j+2))
 for k in range(min(i,j)+1):const[i,j,k]=rat(B)*comb(i,k)*rat(S.binomial(j+1-nu,j-k))*(-1)**k%P
dp={(i+j,q):rat(S.binomial(S.Rational(7,2)-i-j,q)) for i,j in product(range(4),repeat=2) for q in range(9)}
def lin(n,a,b,k):return comb(n,k)*a**(n-k)*b**k if k<=n else J(0)
def serprod(*F):
 G=[J(1)]+[J(0)]*8
 for Q in F:G=[sum(G[j]*Q[i-j] for j in range(i+1)) for i in range(9)]
 return G
def evaluate(w):
 u=[a+w*b for a,b in zip(A,W)];v=[a+w*b for a,b in zip(Z,ZW)]
 L=v[4]; z=-u[4]*L**(-1)
 d=u[3]+v[3]*z; b=u[1]+v[1]*z; c=u[2]+v[2]*z
 h={}
 for (i,j,k,l),x in H.items():
  q=h.setdefault((i,j),[J(0)]*4);q[k]=q[k]+x*pow(w,l,P)
 f=J(0)
 for (i,j),q in h.items():
  h0=[sum(q[k]*comb(k,r)*z**(k-r) for k in range(r,4)) for r in range(9)]
  for k in range(min(i,j)+1):
   cs=[lin(i-k,-c,-v[2],r) for r in range(9)]
   bs=[lin(j-k,b,v[1],r) for r in range(9)]
   ds=[dp[i+j,r]*d**(3-i-j-r)*v[3]**r for r in range(9)]
   f+=serprod(h0,cs,bs,ds)[8-2*k]*const[i,j,k]*L**(2*k-9)
 g=u[3]*L-v[3]*u[4]
 gd=W[3]*L+ZW[4]*u[3]-ZW[3]*u[4]-W[4]*v[3]
 Q=g*L
 R=f*g; Rdot=(R.b-R.a*Q.b*pow(2*Q.a,-1,P))%P
 qprime=(gd*L+g*ZW[4]).a
 return R.a,Rdot,g.a,L.a,gd.a,ZW[4].a,Q.a,qprime
def eqrow(w,data,isder):
 R,Rdot,g,L,gp,Lp,q,qp=data
 m,n=(8,11) if isder else (7,10)
 Dinv=pow(pow(L,m,P)*pow(g,n,P),-1,P)
 Dl=(m*Lp*pow(L,-1,P)+n*gp*pow(g,-1,P))%P
 out=[]
 for k in range(m+2*n):
  S0=pow(w,k,P)*Dinv
  S1=k*pow(w,k-1,P)*Dinv-S0*Dl
  out.append((q*S1+qp*pow(2,-1,P)*S0)%P)
 return out+[1,w,(Rdot if isder else R)]
def solve(M):
 M=[r[:] for r in M];k=0
 for j in range(len(M[0])-1):
  p=next((i for i in range(k,len(M)) if M[i][j]),None)
  if p is None:continue
  M[k],M[p]=M[p],M[k]
  a=pow(M[k][j],-1,P);M[k]=[a*b%P for b in M[k]]
  for i in range(len(M)):
   if i!=k and M[i][j]:M[i]=[(x-M[i][j]*y)%P for x,y in zip(M[i],M[k])]
  k+=1
 assert k==len(M[0])-1 and not any(any(r) for r in M[k:])
 return k,tuple(r[-1] for r in M[k-2:k])
D0=[];D1=[]
for w in range(1,39):
 v=evaluate(w)
 D0.append(eqrow(w,v,False));D1.append(eqrow(w,v,True))
r,c=solve(D0);rd,cd=solve(D1)
l=(c[0]*cd[1]-c[1]*cd[0])%P
assert c=={1000003:(841091,228911),1000033:(830726,681570)}[P]
assert l
print(P,'base',r,c,'derivative',rd,cd,'det',l)
