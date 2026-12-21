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

A3=[E.index((0,8)),E.index((1,2)),E.index((2,3)),E.index((5,6))]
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

a,b,z,w=S.symbols("a b z w")
es=[E.index((0,4)),E.index((1,7))]
assert all(e not in I and e not in A3 for e in es)
def interpolation(bits,vals):
 return tuple(sum(vals[i][k]*S.prod(x if i[j] else 1-x for j,x in enumerate(bits)) for i in vals) for k in range(len(next(iter(vals.values())))))
from itertools import product
ff={}
for i in product(range(2),repeat=2):
 MM=M0+sum(((i[j]-1)*C[:,e]*C[:,e].T for j,e in enumerate(es)),S.zeros(8))
 ff[i]=forms(MM)
G=[interpolation((a,b),{i:ff[i][j] for i in ff}) for j in range(4)]
A,Z,W,ZW=G
U=[S.expand(x+w*y) for x,y in zip(A,W)]
V=[S.expand(x+w*y) for x,y in zip(Z,ZW)]
L=V[4];g=S.factor(U[3]*L-V[3]*U[4]);

from math import comb
def bern(e):
 p=S.Poly(e,a,b)
 n,m=p.degree(a),p.degree(b)
 if n<0:return [0]
 return [sum(p.coeff_monomial(a**i*b**j)*S.Rational(comb(k,i)*comb(l,j),comb(n,i)*comb(m,j)) for i in range(k+1) for j in range(l+1)) for k in range(n+1) for l in range(m+1)]
Evs={}
def put(name,x):
 v=bern(x);Evs[name]=min(v)
 print(name,len(v),S.sign(min(v)),flush=True)
for i,k in enumerate("abcdL"):
 put("W"+k,W[i]);put("ZW"+k,ZW[i])
put("Ab",A[1]);put("-AL",-A[4])
for j,n,sg in [(1,'wb',[(-1,-1),(0,1),(-1,1),(1,1),(-1,-1)]),(4,'ws',[(1,1),(1,1),(1,1),(1,1),(0,1)])]:
 p=[S.expand(x*W[j]-y*A[j]) for x,y in zip(A,W)]
 l=[S.expand(x*W[j]-y*A[j]) for x,y in zip(Z,ZW)]
 for i,(u,v) in enumerate(sg):
  if u:put(n+'P'+"abcdL"[i],u*p[i])
  else:assert p[i]==0
  put(n+'S'+"abcdL"[i],v*l[i])
 if j==4:put("upper ratio",p[3]*l[1]-l[3]*p[1])
P=S.Poly(g,w)
G2,G1,G0=[S.expand(P.nth(k)) for k in (2,1,0)]
put("g2",G2);put("disc g",G1**2-4*G2*G0)
put("Res g L1",G2*Z[4]**2-G1*Z[4]*ZW[4]+G0*ZW[4]**2)
bad=[(k,v) for k,v in Evs.items() if v<=0];print('bad:',bad)

def ratio(name,N,D):
 lo=min(bern(N))/max(bern(D));hi=max(bern(N))/min(bern(D))
 print(name, float(lo),float(hi))
ratio('minus wb',A[1],W[1]);ratio('ws',-A[4],W[4])
P=[S.expand(x*W[1]-y*A[1]) for x,y in zip(A,W)]
Slo=[S.expand(x*W[1]-y*A[1]) for x,y in zip(Z,ZW)]
ratio('first interior c-root',-P[2],Slo[2])
Pv=[S.expand(x*W[4]-y*A[4]) for x,y in zip(A,W)]
Sv=[S.expand(x*W[4]-y*A[4]) for x,y in zip(Z,ZW)]
RhoN=Pv[3]*Sv[1]-Sv[3]*Pv[1];RhoD=Pv[3]*Sv[1]
ratio('rho',RhoN,RhoD)
for name,lower,upper,N,D in [('minus wb',S.Rational(1,700),S.Rational(1,600),A[1],W[1]),('ws',S.Rational(1,400000),S.Rational(1,300000),-A[4],W[4]),('rho',S.Rational(1,4),S.Rational(13,50),RhoN,RhoD)]:
 print(name,'tight rational check',S.sign(min(bern(N-lower*D))),S.sign(min(bern(upper*D-N))))

assert not bad
for lower,upper,N0,D0 in [
 (S.Rational(1,700),S.Rational(1,600),A[1],W[1]),
 (S.Rational(1,400000),S.Rational(1,300000),-A[4],W[4]),
 (S.Rational(39,10000),S.Rational(41,10000),-P[2],Slo[2]),
 (S.Rational(1,4),S.Rational(13,50),RhoN,RhoD)]:
 assert min(bern(N0-lower*D0))>0 and min(bern(upper*D0-N0))>0
print('all exact box predicates checked')
