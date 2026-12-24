case='negative-average'  # or 'positive-average', 'negative-original'


import sympy as S
from functools import lru_cache
from itertools import combinations
from htk.graph import Graph
x=S.symbols('s')
E=[(0,1),(1,2),(2,3),(0,4),(5,6),(6,7),(1,5),(3,5),(0,6),(2,6),(1,7),(4,7),(3,4)]
C=S.Matrix(Graph(8,E).cycle_matrix())
ports=[(1,6,4),(1,6,3)];leaves=[(0,7),(2,5)]
z=[S.Rational(i,1000) for i in (490,490,20)]
theta=[[S.Rational(2,5),S.Rational(3,20),S.Rational(5,8)],[S.Rational(17,20),S.Rational(3,5),S.Rational(3,8)]]
if case=='positive-average':
 theta=[[S.Rational(1,20),S.Rational(3,10),S.Rational(8,9)],[S.Rational(7,10),S.Rational(19,20),S.Rational(1,9)]]
raw={}
for side in range(2):
 for j,leaf in enumerate(leaves[side]):
  aa=[zz*(u if j==0 else 1-u) for zz,u in zip(z,theta[side])]
  d=sum(aa[i]*aa[k] for i,k in [(0,1),(0,2),(1,2)])
  for i,port in enumerate(ports[side]): raw[tuple(sorted((port,leaf)))]=aa[i]/d
Q=S.ilcm(*[t.q for t in raw.values()])
T=[x*(Q*raw[e]) if (0 in e or 7 in e) else Q*raw[e] for e in E[:-1]]
print('Q',Q,'times',T,flush=True)
M=C[:,:-1]*S.diag(*T)*C[:,:-1].T
U=S.factor(M.det()); Ad=(M.inv(method='DM')*U).applyfunc(S.cancel); c=C[:,-1]; K=S.factor((c.T*Ad*c)[0])
print('U,K',U,K,flush=True)

from collections import defaultdict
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
if case=='negative-original': orbit={0:(16,gg)}
print('orbit counts',[v[0] for v in orbit.values()],flush=True)
v=(C.T*Ad*c).applyfunc(S.expand); Kn=(C.T*Ad*C).applyfunc(S.expand)
P=S.Poly
def pc(A,B):
 out=[P(0,x) for i in range(len(A)+len(B)-1)]
 for i,u in enumerate(A):
  for j,v in enumerate(B):out[i+j]+=u*v
 return out
H0=[]
for w,g in orbit.values():
 if not w:continue
 g=S.Matrix(g);d=C[:,:-1]*S.diag(*T)*g[:-1,:];yn=(U*g-C.T*Ad*d).applyfunc(S.expand)
 H0.append((w,[[P(yn[i],x),P(-yn[-1]*v[i],x)] for i in range(12)]))
Kpoly=[[[P(Kn[i,j],x),P(-v[i]*v[j],x)] for j in range(12)] for i in range(12)]
@lru_cache(None)
def haf(I):
 if not I:return [P(1,x)]
 a,*J=I; out=[P(0,x) for _ in range(len(I)//2+1)]
 for i,b in enumerate(J):
  Q=pc(Kpoly[a][b],haf(tuple(J[:i]+J[i+1:])))
  out=[a+b for a,b in zip(out,Q)]
 return out
Z=[P(0,x) for _ in range(10)]
for I in combinations(range(12),6):
 J=tuple(j for j in range(12) if j not in I)
 a=C[:,I].det();b=C[:,J].det()
 if not a*b:continue
 sign=(-1)**sum(i>j for i in I for j in J)*a*b
 for w,H in H0:
  v0=haf(I)
  for j in J:v0=pc(v0,H[j])
  Z=[a+sign*w*b for a,b in zip(Z,v0)]
print('nonzero z coefficients',[(j,v.degree()) for j,v in enumerate(Z) if v],flush=True)
assert [j for j,v in enumerate(Z) if v]==list(range(1,6))
eta=[]
for j in range(1,6):
 B=S.factorial(j-1)/S.prod(S.Rational(3,2)+i for i in range(j))
 F=S.cancel(x**5*Z[j].as_expr()*B/K**j)
 eta.append(F)
 
D=S.factor(sum(eta))

Uconst=S.cancel(U/(x*x*(x+1)**2));Kconst=S.cancel(K/(x*x*(x+1)))
assert Uconst.is_Rational and Kconst.is_Rational
N=S.Poly(S.cancel(D*K**5),x)
assert all(31<=k[0]<=55 for k,v in N.terms())
val=sum(v*S.factorial(k[0]-31)*S.factorial(55-k[0])/S.factorial(25) for k,v in N.terms())
assert (val<0 if case=='positive-average' else val>0)
phys=-val/(16*8*10**18*Uconst**S.Rational(21,2)*Kconst**5)*Q**12
print('normalized shape integral before external affine gauge jac',S.radsimp(phys),float(phys),flush=True)

print('coefficient signs',[(k[0],S.sign(v)) for k,v in N.terms()],flush=True)
short=S.Poly(S.cancel(N.as_expr()/(x**31*(x+1)**14)),x)
print('short signs',[(k[0],S.sign(v)) for k,v in short.terms()],flush=True)

lo,hi=(S.Rational(4470,10**17),S.Rational(4471,10**17)) if case=='positive-average' else ((S.Rational(2129,10**16),S.Rational(2130,10**16)) if case=='negative-original' else (S.Rational(5117,10**16),S.Rational(5118,10**16)))
q=S.radsimp(phys/S.sqrt(53))
assert q.is_Rational and lo**2<53*q*q<hi**2

