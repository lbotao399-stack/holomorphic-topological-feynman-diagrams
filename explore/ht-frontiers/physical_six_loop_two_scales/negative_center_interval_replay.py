
import sympy as S
from functools import lru_cache
from itertools import combinations
from htk.graph import Graph
x=S.symbols('s')
E=[(0,1),(1,2),(2,3),(0,4),(5,6),(6,7),(1,5),(3,5),(0,6),(2,6),(1,7),(4,7),(3,4)]
C=S.Matrix(Graph(8,E).cycle_matrix()); AA=iter([816,5440,16,17,6256,272]); BB=iter([56,20,28,1,2,4]); T=[x*next(AA) if (0 in e or 7 in e) else next(BB) for e in E[:-1]]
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
R=S.factor(D/x**21); print('R factor part',S.factor_list(S.fraction(R)[0])[0],flush=True)
num,den=S.fraction(R); Pnew=S.Poly(num,x);print('signs',[(m,S.sign(v)) for m,v in Pnew.terms()], 'den',den,flush=True)


from fractions import Fraction as F
from math import comb,isqrt
num,den=S.fraction(R)
Cnum=S.Poly(S.cancel(R*77*(52164422548*x+871415841)**5),x)
assert all(v>0 for m,v in Cnum.terms())
H=[0]*25
for (k,),v in Cnum.terms():
 for j in range(25-k):H[k+j]+=int(v)*comb(24-k,j)*(-1)**j
H=[F(v,k+1) for k,v in enumerate(H)]
def integ(x):
 r=F(0)
 for v in reversed(H):r=r*x+v
 return r*x
def qq(t):return 8704*(3567064552880*t*t+213058914372*t*(1-t)+574291101*(1-t)**2)
def ll(t):return 52164422548*t+871415841*(1-t)
def bound(q,l,side):
 sc=10**30
 rt=isqrt((q.numerator*sc**2)//q.denominator)
 return F(sc,rt+(side<0))/q**10/l**5
assert 213058914372>2*574291101 and 3567064552880>213058914372
lo=hi=F(0);Nbin=1024
for i in range(Nbin):
 a,b=F(i,Nbin)**2,F(i+1,Nbin)**2
 w=integ(b)-integ(a);assert w>0
 lo+=w*bound(qq(b),ll(b),-1)
 hi+=w*bound(qq(a),ll(a),1)
fac=F(272**6*4**6,77*16*8*10**18)
lo*=fac;hi*=fac
assert F(1360,10**18)<lo<hi<F(1666,10**18)
print('certified averaged negative center',-float(hi),-float(lo))

