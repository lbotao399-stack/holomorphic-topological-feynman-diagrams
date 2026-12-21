import sympy as S
from itertools import permutations, combinations_with_replacement, product
from collections import defaultdict
N=4; Bv=S.symbols('B0:8'); U=S.symbols('U0:4')
bare=[(1,2),(2,3),(3,4)]
short=[(0,1),(0,2),(0,3),(0,4),(1,4)]
edges=bare+short
def inc(e):
 i,j=e;return S.Matrix([int(k==j)-int(k==i) for k in range(1,5)])
B=[inc(e) for e in edges]
S0=sum((v*v.T for v in B),S.zeros(4))
T0=S0.det();C0=S0.inv()
p=B[0];q=B[2]
AA=(p.T*C0*p)[0];BB=(q.T*C0*q)[0];DD=(p.T*C0*q)[0]
print('tree',T0,'cov',AA,BB,DD,'gamma',DD**2/(AA*BB),flush=True)
def wedge(a,b):
 out=defaultdict(lambda:S.Integer(0))
 for I,x in a.items():
  for J,y in b.items():
   if set(I)&set(J):continue
   sg=(-1)**sum(i>j for i in I for j in J)
   out[tuple(sorted(I+J))]+=sg*x*y
 return {I:c for I,c in out.items() if c}
def prim(v,h):
 p=[(v.T*S.Matrix(Bv[i::2]))[0] for i in range(2)]+[(v.T*S.Matrix(U))[0]/2]
 forms=[{(3*i+j,):v[i] for i in range(4) if v[i] and 3*i+j!=11} for j in range(3)]
 if h is None:
  out=defaultdict(lambda:S.Integer(0))
  for j in range(3):
   k,l=[a for a in range(3) if a!=j]
   for I,c in wedge(forms[k],forms[l]).items():out[I]+=(-1)**j*p[j]*c
  return out
 if h==0:
  return {**{I:-p[1]*x for I,x in forms[2].items()},**{I:p[2]*x for I,x in forms[1].items()}}
 return {**{I:p[0]*x for I,x in forms[2].items()},**{I:-p[2]*x for I,x in forms[0].items()}}
def cofactor(COL):
 F={():S.Integer(1)}
 for b0,h in zip(B,[None]*3+list(COL)):
  F=wedge(F,prim(b0,h))
 return S.Poly(S.cancel(-2*F.get(tuple(range(11)),0)/U[-1]),*Bv,*U)
def contraction(L,C):
 if not L:return S.Integer(1)
 return sum(S.prod(C[a,b] for a,b in zip(L,p0)) for p0 in permutations(range(4),len(L))) if False else None
from functools import lru_cache
@lru_cache(None)
def small(E,L):
 if not E:return S.Integer(1)
 a=E[0]
 return sum(C0[a,b]*small(E[1:],L[:j]+L[j+1:]) for j,b in enumerate(L))

COL=(0,0,0,1,0);P=cofactor(COL)




from sympy.polys.rings import ring
from sympy.polys.domains import QQ
R,E,PP,A,D,L,Z,X=ring('E PP A D L Z X',QQ)
ex=[v.as_expr() for v in R.gens]
e,p0,a0,d0,l0,z0,x0=ex
cut=5
def clip(v):return R.from_dict({k:c for k,c in v.items() if k[0]<=cut})
def mult(args):
 f=R.one
 for a in args:f=clip(f*a)
 return f
def M(rates):return sum((v*v.T*l for v,l in zip(B,rates)),S.zeros(4))
def wick(M,F,G,adj=None):
 if adj is None:adj=M.adjugate().applyfunc(S.expand)
 j=lambda x:clip(R.from_expr(x))
 pq=j((F.T*adj*G)[0])
 qa=[j(adj[i,0]) for i in range(4)]+[j((G.T*adj[:,0])[0])]
 pa=[j((adj*F)[i]) for i in range(4)]+[pq]
 top={(i,j0):j(adj[i,j0]) for i in range(4) for j0 in range(4)}
 acc=R.zero
 for ex,c0 in P.terms():
  if any(ex[i] for i in (0,2,4,6)):continue
  b=[i//2 for i in range(1,8,2) for _ in range(ex[i])]+[4]
  u=[i for i in range(4) for _ in range(ex[8+i])]
  A0=sum((mult([top[u[0],u[a]],top[u[b0],u[c]]]) for a,b0,c in [(1,2,3),(2,1,3),(3,1,2)]),R.zero)
  B0=sum((mult([pa[b0]]+[qa[b1] for i,b1 in enumerate(b) if i!=k]) for k,b0 in enumerate(b)),R.zero)
  acc+=mult([A0,B0,pq])*QQ.convert(c0*S.Rational(3,2))
 return acc
for sign in [1,-1]:
 y=sign*(1-e*z0)
 mat=M([p0,e*x0,e*l0,e*a0,1+y,1-y,e*d0,1])
 rev=M([e*l0,e*x0,p0,e*d0,1-y,1+y,e*a0,1])
 raw=wick(mat,p,q)-wick(mat,q,p)+wick(rev,p,q)-wick(rev,q,p)
 if sign==1:
  assert raw==R.zero
  print("positive split endpoint jet vanishes through order five",flush=True)
  continue
 k=min(key[0] for key in raw)
 print("leading order",sign,k,len(raw),flush=True)
 low=R.from_dict({(0,)+key[1:]:v for key,v in raw.items() if key[0]==k})
 assert k==4
 assert low==6*L*PP**5*(X+Z)*(A+D+L+X+Z)**2
 print("negative split endpoint exact leading jet verified",flush=True)

# Tree leading and r^7 global checks (variables reused with E=y).
y,p0,a0,d0,l0,z0,x0=ex
mat=M([p0,x0,l0,a0,1+y,1-y,d0,1])
tree=S.Poly(mat.det(),x0)
T0=tree.nth(0); U0=tree.nth(1)
assert tree.degree()==1
assert S.expand(T0.subs({a0:0,d0:0})-(p0+p0*l0+l0)*(1-y*y)-2*p0*l0)==0
assert S.expand(U0.subs({a0:0,d0:0})-(2*p0+2*p0*l0+2*l0))==0
for sign in [1,-1]:
 yf=sign*(1-y*z0)
 zt=R.from_expr(T0.subs({y:yf, a0:y*a0,d0:y*d0,l0:y*l0},simultaneous=True))
 zu=R.from_expr(U0.subs({y:yf, a0:y*a0,d0:y*d0,l0:y*l0},simultaneous=True))
 assert zt.coeff_wrt(E,0)==R.zero
 assert zt.coeff_wrt(E,1)==2*PP*(L+Z+(A+D if sign==-1 else 0))
 assert zu.coeff_wrt(E,0)==2*PP
# Leading degree seven in the middle rate uses only the linear adjugate
# in r. Each angular Wick contraction on each source vanishes.
cut=20
for mm in [mat,M([l0,x0,p0,d0,1-y,1+y,a0,1])]:
 adj=mm.adjugate().applyfunc(lambda v:S.expand(v).coeff(x0,1))
 assert wick(mm,p,q,adj)==R.zero and wick(mm,q,p,adj)==R.zero
print("global r degree at most six verified",flush=True)
B1=S.beta(S.Rational(5,2),S.Rational(3,2)).expand(func=True)
B2=S.beta(S.Integer(5),S.Rational(5,2)).expand(func=True)
assert B1==S.pi/16 and B2==S.Rational(256,15015)
assert S.simplify(6*S.sqrt(2)*B1*B2/(S.pi*2**S.Rational(19,2)))==S.Rational(1,80080)
