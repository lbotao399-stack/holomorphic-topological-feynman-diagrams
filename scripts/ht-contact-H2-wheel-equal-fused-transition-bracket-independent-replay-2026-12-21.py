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

def sample(rates):
 r=S.symbols('r',nonnegative=True); v=B[1]; T=sum((b*b.T*c for j,(b,c) in enumerate(zip(B,rates)) if j!=1),S.zeros(4)); G=T.inv()
 a=(v.T*G*v)[0]; den=1+a*r; Nmat=G*den-r*(G*v)*(G*v).T
 assert (T+r*v*v.T)*Nmat==S.eye(4)*den or ((T+r*v*v.T)*Nmat-S.eye(4)*den).applyfunc(S.expand)==S.zeros(4)
 Npq=(p.T*Nmat*q)[0]
 N1=[Nmat[i,0] for i in range(4)]+[(q.T*Nmat[:,0])[0]]
 Np=[(Nmat*p)[i] for i in range(4)]+[(q.T*Nmat*p)[0]]
 ans=0
 for ex,c in P.terms():
  a1=[i//2 for i in range(0,8,2) for _ in range(ex[i])]
  a2=[i//2 for i in range(1,8,2) for _ in range(ex[i])]
  u=[i for i in range(4) for _ in range(ex[8+i])]
  if a1:continue
  a2.append(4)
  top=(Nmat[u[0],u[1]]*Nmat[u[2],u[3]]+Nmat[u[0],u[2]]*Nmat[u[1],u[3]]+Nmat[u[0],u[3]]*Nmat[u[1],u[2]])/4
  ho=6*sum(Np[i]*S.prod(N1[j] for k,j in enumerate(a2) if k!=l) for l,i in enumerate(a2))
  ans+=c*top*ho*Npq
 poly=S.Poly(S.expand(ans),r)
 assert poly.degree()<=6
 beta=lambda m:S.factorial(6-m)/S.rf(S.Rational(5,2)+m,7-m)
 inner=S.simplify(sum(c*a**(-S.Rational(5,2)-m)*beta(m) for (m,),c in poly.terms()))
 
 return tuple(S.expand(poly.nth(m)*T.det()**7) for m in range(7))

def sample_swap(rates):
 r=S.symbols('r',nonnegative=True); v=B[1]; T=sum((b*b.T*c for j,(b,c) in enumerate(zip(B,rates)) if j!=1),S.zeros(4)); G=T.inv()
 a=(v.T*G*v)[0]; den=1+a*r; Nmat=G*den-r*(G*v)*(G*v).T
 assert (T+r*v*v.T)*Nmat==S.eye(4)*den or ((T+r*v*v.T)*Nmat-S.eye(4)*den).applyfunc(S.expand)==S.zeros(4)
 Npq=(p.T*Nmat*q)[0]
 N1=[Nmat[i,0] for i in range(4)]+[(p.T*Nmat[:,0])[0]]
 Np=[(Nmat*q)[i] for i in range(4)]+[(q.T*Nmat*p)[0]]
 ans=0
 for ex,c in P.terms():
  a1=[i//2 for i in range(0,8,2) for _ in range(ex[i])]
  a2=[i//2 for i in range(1,8,2) for _ in range(ex[i])]
  u=[i for i in range(4) for _ in range(ex[8+i])]
  if a1:continue
  a2.append(4)
  top=(Nmat[u[0],u[1]]*Nmat[u[2],u[3]]+Nmat[u[0],u[2]]*Nmat[u[1],u[3]]+Nmat[u[0],u[3]]*Nmat[u[1],u[2]])/4
  ho=6*sum(Np[i]*S.prod(N1[j] for k,j in enumerate(a2) if k!=l) for l,i in enumerate(a2))
  ans+=c*top*ho*Npq
 poly=S.Poly(S.expand(ans),r)
 assert poly.degree()<=6
 beta=lambda m:S.factorial(6-m)/S.rf(S.Rational(5,2)+m,7-m)
 inner=S.simplify(sum(c*a**(-S.Rational(5,2)-m)*beta(m) for (m,),c in poly.terms()))
 
 return tuple(S.expand(poly.nth(m)*T.det()**7) for m in range(7))


y,r=S.symbols('y r')
def kernel(p0,q0,t0,c0):
 j0=S.symbols('j0')
 M=sum((b*b.T*c for b,c in zip(B,[p0,r,q0,t0,1+y,1-y,c0,1])),S.zeros(4))
 dt=S.Poly(M.det(),r)
 T=S.Poly(dt.nth(0),y);U=dt.nth(1)
 # direct position covariance differs from previous symbolic adjugate-jet route:
 # interpolate the exact raw numerator in inner fraction at each fixed rational shape
 tab=[]
 for j in range(15):
  yy=S.Rational(j-7,8)
  rates=[p0,1,q0,t0,1+yy,1-yy,c0,1]
  rev=[q0,1,p0,c0,1-yy,1+yy,t0,1]
  vals=[sample(rates),sample_swap(rates),sample(rev),sample_swap(rev)]
  tab.append((yy,tuple(vals[0][m]-vals[1][m]+vals[2][m]-vals[3][m] for m in range(7))))
 Ap=[S.Poly(S.interpolate([(yy,v[m]) for yy,v in tab],y),y) for m in range(7)]
 # reflection doubles symmetrized numerator. Physical chart factors positive omitted.
 A=T.nth(0); z=S.Poly(T.as_expr()/A-1,y)
 d=sum(abs(c) for c in z.all_coeffs());assert 0<d<1
 K=72
 mom=[S.rf(S.Rational(1,2),j)/S.rf(2,j)/8 for j in range(K+8)]
 coeff=[S.factorial(6-m)/S.rf(S.Rational(5,2)+m,7-m)/U**m/A**(7-m) for m in range(7)]
 zp=S.Poly(1,y);acc=S.Rational(0)
 for j in range(K+1):
  w=sum(((-1)**j*S.binomial(6-m+j,j)*coeff[m]*Ap[m] for m in range(7)),S.Poly(0,y))
  W=w*zp
  acc+=sum(c*mom[k//2] for (k,),c in W.terms() if k%2==0)
  zp*=z
 err=S.Rational(0)
 for m in range(7):
  n=7-m
  rho=d*S.Rational(n+K+1,K+2);assert rho<1
  err+=abs(coeff[m])*sum(abs(i) for i in Ap[m].all_coeffs())/8*S.binomial(n+K,K+1)*d**(K+1)/(1-rho)
 si=1 if acc>err else (-1 if acc< -err else 0)
 print('certified shape',p0,q0,t0,c0,'sign',si,'mid',S.N(acc,10),'err',S.N(err,5),flush=True)
 return si



assert kernel(S.Integer(24),S.Integer(24),S.Integer(1),S.Integer(24))==-1
assert kernel(S.Integer(26),S.Integer(26),S.Integer(1),S.Integer(26))==1
