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
t,s=S.symbols('t s',positive=True)
base=S.Matrix([[AA,DD],[DD,BB]])
den=S.expand((1+AA*t)*(1+BB*s)-DD**2*t*s)
# Woodbury, no division by rates at t=0 or s=0.
ZZ=S.Matrix.hstack(C0*p,C0*q)
K=S.Matrix([[t*(1+BB*s),-DD*t*s],[-DD*t*s,s*(1+AA*t)]])
Nmat=(C0*den-ZZ*K*ZZ.T).applyfunc(S.expand)
assert ( (S0+t*p*p.T+s*q*q.T)*Nmat-S.eye(4)*den ).applyfunc(S.simplify)==S.zeros(4)
Npq=(p.T*Nmat*q)[0]
N1=[Nmat[i,0] for i in range(4)]+[(q.T*Nmat[:,0])[0]]
Np=[(Nmat*p)[i] for i in range(4)]+[(q.T*Nmat*p)[0]]
ans=0
for ex,c in P.terms():
 a1=[i//2 for i in range(0,8,2) for _ in range(ex[i])]
 a2=[i//2 for i in range(1,8,2) for _ in range(ex[i])]
 u=[i for i in range(4) for _ in range(ex[8+i])]
 if a1:continue
 assert len(a2)==3 and len(u)==4
 a2.append(4)
 top=(Nmat[u[0],u[1]]*Nmat[u[2],u[3]]+Nmat[u[0],u[2]]*Nmat[u[1],u[3]]+Nmat[u[0],u[3]]*Nmat[u[1],u[2]])/4
 ho=6*sum(Np[i]*S.prod(N1[j] for k,j in enumerate(a2) if k!=l) for l,i in enumerate(a2))
 ans+=c*top*ho*Npq
num=S.Poly(S.expand(ans),t,s)
print('biv numerator degree',num.degree(t),num.degree(s),'nnz',len(num.terms()),'base',num.eval({t:0,s:0}),flush=True)
# t beta, s projective beta then substitute v=1-z². Recover even rational kernel.
z=S.symbols('z',real=True)
nu=S.Rational(19,2);Gam=DD**2/(AA*BB)
intg=0
for (m,n),c in num.terms():
 bt=S.gamma(m+1)*S.gamma(nu-m-1)/S.gamma(nu)
 intg+=c*bt*AA**(-m-1)*BB**(-n-1)*2*(1-z*z)**n*z**int(2*nu-2*n-3)/(1-Gam+Gam*z*z)**(m+1)
intg=S.factor(S.cancel(intg))
print('remaining rational',intg,flush=True)
ant=S.integrate(intg,z)
V=S.simplify(ant.subs(z,1)-ant.subs(z,0))
assert S.simplify(V-(S.Rational(823070663,3891888000)-S.Rational(2225,10296)*S.sqrt(15)*S.atan(1/S.sqrt(15))))==0
print('master',V,flush=True)

assert (T0,AA,BB,DD,Gam)==(45,S.Rational(8,15),S.Rational(8,15),-S.Rational(2,15),S.Rational(1,16))
assert num.degree(t)==num.degree(s)==4 and len(num.terms())==25 and num.eval({t:0,s:0})==-S.Rational(53,12150000)
upper=S.Rational(823070663,3891888000)-S.Rational(2225,10296)*sum(S.Rational((-1)**k,15**k*(2*k+1)) for k in range(4))
assert upper==-S.Rational(191,555984000)<0
from itertools import combinations
for k in [1,2]:
 for rem in combinations(range(5),k):
  live=set(range(5))-set(rem)
  reach={min(live)}
  for _ in live:
   for i,j in edges:
    if i in live and j in live and (i in reach or j in reach):reach.update((i,j))
  assert reach==live
assert all(sum((2 if e in bare else 1) for e in edges if set(e)<=set(W))<3*(len(W)-1)
   for k in range(2,5) for W in combinations(range(5),k))
print('3-connected effective wheel, unsaturated cuts, and negative fixed-rate master checked exactly')
