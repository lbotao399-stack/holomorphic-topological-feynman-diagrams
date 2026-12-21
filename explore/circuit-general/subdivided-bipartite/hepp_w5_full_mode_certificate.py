from fractions import Fraction as F
from math import comb,factorial,prod
import sys,json
import sympy as S
from hepp_wheel_exact_harmonic_quadrature import quadrature
def mul_lin(u,a):
 z=[F(0)]*(len(u)+1)
 for j,v in enumerate(u):
  z[j]-=a*v;z[j+1]+=v
 return z
def reconstruct(v):
 assert set(v)==set(range(80))
 D0=480*prod(range(1,16,2))**5*2**14*factorial(14)
 root={0:3}|{a*a:(7 if a%2==0 else 4) for a in range(1,15)}
 y=[(2*i+15)**2 for i in range(80)]
 vals=[v[i]*D0*prod((y[i]-r)**k for r,k in root.items()) for i in range(80)]
 assert all(q.denominator==1 for q in vals)
 C=list(vals)
 for j in range(1,80):
  for i in reversed(range(j,80)):
   C[i]=(C[i]-C[i-1])/(y[i]-y[i-j])
 P=[C[-1]]
 for i in reversed(range(79)):
  P=mul_lin(P,y[i]);P[0]+=C[i]
 assert all(q.denominator==1 for q in P)
 X=S.Symbol('y')
 w=S.Poly(list(reversed(list(map(int,P)))),X)
 d=S.Poly(prod((X-r)**k for r,k in root.items()),X)
 g=S.gcd(w,d);n0=w.exquo(g);d0=d.exquo(g)
 for i in range(80):
  assert F(int(n0.eval(y[i])),D0*int(d0.eval(y[i])))==v[i]
 # Independently reconstruct with the strengthened degree-72 denominator and degree-69 numerator,
 # then check the ten original exact modes not used in this fit.
 tight={0:2}|{a*a:(7 if a%2==0 else 3) for a in range(1,15)}
 assert sum(tight.values())==72
 U=[v[i]*D0*prod((y[i]-r)**k for r,k in tight.items()) for i in range(70)]
 assert all(q.denominator==1 for q in U)
 for j in range(1,70):
  for i in reversed(range(j,70)):
   U[i]=(U[i]-U[i-1])/(y[i]-y[i-j])
 V=[U[-1]]
 for i in reversed(range(69)):
  V=mul_lin(V,y[i]);V[0]+=U[i]
 assert all(q.denominator==1 for q in V)
 for i in range(80):
  vv=F(0)
  for a in reversed(V):vv=vv*y[i]+a
  assert vv/(D0*prod((y[i]-r)**k for r,k in tight.items()))==v[i]
 print('tight degree-69 numerator fit reproduced ten held-out exact physical modes',flush=True)
 print('original/refined rational degree',n0.degree(),d0.degree(),'times denominator',D0,flush=True)
 print('mode numerator descending',n0.all_coeffs(),flush=True)
 print('mode denominator factorization',S.factor(d0.as_expr()),flush=True)
 # Optional strict positivity of every mode, a separate arithmetic control.
 u=S.Poly(n0.as_expr().subs(X,X+225),X)
 if all(c>=0 for c in u.all_coeffs()) and not u.is_zero:
  print('every nonnegative mode strictly positive: numerator has nonnegative coefficients at y=225 and positive constant' if u.eval(0)>0 else 'every strictly positive mode positive by shifted numerator',flush=True)
 W=quadrature(F(17,2),5)
 Z=[sum(w[j]*v[i] for i,w in enumerate(W)) for j in range(4)]
 G=[Z[0]-F(353207,102060),Z[1]+F(2047,1008),Z[2],Z[3]]
 print('exact W5 difference in pi^3*(1,zeta2,zeta4,zeta6)',list(map(str,Z)),flush=True)
 print('exact full original in pi^3*(1,zeta2,zeta4,zeta6)',list(map(str,G)),flush=True)
 return n0,d0,Z,G

def reconstruct_with_infinity(v, A, B=None, endpoint_tight=True, contour_tight=True, pole_nodes=None, endpoint_derivative=None):
 """Independent exact inverse-mode coefficients A/x^6 and B/x^8; x=n+15/2."""
 A=F(A); B=None if B is None else F(B)
 D0=480*prod(range(1,16,2))**5*2**14*factorial(14)
 tight={0:2}|{a*a:(7 if a%2==0 else 3) for a in range(1,15)}
 if contour_tight:
  tight.update({a*a:5 for a in range(2,15,2)})
 elif endpoint_tight:
  tight.update({a*a:6 for a in range(2,13,2)})
  tight[196]=5
 X=S.Symbol("y")
 d=S.Poly(prod((X-r)**k for r,k in tight.items()),X)
 top=d.degree()-3
 assert top==(55 if contour_tight else 61 if endpoint_tight else 69)
 ca=64*D0*A
 cb=None if B is None else 256*D0*B+ca*int(d.nth(d.degree()-1))
 assert ca.denominator==1 and (cb is None or cb.denominator==1)
 p=ca*X**top+(0 if cb is None else cb*X**(top-1))
 L=top if cb is None else top-1
 pole_nodes={} if pole_nodes is None else pole_nodes
 assert set(pole_nodes)<=set(tight)
 N=L-len(pole_nodes)-(endpoint_derivative is not None)
 ids=sorted(v)
 assert N>=0 and len(ids)>=N and (not ids or min(ids)>=0)
 frozen=sorted(pole_nodes)
 ys=frozen+[(2*i+15)**2 for i in ids[:N]]
 W=[F(pole_nodes[y])-F(p.subs(X,y)) for y in frozen]
 W += [F(v[i])*D0*int(d.eval(y))-F(p.subs(X,y)) for i,y in zip(ids[:N],ys[len(frozen):])]
 assert len(W)==L-(endpoint_derivative is not None) and all(q.denominator==1 for q in W)
 if endpoint_derivative is not None:
  rr=196
  assert rr in frozen
  w0=F(pole_nodes[rr])-F(p.subs(X,rr))
  w1=F(endpoint_derivative)-F(p.diff(X).subs(X,rr))
  W=[(w-w0)/(y-rr) if y!=rr else w1 for y,w in zip(ys,W)]
  assert all(q.denominator==1 for q in W)
  L-=1
 for j in range(1,L):
  for i in reversed(range(j,L)):
   W[i]=(W[i]-W[i-1])/(ys[i]-ys[i-j])
 P=[W[-1]]
 for i in reversed(range(L-1)):
  P=mul_lin(P,ys[i]);P[0]+=W[i]
 assert all(q.denominator==1 for q in P)
 Q=sum(x*X**j for j,x in enumerate(P))
 P=S.Poly(p+(w0+(X-rr)*Q if endpoint_derivative is not None else Q),X)
 if endpoint_derivative is not None:assert P.diff().eval(rr)==endpoint_derivative
 for y in frozen:assert int(P.eval(y))==pole_nodes[y]
 for i in ids:
  y=(2*i+15)**2
  assert F(int(P.eval(y)),D0*int(d.eval(y)))==v[i],i
 g=S.gcd(P,d)
 return P.exquo(g),d.exquo(g),N


def sum_from_reconstructed(p,d):
 """Global signed wheel sums after the independent certified small fit."""
 from hepp_wheel_exact_harmonic_quadrature import horner_at, inverse, multiply, kern
 from math import isqrt
 D0=480*prod(range(1,16,2))**5*2**14*factorial(14)
 assert p.degree()<d.degree()
 cc,terms=S.factor_list(d)
 assert cc==1
 factors={}
 for linear,k in terms:
  assert linear.degree()==1 and linear.LC()==1
  r=-int(linear.nth(0));a=isqrt(r);assert a*a==r and 0<=a<=14
  factors[r]=k
 P=list(reversed(list(map(F,p.all_coeffs()))))
 Z=[F(0)]*4
 for root,k in factors.items():
  U=[F(1)]
  for other,j in factors.items():
   if other==root:continue
   B=[F(comb(j,t)*(root-other)**(j-t)) for t in range(min(j,k-1)+1)]
   U=multiply(U,B,k)
  V=multiply(horner_at(P,F(root),k),inverse(U,k),k)
  for i,c in enumerate(V):
   t=k-i
   W=kern(F(isqrt(root),2),t,F(15,2),3)
   for j,w in enumerate(W):Z[j]+=c*w/(4**t*D0)
 G=[Z[0]-F(353207,102060),Z[1]+F(2047,1008),Z[2],Z[3]]
 return Z,G

if __name__=='__main__':
 v={int(k):F(x) for k,x in json.loads(sys.argv[1] if len(sys.argv)>1 else sys.stdin.read()).items()}
 reconstruct(v)
