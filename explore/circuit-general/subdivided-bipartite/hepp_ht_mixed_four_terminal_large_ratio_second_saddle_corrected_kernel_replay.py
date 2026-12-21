import sympy as s
from sympy.polys.rings import ring
r,Tau,bs=s.symbols('r tau b');K=s.QQ.frac_field(r,Tau,bs);R,y,E=ring('y,E',K)
rr=K.gens[0];sc=K.convert
a=K.one;b=K.gens[2];c=1/K.gens[1];P=1+sc((a+b)/(c-a))*rr;k0=sc((a+b)/2)*(1-rr)
def jet(i,j,sg):
 def mul(z,w):return R.from_dict({(a,b):h for (a,b),h in (z*w).items() if a<=i and b<=j})
 def bp(u,p):
  out=R.zero;z=R.one
  for n in range(i+j+1):
   out+=sc(s.binomial(p,n))*z;z=mul(z,u)
  return out
 kap=mul((b*(a+b)+a*y+E*y)*(1-rr)/(2*b),bp((y-E)/(2*b),-1))-k0
 q=s.Rational(-5,2) if sg=="C" else s.Rational(-3,2)
 F=mul(bp(-y*rr/(c-b),s.Rational(1,2)),bp((-E/(b-a)+E*y*rr/((b-a)*(c-a)))/P,s.Rational(1,2)))
 F=mul(F,bp((y-E)/(2*b),q))
 if sg=="C":F=mul(F,-(b*b-a*a+E*y)*(1-rr)**2/(2*b))
 else:F=-F/2
 out=[K.zero]*(i+j+2)
 for l in range(i+j+1):
  z=F.get((i,j),K.zero)/sc(s.factorial(l))
  if sg=="C":out[l]+=z
  else:out[l]+=(1+2*l)*z;out[l+1]+=2*k0*z
  F=mul(F,kap)
 return out
def coeffs(n):
 ts=[]
 for j,cf in [(n,-s.Rational(4*n*n+8*n+3,3)), (n+1,-(4+s.Rational(8,3)*n)*b*b*(n+1)), (n+2,-s.Rational(4,3)*b**4*(n+1)*(n+2))]:
  if j>0:ts.append((j-1,j,'C',cf))
 ts.append((n,n,'H',s.Rational(2,3)*b*b))
 if n>0:ts.append((n-1,n-1,'H',s.Rational(2,3)))
 V=[K.zero]*(2*n+5)
 for i,j,t,af in ts:
  for l,z in enumerate(jet(i,j,t)):V[l]+=sc(af)*z
 assert not V[-1]
 return [s.factor(x.as_expr()) for x in V[:-1]]






x,t=s.symbols('x t');V=[s.factor(v.subs(Tau,t/bs)) for v in coeffs(0)]
L=(bs+bs*t-(bs+1)*t*x)/(bs-t);P=x*(1-x)*L
from fractions import Fraction as F
from math import comb,factorial
q=(bs+1)*t/(bs*(1+t)); ps=[2,2,1,0]; ZZ=(F(7,5),F(1400001,10**6))
Qs=[s.Poly(s.cancel((1-t)*v.subs(r,1-x)*(2/(1+bs))**j*(1-q*x)**p),x) for j,(v,p) in enumerate(zip(V,ps))]

import sympy as s
from math import comb, factorial
z,x,v=s.symbols('z x v')
R=s.Rational
W=[
(85*x*x-32+z*(-65*x*x+32)+31*z*z*x*x-75*z**3*x*x),
2*(1-z)*x*((31+14*z+15*z*z)*x*x-32),
-4*(1-z)**2*x**4*(7-9*z),
-8*(1-z)**3*x**5]
# W=96(1-z) times the original coefficient normalized by b^2.
N=40
eps=R(1,10**24)
def arc(a):return R(comb(2*a,a),4**a)
coeff=[]
for n in range(N+1):
 coeff.append(s.expand(sum(sum(c*arc(k+n-j) for (k,),c in s.Poly(w,x).terms())/((n+1)*factorial(n-j)) for j,w in enumerate(W) if n>=j)))
P=sum(c*v**n for n,c in enumerate(coeff))
D=s.diff(P,v)-P
Dz=(1-z)*s.diff(P,z)+P
def bern(p,z0,z1,v0,v1):
 P=s.Poly(s.expand(p),z,v)
 d,e=P.degree(z),P.degree(v)
 M={}
 for (i,j),c in P.terms():
  for a in range(i+1):
   for b in range(j+1):
    M[a,b]=M.get((a,b),0)+c*comb(i,a)*comb(j,b)*z0**(i-a)*(z1-z0)**a*v0**(j-b)*(v1-v0)**b
 return [sum(M.get((a,b),0)*R(comb(i,a),comb(d,a))*R(comb(j,b),comb(e,b)) for a in range(i+1) for b in range(j+1)) for i in range(d+1) for j in range(e+1)]
lo,hi=R(1,1000),R(1,200)
a,b=R(-1,4),R(-1,5)
# Uniform remainder for all combinations (including derivatives used here)
# on 0<=z<=1/200 and |v|<=2. Bounds on W_j coefficient l1 norms.
Wnorm=lambda w:sum(map(abs,s.Poly(w,z,x).coeffs()))
assert sum(map(Wnorm,W))<1000
assert sum(Wnorm((1-z)*s.diff(w,z)+w) for w in W)<3000
# Each coefficient after phase differentiation is bounded by
# 1000*(n+1)/(n-3)!; the displayed common bound dominates D, Dz,
# and affine combinations with coefficients at most 2.
assert 10**5*42*2**41/R(factorial(38))<eps
checks=[
 (D,lo,hi,a,a),
 (-D,lo,hi,b,b),
 (Dz,lo,hi,a,b),
 (-P,lo,hi,R(-2),R(-2)),
 (P,hi,hi,b,b),
 (-(P-(b-a)*D),lo,lo,b,b),
]
for p,z0,z1,v0,v1 in checks:
 m=min(bern(p,z0,z1,v0,v1));assert m>R(1,2000)+eps
 print(float(m))

a2,b2=R('-0.217'),R('-0.214')
lo2,hi2=R(1,300),R(1,280)
c=R('-.216')
for p,z0,z1,v0,v1 in [
 (D,lo2,hi2,a2,a2),(-D,lo2,hi2,b2,b2),
 (P,hi2,hi2,c,c),
 (-(P-(b2-a2)*D),lo2,lo2,b2,b2),
]:
 m=min(bern(p,z0,z1,v0,v1)); print(float(m));assert m>R(1,2000)+eps


# Verify finite-t normalized numerator bounds directly from the physical jet.
actual=[]
for j,vv in enumerate(Qs):
 u=s.factor((96*(1-z)*z**2*vv.as_expr()).subs(bs,1/z))
 num,den=s.fraction(u)
 assert s.expand(den-(1+t)**[2,2,1,0][j])==0
 assert s.expand(num.subs(t,0)-W[j])==0
 actual.append(s.Poly(num,z,t,x))
assert sum(sum(map(abs,p.coeffs())) for p in actual)<15000
assert all(p.total_degree()<=14 for p in actual)
assert R(5,10**6)<R(1,2000)

# Direction of the fold with t, in its tighter phase window.
Wt=[s.expand(s.diff(p.as_expr(),t).subs(t,0)-k*w+(k-s.Rational(1,2))*(1+z)*x*w) for p,k,w in zip(actual,[2,2,1,0],W)]
coeff_t=[]
for n in range(N+1):
 coeff_t.append(s.expand(sum(sum(c*arc(k+n-j) for (k,),c in s.Poly(w,x).terms())/((n+1)*factorial(n-j)) for j,w in enumerate(Wt) if n>=j)))
Pt=sum(c*v**n for n,c in enumerate(coeff_t))
assert sum(map(Wnorm,Wt))<20*15000
assert 10**6*42*2**41/R(factorial(38)) < eps
m=min(bern(-Pt,lo2,hi2,a2,b2));print(float(m));assert m>s.Rational(1,2)+eps
