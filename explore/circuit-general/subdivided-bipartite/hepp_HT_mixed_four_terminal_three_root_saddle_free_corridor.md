# A certified saddle-free finite rectangle above the density threshold

> **Correction — phase normalization correction (2026-12-21).** The claimed finite-pin three-root corridor is withdrawn pending a corrected replay. The result below must not be used. The shared phase replay used the same power of the common tilt for four different numerator weights; the required power in term \(j\) is \(1/2-p_j\), with \(p=(2,2,1,0)\). An exact replay of the wrong expression does not certify the original amplitude.


The actual separated four-terminal source has **exactly three simple real zeros** for
1.53≤b≤3 and 1/5≤t≤6/25.
Two are negative and one is positive. In particular, this is a finite no-saddle strip away from both previously certified fold prisms. This result alone does not separate the complete connected components of the full two-parameter saddle locus.

In this rectangle b exceeds the sharp uniform density monotonicity threshold (less than 1.527). Also C>0 by the all-ratio classification since t≤.24 is below the lower bound .81 on the upper constant curve. Its pushed density consequently has exactly one positive-to-negative sign change, and the finite separated source has at most three zeros counted with multiplicity. Matching left and right tails have signs + and −. The checker establishes the two simultaneous fixed-phase tests F(-8)<0<F(0) over the entire rectangle. Four alternating signs therefore force three distinct roots; the multiplicity bound gives their simplicity.

For the checker use z=1/b, k=t/(1+t) and the exact normalized four weights W_j=N_j/(1+t)^p_j for p=(2,2,1,0), with the common inverse square-root tilt (1-(1+z)kx)^(-1/2). This is the same positive phase normalization as in the distant-saddle proof. Multiply all weights by the positive (1-k)^3 so they are polynomials in x,z,k. In the test at phase −8 the exponential has argument in [−8,0] and its degree-72 Taylor remainder is bounded by 8^73/73!; at phase 0 it is exact. The tilted square-root series is truncated at degree 27. Its omitted absolute tail is bounded by 2(.33)^28 because (1+z)k<.33 and the binomial coefficients are ≤1. The summed absolute weight bound is 15000, obtained directly from the N_j coefficient norms and the positive divisors. Since |xi|^j≤512, the total error is below 10^(-6). The two rational truncated polynomials are assembled by exact arcsine moments and the uniform source moment 1/(n+j+1), and each signed polynomial has all tensor Bernstein coefficients above the error margin on the single rectangle in z,k. The replay passed both strict assertions (displayed minima approximately .009536 and .042304, not used as bounds in the proof).

The near-b=1.4 fold is a local-minimum annihilation (G_xixi>0), whereas the distant fold with b around 290 is a local-maximum annihilation (G_xixi<0). A continuous saddle path connecting them must pass through at least one finite H=H_xi=H_xixi=0 degeneracy, provided the path stays in the actual separated pin domain at finite phases: the curvature's strict sign cannot change continuously otherwise. In the strictly decreasing-density C>0 region any such degeneracy would have exactly multiplicity three (the global 3 cap) and an inflection with zero derivative. In the C≤0 decreasing-density region strict concavity excludes this degeneracy. The theorem excludes all such degeneracies on the explicit rectangle; it does not rule them out globally.


## Exact independent replay

```python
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


from math import comb,factorial
z,k=s.symbols('z k')
R=s.Rational
U=[]; Nnorm=0
for j,vv in enumerate(Qs):
 u=s.factor((96*(1-z)*z**2*vv.as_expr()).subs(bs,1/z))
 a,d=s.fraction(u);p=[2,2,1,0][j]
 assert s.expand(d-(1+t)**p)==0
 Nnorm+=sum(map(abs,s.Poly(a,x,z,t).coeffs()))
 pol=s.Poly(a,t)
 assert pol.degree()<=3+p
 U.append(s.Poly(s.expand(sum(c*k**i*(1-k)**(3+p-i) for (i,),c in pol.terms())),x,z,k))
assert Nnorm<15000
def build(h):
 # Use total error of the two truncated Taylor series.
 N,M=72,27
 if not h:N=0
 binom=[R(comb(2*i,i),4**i) for i in range(150)]
 tay=[R(h**n,factorial(n)) for n in range(N+1)]
 blocks={}
 for j,P in enumerate(U):
  byx={}
  for (a,b,c),u in P.terms():byx.setdefault(a,[]).append((b,c,u))
  for a,A in byx.items():
   for i in range(M+1):
    m=binom[i]*h**j*sum(e*binom[i+n+a]/(n+j+1) for n,e in enumerate(tay))
    for l in range(i+1):
     cc=m*comb(i,l)
     for b,c,u in A:
      ij=(b+l,c+i);blocks[ij]=blocks.get(ij,0)+cc*u
 # q<.33, exp Taylor remainder <= |h|^73/73! as argument is nonpositive.
 assert R(8)**73/factorial(73)<R(1,10**38)
 # Absolute U bound uses reduced unexpanded form (1-k)^3 W: sum <= 15000.
 # E_N differs from exp by <1e-38, reciprocal square root bounded by 2.
 assert 15000*512*(2*R(1,10**38)+2*R('.33')**28)<R(1,10**6)
 return blocks
def bcoef(cs,lo,hi):
 d=len(cs)-1
 loc=[sum(cs[i]*comb(i,a)*lo**(i-a)*(hi-lo)**a for i in range(a,d+1)) for a in range(d+1)]
 return [sum(loc[a]*R(comb(i,a),comb(d,a)) for a in range(i+1)) for i in range(d+1)]
def bound(A,z0,z1,k0,k1):
 ds=max(i for i,j in A);es=max(j for i,j in A)
 B=[bcoef([A.get((i,j),0) for j in range(es+1)],k0,k1) for i in range(ds+1)]
 C=[bcoef([B[i][j] for i in range(ds+1)],z0,z1) for j in range(es+1)]
 return min(v for c in C for v in c),max(v for c in C for v in c)
T=lambda t:t/(1+t)
Z=[R(1,3),R(100,153)]
K=[T(R(1,5)),T(R(6,25))]
assert (1+Z[-1])*K[-1]<R('.33')
for h,sg in [(-8,-1),(0,1)]:
 A={ij:sg*c for ij,c in build(h).items()}
 B=bound(A,*Z,*K)
 print(h,tuple(map(float,B)))
 assert B[0]>R(1,10**6)
```

