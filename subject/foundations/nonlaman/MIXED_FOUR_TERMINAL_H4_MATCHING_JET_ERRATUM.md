# Corrected h=4 threshold normalization and the first connection jet

Pinned d=(1,2,3), beta=1, one active fourth-terminal z arm. Let e=h−4. Keep the physical direct-v orientation and CCW h4-loop convention of [the original monodromy note](MIXED_FOUR_TERMINAL_H4_NONZERO_LOG_MONODROMY.md) (published at 559fefbaf9e648c2bf53f8f4a14527ec631ad69c). The increasing-v logarithmic coefficient of the divided jump is R(e)=R0+e R1+O(e²). Then the physical monodromy defect is
D4(h)=−2πi[R0+e R1+O(e²)].

The corrected values are R0≈+0.15127898236320278, R1≈−0.1374448845013643, so D4(4)≈−0.9505138792695554i and D4′(4)≈+0.8635916788459674i. The normalized connection derivative is R1/R0≈−0.90855241325841. All nonzero/sign assertions use exact rational enclosures below; decimals are illustrative.

## Matching log, not a standalone scaled core contribution

Retain the exact endpoint forms in the published h4 proof, with y=v−3, r=(1−theta)/y, E=e/y, P=1+3r/2, K=(6+y+Ey)(1−r)/(4+y−E), G(z)=(exp z−1)/z and J=G+2zG′. Before removing the common r factor, the exterior densities are F(y,E;r)dy and H(y,E;r)dy/y. The inner part y=−e z up to a fixed matching multiple of |e| is analytic and generates no log. The log coefficients come only from matching in the outer Taylor annulus, through the y^-1 terms
L_n=−∫[y^(n−1) E^n]F dr (n≥1),    M_n=−∫[y^n E^n]H dr.
Here L(e), M(e) are the increasing-orientation log factors in C and Kprime. This is consistent with exactness of the finite scaled two-node core (see the separate actual-source local model): it is a matched exterior coefficient, not a compact period of that core. The exact cutoff argument for normal convergence is as in the original h4 proof. Only terms retaining log(-e) matter for the CCW defect.

For the divided jump R=L+4h L′+(4/3)h² L″−(2/3)h M, expand h=4+e:
R0=16 L1+(128/3)L2−(8/3)M0,
R1=5 L1+(160/3)L2+128 L3−(2/3)M0−(8/3)M1.
The local physical v path has decreasing orientation, introducing the overall minus on the loop defect, unchanged from the publication. Terms where h derivatives hit the logarithm and remove it are single-valued and make no contribution to the monodromy difference.

## Corrected old multiplier and independently checkable new formula

Extract c_* sqrt(P)/(8 sqrt(r(1−r))), c_*=1/sqrt2. Let Fbar=−(3+Ey) sqrt(1−yr) sqrt(1+(−E+Eyr/2)/P)(1+(y−E)/4)^(-5/2)G(K), and Hbar=−(1/2)sqrt(1−yr)sqrt(1+(−E+Eyr/2)/P)(1+(y−E)/4)^(-3/2)J(K). The reduced C density is (1−r)²Fbar/4, and the reduced Kprime density is Hbar. The coefficient engine below multiplies finite polynomials in the explicit rectangular quotient QQ(r)[y,E]/(y^(iy+1),E^(ie+1)); it does not use nested SymPy asymptotic series. It differentiates the G placeholder jets explicitly, using J^(n)=(1+2n)G^(n)+2K0 G^(n+1) at K0=3(1−r)/2.

Three of the four published R0 multipliers agree. The G″ multiplier should be
-3(r−1)^4(36r²+63r+10)/(32(3r+2)),
not the published -3(r−1)^4(36r²+99r+34)/(32(3r+2)).
The correction is +9(1−r)^4/8 times G″, everywhere nonnegative on the integration interval (G″>0). Thus the OLD strict positive-sign conclusion itself remains safe. Only its quoted normalization was wrong. At r=0 the [y E²] coefficient in Fbar multiplying G″ is 45/1024 by direct expansion, not 153/1024: K−K0 has k10=−1/8,k01=3/8,k02=3/32,k11=1/8, and Fbar's non-G coefficients begin F00=−3,F10=15/8,F01=−3/8. Therefore this coefficient is F00(k10 k02+k01 k11)+F10 k01²/2+F01 k10 k01, where the first summand is the missing −108/1024. The old nested series replay drops it; expanding the complete polynomial product before the last series call recovers it. This defect does not change the exact h4 contour identity or its zero/infinity saddle action arguments, which use the original analytic forms rather than this coefficient table.

The R1 multipliers output by the exact recurrence, in order G0 through G5, are:
- (−408240r^7−1383480r^6+1784565r^5+2107872r^4−1368147r^3−1162046r²+164940r+53336)/(12288(3r+2)³);
- (r−1)(244944r^7+607824r^6−512649r^5−1231056r^4−103329r³+514574r²+230436r−344)/(4096(3r+2)³);
- −(r−1)²(52488r^7+50544r^6+33453r^5−182952r^4−275139r³−46590r²+46380r+11416)/(2048(3r+2)³);
- 3(r−1)³(648r^6−2376r^5+3663r^4+270r³−5109r²−1092r+796)/(2048(3r+2)²);
- 27(r−1)^6(24r²+37r+6)/(4096(3r+2));
- −27(r−1)^7/4096.

## Exact rational enclosures and independent Cauchy match

Write R_j = [π sqrt(7)/(16 sqrt(2))] m_j. With w=(6r−3)/7, transform the denominator factors into powers of 1+w; use the binomial truncation to N=45 and the positive G-jet series to M=24. For alpha in {1/2,−1/2,−3/2,−5/2}, |binom(alpha,n)|≤(n+1)². At |w|≤3/7 the tail is at most 2(N+2)²(3/7)^(N+1); the ratio after the first omitted term is <1/2. The G tail at K0≤3/2 is bounded by the geometric majorant of its factorial series. Arcsine moments E[r^n]=binom(2n,n)/4^n are exact. The resulting exact intervals are
41182687287/10^11 < m_0 < 41182687293/10^11,
-37416629924/10^11 < m_1 < -37416629919/10^11.
For example, −0.908552414 < R1/R0 < −0.908552413 rigorously.

The double-Cauchy cross-check uses the unexpanded Fbar,Hbar on two circles y and e and real angular quadrature, so it is independent of the polynomial coefficient method. It gave R0=0.15127898236319925+O(10^-15 i), R1=−0.13744488450148726+O(10^-15 i), consistent with the exact enclosures. It is a check, not the certification.

### Exact polynomial coefficient and interval replay

```python

import sympy as s
from sympy.polys.rings import ring
r=s.symbols('r'); q=s.QQ; K=q.frac_field(r); R,y,E=ring('y,E',K)
rr=K.gens[0];sc=lambda a:K.from_sympy(s.Rational(a)); P=1+sc('3/2')*rr;k0=sc('3/2')*(1-rr)
def get(i,j,typ):
 def tr(x):return R.from_dict({(a,b):c for (a,b),c in x.items() if a<=i and b<=j})
 def mul(a,b):return tr(a*b)
 def binom(base,ex):
  out=R.zero; w=R.one
  for l in range(i+j+1):
   out+=sc(s.binomial(s.Rational(ex),l))*w;w=mul(w,base)
  return out
 T=mul((6+y+E*y)*(1-rr)/4,binom((y-E)/4,-1))-k0
 F=mul(binom(-y*rr,'1/2'),binom((-E+E*y*rr/2)/P,'1/2'))
 F=mul(F,binom((y-E)/4,'-5/2' if typ=='C' else '-3/2'))
 F=mul(F,-(3+E*y) if typ=='C' else R(-sc('1/2')))
 out=[K.zero]*6
 for l in range(i+j+1):
  t=F.get((i,j),K.zero)/sc(s.factorial(l))
  if typ=='C':out[l]+=t
  else:out[l]+=(1+2*l)*t;out[l+1]+=2*k0*t
  F=mul(F,T)
 return out
for order,terms in [
 (0,[(0,1,'C',-16),(1,2,'C',-s.Rational(128,3)),(0,0,'H',s.Rational(8,3))]),
 (1,[(0,1,'C',-5),(1,2,'C',-s.Rational(160,3)),(2,3,'C',-128),(0,0,'H',s.Rational(2,3)),(1,1,'H',s.Rational(8,3))])]:
 V=[K.zero]*6
 for i,j,typ,c in terms:
  fac=sc(c)*((1-rr)**2/4 if typ=='C' else K.one)
  V=[a+fac*b for a,b in zip(V,get(i,j,typ))]

 from math import comb
 # For R(r)=sum V_j(r) G^(j)(k0), all denominators are (3r+2)^d
 w=(6*r-3)/7;k=s.Rational(3,2)*(1-r);p=s.Poly; Q=s.Rational
 N=45;M=24;Z=p(0,r,domain=q); l1=Q(0)
 for j,obj in enumerate(V):
  if not obj: continue
  v=s.factor(obj.as_expr())
  for d in range(5):
   num=s.cancel(v*(3*r+2)**d)
   if s.denom(num).has(r):continue
   break
  assert d<=3 and s.denom(num).has(r)==False
  pn=p(num*Q(2,7)**d,r,domain=q)
  l1+=sum(abs(z) for z in pn.all_coeffs())
  B=sum((p(w,r,domain=q)**n)*s.binomial(Q(1,2)-d,n) for n in range(N+1))
  G=sum((p(k,r,domain=q)**n)/s.factorial(n)/(n+j+1) for n in range(M+1))
  Z+=pn*B*G
 mean=sum(v*Q(comb(2*n,n),4**n) for (n,),v in Z.terms())
 q0=Q(3,7)
 # |binom(alpha,n)|≤(n+1)^2 for alpha in {1/2,-1/2,-3/2,-5/2}.
 # Consecutive term bound ratio <1/2 from n=N+1 onward.
 assert q0*Q(N+3,N+2)**2<Q(1,2)
 Btail=2*(N+2)**2*q0**(N+1)
 Gtail=Q(3,2)**(M+1)/s.factorial(M+1)/(1-Q(3,2)/(M+2))
 assert (1+q0)/(1-q0)**3 < 8
 err=l1*(5*Btail+8*Gtail)
 out=mean*s.pi*s.sqrt(7)/(16*s.sqrt(2))
 print("ORDER",order,"mean",float(mean),"error",float(err),"R",float(out),flush=True)
 bounds={0:(Q(41182687287,10**11),Q(41182687293,10**11)),1:(Q(-37416629924,10**11),Q(-37416629919,10**11))}
 lo,hi=bounds[order]
 assert lo<mean-err and mean+err<hi
 print("certified exact interval",lo,hi,flush=True)

```

### Minimal old-series failure probe

```python

import sympy as s
y,E,w=s.symbols("y E w")
F=- (3+E*y)*s.sqrt(1-E)*(1+(y-E)/4)**(-s.Rational(5,2))
K=(6+y+E*y)/(4+y-E)
k=s.series(K.subs({y:w*y,E:w*E},simultaneous=True),w,0,4).removeO()-s.Rational(3,2)
f=s.series(F.subs({y:w*y,E:w*E},simultaneous=True),w,0,4).removeO()
N=f*k*k/2
d=lambda t:s.expand(t).coeff(w,3).coeff(y,1).coeff(E,2)
print("delta jet",s.expand(k).coeff(w,1),s.expand(k).coeff(w,2))
print("direct series",d(s.series(N,w,0,4).removeO()))
print("expand first",d(s.series(s.expand(N),w,0,4).removeO()))
print("finite expansion",d(N))
print("square series vs expansion",s.factor(s.series(k*k,w,0,4).removeO().expand().coeff(w,3)),s.factor(s.expand(k*k).coeff(w,3)))

```

### Double-Cauchy comparison

```python

import numpy as np
from numpy.polynomial.legendre import leggauss
t,w=leggauss(96); theta=np.pi/4*(t+1);r=np.sin(theta)**2
P=1+1.5*r
ae=2*np.pi*np.arange(48)/48;ay=2*np.pi*np.arange(64)/64
ee=.125*np.exp(1j*ae);yy=.5*np.exp(1j*ay)
E=ee[None,:,None]/yy[None,None,:]; y=yy[None,None,:]; rr=r[:,None,None]
K=(6+y+E*y)*(1-rr)/(4+y-E)
G=np.expm1(K)/K;J=2*np.exp(K)-G
A=np.sqrt(1-rr*y)*np.sqrt(1+(-E+E*y*rr/2)/P[:,None,None])
F=-(1-rr)**2/4*(3+E*y)*A*(1+(y-E)/4)**(-2.5)*G
H=-.5*A*(1+(y-E)/4)**(-1.5)*J
common=w*np.pi/2*np.sqrt(P)/(8*np.sqrt(2))
ZL=-np.sum(common[:,None]*np.mean(F*y,axis=2),axis=0)
ZM=-np.sum(common[:,None]*np.mean(H,axis=2),axis=0)
l=lambda n:np.mean(ZL*np.exp(-1j*n*ae))/.125**n
m=lambda n:np.mean(ZM*np.exp(-1j*n*ae))/.125**n
R0=16*l(1)+128/3*l(2)-8/3*m(0)
R1=5*l(1)+160/3*l(2)+128*l(3)-2/3*m(0)-8/3*m(1)
print("double Cauchy R0/R1",R0,R1)
assert abs(R0-.15127898236320278)<1e-12 and abs(R1+.1374448845013643)<1e-12

```

Both the characteristic-zero coefficient and interval replay and the independent double-Cauchy control were reproduced in a cold checkout.
