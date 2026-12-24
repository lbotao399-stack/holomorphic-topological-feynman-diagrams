# Global positive slopes of the two limiting joint-corner roots
This analytic proof concerns the limiting profile, not the finite-parameter physical density. Both limiting branches move strictly right throughout their domains: the persistent upper root for all η≥0 (one-sided derivative at 0), and the born lower root for all η>1/6. The [preceding near- and far-parameter certificates](FOUR_TERMINAL_JOINT_CORNER_ROOT_MONOTONICITY.md) give upper slopes η∈[1/12,1/2] and both η≥4. Here we close upper ranges [0,1/12] and [1/2,4], and lower range (1/6,4]. No finite-δ slope assertion.

## Wronskian certificate (lower root and low-η upper)
Let S=A+2B h in original η, W=A_ηB−AB_η. At a root with B≠0,
S_η=W/B+2B h_η,
and h_η>0 by the moment covariance. For η>1/6 the polynomial B has exactly two positive roots, the first β_-<1/2 since B(0)>0, B(1/2)=−(η+2)/4<0, B→∞ and Descartes. At β_-,
A=2η β_-(β_−−2η)+1−10η ≤ (1/2)η+1−10η <0.
The initial S is positive by the proven census/log behavior, so its small root is before β_-, and B>0 there. Its phase derivative S_r<0 because it is a simple downward crossing. Exact W>0 throughout r∈[0,1/2], η∈[1/6,4]: use the two η intervals [1/6,1/2] and [1/2,4], splitting r into eight equal intervals j/16→(j+1)/16; minimum exact Bernstein values 149387179/37748736 and 513367/196608. Thus S_η>0 at the lower root, and dr/dη=−S_η/S_r>0.

For η∈[0,1/12], the sole root lies in (0,2) because A,B are both positive at r=2 and the whole subcritical census is already proved. By that census's strict interlacing A and B have B<0 at this root. The single exact Bernstein box [0,2]×[0,1/12] gives W≥9/2. Both terms of S_η=W/B+2B h_η are then negative, while S_r>0 at the upper crossing, giving positive slope. Exact rational bounds at r=2 are A≥35/36 and B≥1/6.

## Upper root on [1/2,4]
Set e=1/η and Sbar=Abar+2Bbar h=S/η². Let a=(2+e)/(2e) and Q=2r(2+e)+6e. Earlier exact moment bounds are (2+e)/Q≤h≤1/(2r) and −9/[2r²(2+e)²]≤h_e≤0, the latter retaining the full scale factor (ae)^−2 in the covariance variance bound. The checker uses each pair of h corner bounds for opposite signs on the two phase faces and all four independent (h,h_e) corners for Sbar_e>0 on:
- η [1/2,1], r [5/2,23/8]; face and directed derivative Bernstein minima 59/2 and 82215/16.
- η [1,2], r [21/8,3]; minima 57653/2048 and 2179729125/524288.
- η [2,4], r [11/4,25/8]; minima 5115/256 and 333518229/65536.

The lower root is excluded by r<1/2 and the upper root is simple with Sbar_r>0 by the global census. Thus dr/de=−Sbar_e/Sbar_r<0, yielding dr/dη>0. The inequalities hold throughout each box; no approximate root is used.

## Standalone exact checker
Python 3 and SymPy, no inputs. The independent exact replay reproduced all signed Bernstein margins.
```python
import sympy as s
from fractions import Fraction as F
from fractions import Fraction
from itertools import product
from math import comb
r,e,u,v=s.symbols('r e u v')
A=4*(r**3-r**2-7*r+3)+e*(2*r**3-10*r-6)+e**2*r
B=e*(2*r**3-2*r**2-12*r+6)+e**2*(r-1)
def bern(P,l,h,x,y):
 l,h,x,y=map(s.Rational,(l,h,x,y))
 pol=s.Poly(P.subs({r:l+(h-l)*u,e:x+(y-x)*v},simultaneous=True),u,v);d=pol.degree_list();co=pol.as_dict()
 return min(sum(co.get((i,j),0)*s.Rational(comb(k,i),comb(d[0],i))*s.Rational(comb(m,j),comb(d[1],j)) for i in range(k+1) for j in range(m+1)) for k,m in product(*(range(n+1) for n in d)))
Q=2*r*(2+e)+6*e
def gates(l,h,x,y):
 x,y=1/s.Rational(y),1/s.Rational(x)
 V=[bern(-P,l,l,x,y) for P in (Q*A+2*(2+e)*B,r*A+B)]+[bern(P,h,h,x,y) for P in (Q*A+2*(2+e)*B,r*A+B)]
 W=[]
 for i,j in product((0,1),repeat=2):
  H=(r*Q if i else 2*r*r*(2+e))*s.diff(B,e)
  W.append(bern((2+e)**2*(r*r*Q*s.diff(A,e)+H)-9*j*Q*B,l,h,x,y))
 return V,W

for x,y,l,h in [('1/2','1','5/2','23/8'),('1','2','21/8','3'),('2','4','11/4','25/8')]:
 V,W=gates(l,h,x,y)
 assert min(V)>0 and min(W)>0
 print(x,y,min(V),min(W))
U=(4*e**2+2*e)*r**3-4*e**2*r**2+(1-10*e-28*e**2)*r+12*e**2-6*e
T=2*e*r**3-2*e*r**2+(1-12*e)*r+6*e-1
W=s.expand(s.diff(U,e)*T-U*s.diff(T,e))
for a,b,ans in [('1/6','1/2',F(149387179,37748736)),('1/2','4',F(513367,196608))]:
 vals=[bern(W,s.Rational(j,16),s.Rational(j+1,16),a,b) for j in range(8)]
 assert min(vals)==ans
assert bern(W,0,2,0,'1/12')==F(9,2)
assert bern(U,2,2,0,'1/12')==F(35,36)
assert bern(T,2,2,0,'1/12')==F(1,6)
print('PASS middle and low slope gates')
```
