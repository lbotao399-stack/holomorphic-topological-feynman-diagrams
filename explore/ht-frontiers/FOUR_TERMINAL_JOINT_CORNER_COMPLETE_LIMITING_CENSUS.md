# Complete supercritical positive-root census for limiting joint corner
This is the exact positive-root census for the limiting joint-corner profile. No density atlas is used. For every η≥1/2, the limiting J has exactly two simple zeros on r=ρ>0, one in (1/16,1/2), the other in (5/2,13/4). Together with the exact [small-supercritical](FOUR_TERMINAL_JOINT_CORNER_SUPERCRITICAL_HALF_CENSUS.md) and [full subcritical](FOUR_TERMINAL_JOINT_CORNER_SUBCRITICAL_CENSUS.md) proofs, this establishes **one simple positive scaled root for 0≤η≤1/6; exactly two simple positive scaled roots for all η>1/6**. This is a limiting profile census, not uniform transfer to the whole physical phase axis.

## Moment corner inequalities
Use a=η+1/2, h=m1/m0 under the normalized measure proportional to e^−ru u^−1/2 (u+a)^−3/2 du. The exact earlier identities imply r h=(1−3R/m0)/2, where R=∫u/(u+a) w≥0 and R≤m1/a. Hence
1/(2r+3/a) ≤ h ≤ 1/(2r).
Also h′=−Var(u) and 0≤−h′≤E[u²]≤3/(4r²). The last upper bound follows by applying the reverse covariance inequality between u² and the decreasing extra weight (u+a)^−3/2 relative to a Gamma(1/2,r) probability; its second moment is 3/(4r²).

Let e=1/η∈(0,2], Abar=A/η² and Bbar=B/η². Both are explicit polynomials in r,e in checker. The zeros of J equal S=Abar+2Bbar h=0. The following exact 20 inequalities establish the roots without relying on polynomial root interlacing far from η=1/2:
1. For 0<r≤1/16, Bbar/e>0, and lower moment bound yields S≥Abar+Bbar/(r+3/(2a))>0, since after clearing positive factors the numerator is [r(2+e)+3e] Abar+(2+e) Bbar. Its exact Bernstein coefficients are all nonnegative and except the first corner coefficient all strictly positive. Thus it is strict away from r=e=0; for a Bernstein tensor any point other than that corner puts positive weight on at least one strictly positive coefficient. Bbar/e has all coefficients strictly positive.
2. For 1/2≤r≤5/2, Abar<0 and r Abar+Bbar<0, whence S<0 by the h upper bound when Bbar≥0 or h>0 otherwise.
3. For r≥13/4, shifted power coefficients in r−13/4 of Abar and Bbar/e are positive on e∈[0,2], so S>0.
4. On each root window apply derivative bounds to S′=Abar′+2Bbar′h+2Bbar h′. After factoring r²>0, its four independent corner values are r² Abar′ + i r Bbar′ −(3/2)j Bbar, i,j∈{0,1}. Exact Bernstein is strictly negative on [1/16,1/2] and strictly positive on [5/2,13/4] at all four corners (bounding h,h′ independently is legitimate for a linear expression). All nonexceptional Bernstein minima across the 20 gates are at least 1821/16384. Thus each root window has exactly one simple root, and the three sign zones exhaust the remainder.

At η→∞, h=1/(2r)+O(1/η) on each compact subinterval of r>0 by the moment squeeze, so S/4=P(r)+C(r)/η+O(η^−2), where P=(r−3)(r²+2r−1) and C=(r⁴+r³−6r²−9r+3)/(2r). Taylor at its simple roots (or use the derivative windows above, uniform for η≥1/2) gives r_left=√2−1−(2√2+1)/(14η)+O(η^−2) and r_right=3−5/(14η)+O(η^−2). The actual normalized phase for finite δ is not asserted in this η→∞ limit.

## Exact standalone rational replay
Python 3 and SymPy, no inputs. A cold independent replay reproduced all 20 exact guards and both first asymptotic corrections.
```python
import sympy as s
from fractions import Fraction as F
from math import comb
from itertools import product
r,e,u,v=s.symbols('r e u v')
A=4*(r**3-r**2-7*r+3)+e*(2*r**3-10*r-6)+e**2*r
B=e*(2*r**3-2*r**2-12*r+6)+e**2*(r-1)
C=s.cancel(B/e)
lo,hi,mid,top=map(s.Rational,('1/16','1/2','5/2','13/4'))
P=[]
for z,l,h in [((r*(2+e)+3*e)*A+(2+e)*B,0,lo),(C,0,lo),(-A,hi,mid),(-r*A-B,hi,mid)]:
 P.append((z,l,h))
for rr,hh,sg in [(lo,hi,-1),(mid,top,1)]:
 for a,b in product((0,1),repeat=2):
  P.append((sg*(r*r*s.diff(A,r)+a*r*s.diff(B,r)-s.Rational(3,2)*b*B),rr,hh))
for z in [A,C]:
 for c in s.Poly(z.subs(r,top+u),u).all_coeffs():
  P.append((c,0,0))
def br(z,l,h,M):
 Q=s.Poly(z.subs({r:l+(h-l)*u,e:v/M},simultaneous=True),u,v)
 a=Q.as_dict();d=Q.degree_list()
 return list(sum(a.get((i,j),0)*s.Rational(comb(k,i),comb(d[0],i))*s.Rational(comb(m,j),comb(d[1],j)) for i in range(k+1) for j in range(m+1)) for k,m in product(*(range(n+1) for n in d)))

V=[br(z,l,h,s.Rational(1,2)) for z,l,h in P]
assert len(V)==20
assert V[0][0]==0 and min(V[0][1:])>0
assert min(min(L) for L in V[1:])==F(1821,16384)
p=(r-3)*(r*r+2*r-1)
c=(r**4+r**3-6*r**2-9*r+3)/(2*r)
assert s.factor(s.diff(A,e).subs(e,0)+s.diff(B,e).subs(e,0)/r-4*c)==0
assert s.simplify((-c/s.diff(p,r)).subs(r,s.sqrt(2)-1)+ (2*s.sqrt(2)+1)/14)==0
assert s.simplify((-c/s.diff(p,r)).subs(r,3)+s.Rational(5,14))==0
print('PASS 20 exact gates, one allowed corner zero, asymptotic offsets')
```
