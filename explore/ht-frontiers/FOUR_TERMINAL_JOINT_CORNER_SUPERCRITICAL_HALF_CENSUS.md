# Exact two-root census for limiting joint corner, 1/6<η≤1/2
This is a theorem for the limiting profile J; it uses no physical density atlas. For every η∈(1/6,1/2], the limiting joint positive scaled profile J has precisely two positive simple roots. This broadens the prior open neighborhood of 1/6. Together with the full subcritical result it gives the exact limiting positive-root count on 0≤η≤1/2. No uniform physical phase census implied.

Use the exact reduction in [the local threshold census](FOUR_TERMINAL_JOINT_CORNER_LOCAL_ROOT_CENSUS.md): zeros equal those of A+2Bh, h>0 strictly decreases from infinity at phase r→0+, with
A=(4η²+2η)r³−4η²r²+(1−10η−28η²)r+12η²−6η,
B=2ηr³−2ηr²+(1−12η)r+6η−1.

B has exactly two positive zeros β_-<1/2, β_+>2, by B(0)>0, B(1/2)=−(η+2)/4<0, B(2)=1−10η<0, its positive leading term, and Descartes' rule (two variations). A has exactly one strictly positive zero α: coefficients have one variation for η<1/2, and for η=1/2 remove the zero constant/r factor, with same one variation. Moreover A′ has exactly one positive zero by its positive leading and negative linear and constant coefficients; therefore A′>0 wherever A>0. On [0,1/2], both A′ and B′ are strictly negative: each is a convex quadratic and the endpoint inequalities follow from A′(0)=1−10η−28η²<0, A′(1/2)=−(58η²+17η−2)/2<0, B′(0)=1−12η<0 and B′(1/2)=1−25η/2<0. In particular β_-<α and A≤0 on that initial interval.

For the upper ordering, D=A−(2η+1)B=2ηr(r−2η)+1−10η strictly increases for r≥2. The following rational table gives a trial radius R<β_+. The two B and D entries are exact values at the left and right endpoints of the η interval; B is affine and D concave quadratic in η, so the signs hold throughout that interval.
- η∈[1/6,1/4], R=2: B=(-2/3, -3/2), D=(4/9, 0).
- η∈[1/4,2/5], R=12/5: B=(-67/250, -793/625), D=(39/50, 9/125).
- η∈[2/5,1/2], R=18/7: B=(-101/1715, -160/343), D=(789/1225, 2/49).
Thus A(β_+)=D(β_+)>0, strictly also where trial D=0, and α<β_+. Further A(5/3)=−(736η²+362η−45)/27<0, so α>5/3. Since B′(5/3)=1−2η≥0 and B′ is increasing beyond that point, B′≥0 throughout (α,β_+).

On (0,β_-), B>0 and −A≥0; −A/(2B) strictly increases from a finite nonnegative value to infinity (A′,B′ negative), meeting strictly decreasing h exactly once, transversely. At η=1/2 the initial quotient is zero. On (α,β_+), B<0, A>0; A/(−2B) strictly increases from zero to infinity (A′>0,B′≥0), likewise giving one transverse meeting. On (β_-,α), both A and B are negative; on (β_+,∞) both are positive; no other zeros. At the strict endpoints α,β_-,β_+ the remaining polynomial term is nonzero. This proves two simple roots for the limiting J; signs are negative, positive, negative in phase order.

## Exact polynomial audit

```python
import sympy as s
from fractions import Fraction as F
e,r=s.symbols('e r')
A=(4*e**2+2*e)*r**3-4*e**2*r**2+(1-10*e-28*e**2)*r+12*e**2-6*e
B=2*e*r**3-2*e*r**2+(1-12*e)*r+6*e-1
D=s.expand(A-(2*e+1)*B)
assert s.expand(D-(2*e*r*(r-2*e)+1-10*e))==0
same=lambda x,y:s.expand(x-y)==0
assert same(B.subs(r,s.Rational(1,2)),-(e+2)/4)
assert same(s.diff(A,r).subs(r,s.Rational(1,2)),-(58*e**2+17*e-2)/2)
assert same(s.diff(B,r).subs(r,s.Rational(1,2)),1-25*e/2)
assert same(A.subs(r,s.Rational(5,3)),-(736*e**2+362*e-45)/27)
assert same(s.diff(B,r).subs(r,s.Rational(5,3)),1-2*e)
Q=s.Rational
for lo,hi,R,bs,ds in [
    (Q(1,6),Q(1,4),Q(2),(-Q(2,3),-Q(3,2)),(Q(4,9),Q(0))),
    (Q(1,4),Q(2,5),Q(12,5),(-Q(67,250),-Q(793,625)),(Q(39,50),Q(9,125))),
    (Q(2,5),Q(1,2),Q(18,7),(-Q(101,1715),-Q(160,343)),(Q(789,1225),Q(2,49)))
]:
 assert tuple(B.subs({e:x,r:R}) for x in (lo,hi))==bs and max(bs)<0
 assert tuple(D.subs({e:x,r:R}) for x in (lo,hi))==ds and min(ds)>=0
print('PASS exact supercritical interlacing identities and all rational trial radii')
```
