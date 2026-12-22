# Entire subcritical joint-corner limiting profile has exactly one simple positive root
This is an exact analytic theorem for limiting J(ρ,η), independent of a density atlas. For **all 0≤η≤1/6**, including η=0 and the critical value, J has exactly one positive simple zero. This extends the earlier census from a neighborhood of the critical value to the entire lower side of the parameter range. Only local transfer at any fixed (positive) limiting phase follows; no physical root census or uniformity as δ→0 and ρ→0 is inferred.

Use r=ρ, a=η+1/2 and h=m1/m0 for the exact Laplace weight from [the local threshold census](FOUR_TERMINAL_JOINT_CORNER_LOCAL_ROOT_CENSUS.md). The zeros of J are exactly zeros of A+2Bh, with h>0 and h′=−Var(u)<0. The exact paired polynomial formula is
A=(4η²+2η)r³−4η²r²+(1−10η−28η²)r+12η²−6η,
B=2ηr³−2ηr²+(1−12η)r+6η−1.

For η>0, A/r increases strictly because rA′−A=4ηr²[(2η+1)r−η]+6η(1−2η)>0: if the square bracket is negative, r<η and its term has magnitude <4η⁴, whereas the last term is ≥4η. Hence A has unique positive zero α (A(0)<0 and A→∞), and A′>0 whenever A≥0. For η=0 use α=0 and A=r.

For 0<r<1, B<0 by affine interpolation in η between B=r−1 at η=0 and B=r(r²−r−3)/3 at η=1/6. For r≥1 and η>0, B″=12ηr−4η>0, B(1)=−6η<0 and B→∞; this gives exactly one zero β>1. If η=0, β=1. At β one has A=2ηβ(β−2η)+1−10η from A−(2η+1)B. For η≤1/10 this is strictly positive as β≥1; for η≥1/10, B(2)=1−10η≤0 gives β≥2, so A(β)≥1−2η−8η²>0. Thus α<β.

To check that B increases throughout the part of (α,β) relevant to the quotient, split η exactly:
- For 0≤η≤3/38, B′≥1−38η/3≥0 by completing a square in its quadratic.
- For 3/38≤η≤1/10, A(1)=1−14η−16η²<0, so A≥0 implies r>1, where B′≥B′(1)=1−10η≥0.
- For 1/10≤η≤1/6, A(3/2)=3/2−57η/4−51η²/2<0, so A≥0 implies r>3/2, where B′≥B′(3/2)=1−9η/2>0.

On (α,β) the threshold A/(−2B) rises strictly from zero to infinity, since A strictly increases while −B is nonincreasing. It must meet h exactly once and transversely; at η=0 the same argument uses h→∞ as r→0. Outside the mixed-sign interval (α,β) the polynomials have the same sign and cannot give a zero since h>0. Thus the positive-to-negative J crossing is unique and simple. Immediate special case at η=0: bracket r+2(r−1)h; the root sits strictly between 0 and 1.

## Exact algebra check

```python
import sympy as s
e,r=s.symbols('e r')
A=(4*e**2+2*e)*r**3-4*e**2*r**2+(1-10*e-28*e**2)*r+12*e**2-6*e
B=2*e*r**3-2*e*r**2+(1-12*e)*r+6*e-1
same=lambda a,b:s.expand(a-b)==0
assert same(r*s.diff(A,r)-A,4*e*r*r*((2*e+1)*r-e)+6*e*(1-2*e))
assert same(A-(2*e+1)*B,2*e*r*(r-2*e)+1-10*e)
assert same(s.diff(B,r),6*e*(r-s.Rational(1,3))**2+1-s.Rational(38,3)*e)
assert same(A.subs(r,1),1-14*e-16*e**2) and A.subs({r:1,e:s.Rational(3,38)})<0
assert same(A.subs(r,s.Rational(3,2)),s.Rational(3,2)-57*e/4-51*e*e/2) and A.subs({r:s.Rational(3,2),e:s.Rational(1,10)})<0
assert same(B.subs(r,2),1-10*e)
assert (1-2*e-8*e*e).subs(e,s.Rational(1,6))>0
print('PASS exact subcritical polynomial identities and barrier endpoints')
```
