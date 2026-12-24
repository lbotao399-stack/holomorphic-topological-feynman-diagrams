# Exact positive scaled root census near the joint corner threshold
This theorem concerns the [limiting joint-corner profile J(ρ,η)](FOUR_TERMINAL_JOINT_EQUAL_RATIO_LATE_TIME_CORNER.md), not a uniform full physical phase census. The polynomials P_j are those of that profile. For η in some neighborhood of 1/6, J has exactly one simple positive ρ zero for η≤1/6, and exactly two simple positive ρ zeros for η>1/6. The extra root has exponentially small ρ as η decreases to 1/6 from above.

## Two-moment reduction and threshold census
Let r=ρ, a=η+1/2, w(u)=e^(−ru)/[√u(u+a)^(3/2)], m_j=∫u^j w, R=∫u/(u+a) w, and h=m1/m0. Integrating the derivatives of u w, u²w, u³w gives R=(m0−2r m1)/3, r m2=3a R/2, and r m3=m2+3a m1/2−3a²R/2. Since the P_j sum is cubic in u, exact substitution gives
πrJ = −(2η+1)m0/4 [A+2Bh],
A=(4η²+2η)r³−4η²r²+(1−10η−28η²)r+12η²−6η,
B=2ηr³−2ηr²+(1−12η)r+6η−1.
Differentiation of the normalized positive measure gives h′=−Var(u)<0, all r>0.

At η=1/6, 9(A+2Bh)=a_1(r)+6r b_1(r)h where a_1=4r³−r²−13r−6 and b_1=r²−r−3. The unique positive zero α of a_1 lies in (2,9/4) by Descartes and endpoint signs. The unique positive zero β of b_1 lies above 9/4. Below α both polynomial signs are negative, above β both positive. In (α,β), a_1>0 strictly increasing and −r b_1>0 strictly decreasing (their derivatives have these signs for r>2), hence a_1/(−6r b_1) strictly increases from zero to infinity, while h strictly decreases. Exactly one intersection, transverse, giving one simple root.

## Persistence and additional root
Choose a uniform small r0>0 so that for η near 1/6 and 0≤r≤r0, A<0, A′<0, B′<0 (at threshold and zero these are all strictly negative). After shrinking the η interval, B(r0)<0. If η≤1/6 then B(0)≤0 and the bracket is negative throughout (0,r0]. If η>1/6, B starts at 6ε>0 and falls through zero once; in its positive interval −A/(2B) increases strictly to infinity while h decreases, and h diverges at zero. Unique transverse small intersection. In the remaining r≥r0 range the earlier simple root persists by the implicit function theorem, with no others: outside a small local interval, threshold signs are strict on any fixed compact set and at sufficiently large r both A and B are uniformly positive (their leading coefficients stay positive and lower ones bounded). Hence shrinking the η interval suffices for the whole limiting positive axis.

## Exponentially small limiting root
Write ε=η−1/6>0. The small root has h=−A/(2B)≥c/ε by B≤6ε. For uniform compact a near 2/3,
m0=2/a+O(r log(1/r)),
m1=log(1/(ar))+log4−2−γ+o(1).
The first estimate follows by the O(u^−2) tail; the second follows by u=a y and subtracting 1/(1+y) from √y/(1+y)^(3/2). The residual is L¹ and has integral log4−2, via primitive 2[atanh√(y/(1+y))−√(y/(1+y))]; the comparison integral is e^(ar)E1(ar)=−log(ar)−γ+o(1). Thus r is already exponentially small in 1/ε. Substitution at the root gives B=6ε+O(r), −A=6η(1−2η)+O(r), so
log(1/(ar))=η(1−2η)/(aε)−log4+2+γ+o(1).
Since η(1−2η)/a=1/6+ε/4+O(ε²), the precise limit is r_small ∼ 6e^(−9/4−γ) exp(−1/(6ε)). This scale illustrates why an unsupplemented argument based on fixed compact positive ρ cannot resolve the double limit ε→0 and δ→0 physically. For any fixed η near threshold its simple limiting roots transfer locally by C¹ convergence, but no root count on the complete physical phase axis or uniform relative error at the small scale is asserted.

## Algebra replay
```python
import sympy as s
E,u,r,m0,m1=s.symbols('E u r m0 m1')
a=E+s.Rational(1,2)
P=[-(2*E+1)*(6*E**2+6*E*u+3*E-u)/2,(28*E**3+48*E**2*u+28*E**2+24*E*u**2+28*E*u+7*E+4*u**2+2*u)/2,-(2*E+2*u+1)*(-2*E**2+4*E*u-E+2*u**2+u)/2,-E*(2*E+2*u+1)**2/2]
R=(m0-2*r*m1)/3
m2=3*a*R/(2*r); m3=(m2+3*a*m1/2-3*a*a*R/2)/r
poly=s.Poly(sum(r**j*p for j,p in enumerate(P)),u)
I=sum(c*[m0,m1,m2,m3][j] for (j,),c in poly.terms())
A=(4*E**2+2*E)*r**3-4*E**2*r**2+(1-10*E-28*E**2)*r+12*E**2-6*E
B=2*E*r**3-2*E*r**2+(1-12*E)*r+6*E-1
assert s.factor(I+(2*E+1)*(A*m0+2*B*m1)/4)==0
print('PASS paired moment reduction')

ee=s.Rational(1,6)
assert s.expand(9*A.subs(E,ee))==4*r**3-r**2-13*r-6
assert s.expand(18*B.subs(E,ee)-6*r*(r*r-r-3))==0
assert (E*(1-2*E)/a).subs(E,ee)==ee
assert s.diff(E*(1-2*E)/a,E).subs(E,ee)==s.Rational(1,4)
print('PASS threshold and exponential constant coefficients')
```
