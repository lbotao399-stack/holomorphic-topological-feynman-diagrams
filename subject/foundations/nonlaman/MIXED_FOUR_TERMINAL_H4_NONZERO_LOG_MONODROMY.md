# Certified nonzero local h=4 monodromy of the direct physical divided jump

> **Normalization correction:** The [exact matching-jet erratum](MIXED_FOUR_TERMINAL_H4_MATCHING_JET_ERRATUM.md) corrects the displayed zeroth logarithmic multiplier and value below. The corrected R0 is positive, approximately 0.1512789823632, and the new first coefficient R1 is approximately −0.1374448845014 in this orientation. The strict nonvanishing and the contour argument in this note are unchanged. Use the erratum’s coefficient table and replay; the older numerical table below is historical.

Use beta=1 on one fourth-terminal source arm and d=(a,b,c)=(1,2,3). Write e=h-4 and continue the direct divided lowest jump Delta to h just below 4 along its physical cut. In the onset v=1/U formula put y=v-3, u=1-theta, and r=u/y. Then 0<=r<=1 in the endpoint region y>0 small (because v starts at V=3+u). Let epsilon=3+e, E=e/y, P0=1+3r/2, c_*=1/sqrt(2), and
K=(6+y+Ey)(1-r)/(4+y-E).
The exterior differential densities for C and already differentiated Kprime, written with dy in increasing orientation, are F(y,E;r) and H(y,E;r)/y below. The physical v path runs from +infinity to V, hence each actual endpoint contribution is **minus** the increasing dy integral used in the checker. With this explicit convention,
F=−(3+Ey)c_*(1-r)^(3/2)r^(-1/2) sqrt(1-yr) sqrt(P0-E+Eyr/2) (4+y-E)^(-5/2) G(K),
H=−c_*/2 (1-r)^(-1/2)r^(-1/2) sqrt(1-yr) sqrt(P0-E+Eyr/2) (4+y-E)^(-3/2) J(K),
where G(z)=(exp(z)-1)/z and J=G+2zG'. The complement of this endpoint neighborhood is analytic at e=0 on the direct branch, by uniform separation of q_+ and p from its v path. Both functions F,H are analytic in (y,E) in a fixed polydisk at zero, with Taylor coefficient bounds uniform in r after extracting the explicit integrable endpoint factors.

## Actual convergent logarithm, not just a local blow-up prediction

For negative e, split the integral at y=-Me with fixed large M. On the inner part use y=-e z, 0<=z<=M, so E=-1/z. In F the square roots and denominators combine to an analytic integrand in e with O(z^2) at z=0 (or better); in H the corresponding order is O(z), and the dz/z measure is harmless. The phase is bounded and analytic there, and coefficients are dominated uniformly for complex small e. Thus this inner part produces an analytic function of e (with the explicit factor -e for C). On the outer portion use the convergent polydisk expansion; each monomial y^m E^n integrates exactly, giving analytic terms plus log(-e) only for n=m+1 in C and n=m in Kprime. All coefficient series and the integrated terms converge locally normally after fixing M large and the upper y cutoff small. For example the absolute bounds for nonlog lower-end contributions use M^{-n} with M inverse smaller than the E radius, while upper-end contributions use e/y_cutoff in that same polydisk; m is controlled by the y radius. The log coefficients themselves are the Taylor diagonals of the two-variable functions and converge for small e. This identity along real e<0 extends holomorphically to a slit neighborhood and gives its actual local monodromy.

Writing the increasing-orientation integrals as C_up=analytic+log(-e) sum L_n e^n and Kprime_up=analytic+log(-e) sum M_n e^n, we get L_n=-integral_r [y^(n-1) E^n]F (n>=1), M_n=-integral_r [y^n E^n]H. The increasing-orientation jump combination therefore has log coefficient at zero
R0=16 L1+(128/3)L2−(8/3)M0.
Terms from differentiating the logarithm without retaining a logarithm are meromorphic/single-valued and are not discarded in the underlying jump. The genuine once-counterclockwise h=4 defect of physical Delta is **minus** 2*pi*i times the increasing-orientation holomorphic log coefficient function. This is a physical divided-branch difference since Delta itself is the divided first-cut difference.

## Exact sign replay

Put k0=3(1-r)/2. After extracting c_* sqrt(P0)/(8 sqrt(r(1-r))) from the log coefficient, its four multipliers of G^(j)(k0), j=0,1,2,3, are:
- -(3780r^5−12015r^4+4734r^3+10981r^2−3164r−1116)/(96(3r+2)^2)
- (r−1)(1512r^5−2655r^4−558r^3+3517r^2+1540r−156)/(32(3r+2)^2)
- -3(r−1)^4(36r^2+99r+34)/(32(3r+2))
- 9(r−1)^5/32.

The first exact block computes those polynomials only from the local series. The second evaluates their arcsine mean rigorously: extract the common positive pi*sqrt(7)/(16sqrt(2)), set w=(6r−3)/7, use the binomial series at |w|<=3/7 and the positive Taylor series G^(j)(k)=sum k^n/[n!(n+j+1)]. Arcsine moments are exact rationals. For exponents -3/2,-1/2,1/2, absolute binomial coefficients are at most n+1, giving the printed uniform tail bounds. The resulting normalized mean has certified rational lower 17/100 and upper 18/100, with actual interval radius less than 2.19e-8. Numerical display R0_up=+0.06473982131787824, so R0_physical=−0.06473982131787824. In particular the log monodromy defect is nonzero. This note does not infer independence from the older branch span merely from a nonzero local coefficient.

```python
import sympy as s
y,E,r=s.symbols('y E r'); P=1+s.Rational(3,2)*r
G=s.symbols('G:4'); k0=s.Rational(3,2)*(1-r)
K=(6+y+E*y)*(1-r)/(4+y-E)
F=-(3+E*y)*s.sqrt(1-y*r)*s.sqrt(1+(-E+E*y*r/2)/P)*(1+(y-E)/4)**(-s.Rational(5,2))
# Eval derivative via finite jets and placeholder series.
def ev(z):return z.subs({E:0,y:0}).expand()
def Cauchy1(iy,ie):
 u=s.symbols('u')
 k=s.series(K.subs(y,u*y).subs(E,u*E),u,0,iy+ie+1).removeO()-k0
 f=s.series(F.subs(y,u*y).subs(E,u*E),u,0,iy+ie+1).removeO()
 tt=s.series(f*sum(G[j]*k**j/s.factorial(j) for j in range(4)),u,0,iy+ie+1).removeO().coeff(u,iy+ie).expand().coeff(y,iy).coeff(E,ie)
 return s.factor(tt)
CE=Cauchy1(0,1); CyEE=Cauchy1(1,2); H0=-(G[0]+2*k0*G[1])/2
R=s.factor((1-r)**2/4*(-16*CE-s.Rational(128,3)*CyEE)+s.Rational(8,3)*H0)
print('CE',CE);print('CyEE',CyEE)
for gi in G:print(gi, s.factor(s.diff(R,gi)))

```

```python
import sympy as s
from math import comb
r=s.symbols('r');p=s.Poly; Q=s.Rational
w=(6*r-3)/7; k=Q(3,2)*(1-r)
N=32; M=22
P=[
 p(-(3780*r**5-12015*r**4+4734*r**3+10981*r**2-3164*r-1116)*Q(4,49*96),r),
 p((r-1)*(1512*r**5-2655*r**4-558*r**3+3517*r**2+1540*r-156)*Q(4,49*32),r),
 p(-3*(r-1)**4*(36*r**2+99*r+34)*Q(2,7*32),r),
 p(9*(r-1)**5*Q(1,32),r)]
A=[Q(-3,2),Q(-3,2),Q(-1,2),Q(1,2)]
Z=p(0,r)
for j in range(4):
 B=sum((p(w,r)**n)*s.binomial(A[j],n) for n in range(N+1))
 G=sum((p(k,r)**n)/s.factorial(n)/(n+j+1) for n in range(M+1))
 Z+=P[j]*B*G
mean=sum(v*Q(comb(2*n, n),4**n) for (n,),v in Z.terms())
q=Q(3,7)
Btail=(N+2)*q**(N+1)/(1-q)+q**(N+2)/(1-q)**2
Gtail=Q(3,2)**(M+1)/s.factorial(M+1)/(1-Q(3,2)/(M+2))
# |G|<5, |binomial polynom| <= (1-q)^-2 < 4.
err=sum(sum(abs(v) for v in zz.all_coeffs()) for zz in P)*(5*Btail+4*Gtail)
assert mean-err>Q(17,100) and mean+err<Q(18,100)
print(float(mean),float(err),float(mean*s.pi*s.sqrt(7)/(16*s.sqrt(2))))

```
