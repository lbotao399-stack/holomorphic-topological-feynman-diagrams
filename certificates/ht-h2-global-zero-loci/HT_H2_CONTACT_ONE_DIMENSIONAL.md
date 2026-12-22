# One-dimensional reduction of the vertical contact coefficient

Use the projective chart rho=x+z, q=x/rho, h=(y-t)/rho. Put B(q)=q²+(1-q)² and b(q)=sqrt(B(q)); the angular coordinate relation gives
```
log(omega_x+omega_z)=-1/2 log(B(q)+h²).
```
Let C=A+E>0, X(q)=c_0(1-2q), c_0=A²/(1+A²), and W=V_1=X(q)+i(C h+D(q)) with D real affine. The projective density of the homogeneous angular residue coefficient is a finite sum c(q)W^gamma, gamma a half-integer at most -5/2. This follows from the degree-six to degree-eight numerator jet and the star correction, with W as the longitudinal affine variable. Use the transported vertical branch arg W in (-3 pi/2,pi/2).

For mu=gamma+1 the h primitive is W^mu/(i C mu). It holds across the vertical slit because the derivative is tangent, and through the normal origin by uniqueness of the homogeneous half-integer distribution. Integrating by parts against the angular logarithm gives
```
c(q)/(i C mu) integral_{real h} W^mu h/(h²+B(q)) dh.
```
The boundary term vanishes because W^mu decays at least as |h|^(-3/2), even multiplied by the logarithm.

For X>0 the W zero and its positive-imaginary slit map into the upper h half-plane; close below. At h=-i b the residue of h/(h²+B) is 1/2 and the clockwise orientation gives -pi i. For X<0 close above, giving +pi i at h=+i b. The large semicircle integral vanishes by the same power decay. In both cases W at the enclosed pole is X+sgn(X) C b+iD. Its real modulus is at least C/sqrt(2), so the evaluation remains uniformly away from the slit and zero on each side. The total one-dimensional contribution of this projective term is thus
```
integral_0^1 [-sgn(X) pi c(q)/(C mu)]
   [X + sgn(X) C b(q) + iD(q)]^mu dq.
```
Use the indicated branch on each half interval. The function of q has bounded one-sided limits at q=1/2; replacing the value there has no effect.

There is no omitted supported term at the crossing X=0. To check this, express W^mu as enough h derivatives of W^(mu+n) with exponent greater than -1. These derivative identities hold for the homogeneous distributions (same tangent slit and noninteger degree). Transfer the derivatives to the smooth rational function h/(h²+B). The resulting h integral is bounded in X on compact sets, since the local singularity has order strictly less than one and the differentiated rational factor supplies sufficient tails. More explicitly, if the exponent lies in (-1,0), then the absolute local factor is bounded by a constant times |h-h_0|^(mu+n), uniformly for X near zero; if it is nonnegative, ordinary continuity on compact h sets suffices. The result is a locally bounded distribution represented by a function and agrees away from X=0 with the contour computation. It therefore cannot have an additional point mass or its derivatives. This is a calculation in the stipulated vertical slit, not a deformation of a physical Gaussian contour.

## Frozen anchor compiler plan (not executed)

Input: the canonical expanded 15,842-row ASCII signed TSV, SHA-256 9b59041716ee799325247f7e348585701ac9048d8d49357ddce509d3879bab75. At A=1,E=1/2 take C=3/2, s=2q-1, X=-s/2, W=V_1. Reuse the exact rational/master channel recurrence of the existing horizontal anchor compiler and the same literal width expansion:
```
F=N_8 U_1² W²
 -(11/2)N_7(U_2 U_1 W²+V_2 U_1² W)
 +N_6[(143/8)(U_2² W²+V_2² U_1²)+(121/4)U_2 V_2 U_1 W].
```
The common denominator is U_1^(15/2) W^(15/2), and U_1=(-i/4)(1+i s). For each monomial f_{n,k}s^n W^k in either rational/master F polynomial, set gamma=k-15/2, mu=k-13/2, and c(q)=f_{n,k} s^n U_1^(-15/2). The coefficient polynomial has total degree at most twelve; the longitudinal h bound also gives gamma<=-5/2 for the surviving terms. Insert these into the two ordinary one-dimensional integrals above, retaining dq=ds/2 if changing variables. This is distinct from the horizontal compiler's branch-jump integration, which should not be applied here.

For exact transformation of b(q), set z=s+sqrt(1+s²), so s=(z-z^(-1))/2 and b=(z+z^(-1))/(2 sqrt(2)). The two regular intervals become [sqrt(2)-1,1] and [1,sqrt(2)+1]. The integrands are then explicit algebraic functions, and can instead be bounded on the original q intervals with branch-aware complex directed quadrature. For a directed calculation, bound the Euler master independently using its nonsingular integral germ, and combine the rational/master interval results. These one-dimensional integrals are not shown to be algebraic values, so nonvanishing cannot be inferred solely from transcendence of the master. No compiler execution, numerical estimate or physical comparison is asserted here.
