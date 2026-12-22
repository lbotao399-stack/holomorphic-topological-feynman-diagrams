# Large-rapidity K5 placement signs: a quadratic sector and a polar layer

For a fixed true source and fixed input rotation, the sign of the first nonzero generic v→0 placement term is determined by a single quadratic in signed Cayley projections, independent of every nonpolar exterior angle. In the angular layer approaching a polar exterior angle at rate O(v), the limiting signed score is exactly that of a finite null rotation. This separates the exterior optimization into an exterior-independent quadratic sector and a finite geometric layer; it does not resolve zeros of the quadratic or arbitrary finite boosts.

## Lorentz coordinates and the exterior-independent quadratic

For input point j in the boost frame, use X_0,X_∥,X_⊥ in the unit future hyperboloid, U=X_0+X_∥>0, V=X_0−X_∥>0, UV−X_⊥²=1, b=X_⊥/U, Q=V/U. Exterior axial coordinate is c X_∥'+s X_⊥ with c=cosφ, s=sinφ, where φ is the exterior angle relative boost axis. Use the boost parameter v=e^(−R_boost), so v→0 means large rapidity, not a small rapidity. The boosted components satisfy gives X_0'=(U/v+vV)/2, X_∥'=(U/v−vV)/2. Thus for s≠0,
    (X_0'±X_1')/[(1±c)U/(2v)]
       =1+v²[(1∓c)/(1±c)]Q ±[2vs/(1±c)]b .
Taking logs, l=(1/2)log[(X_0'+X_1')/(X_0'−X_1')]=atanh c+(2v/s)b+O((v/|s|)²) as v/|s|→0, uniformly for fixed source (also on compact source ranges with U,V bounded positively). The apparent divergence of atanh c is a common additive shift and irrelevant to all scores.

Drop the shared positive original carrier, retaining per-mark weight W_i=β_i (P0_i P3_i)^(-1/4)=β_i (X_0'^2−X_1'^2)^(1/4). Its leading factor is sqrt(|s|/(2v)) β_i sqrt(U_i)[1+O(v/|s|)]. For each marker i with other labels j,k, S_i=cosh X_i cosh Y_i−cosh(3Y_i/2), X_i=l_i−(l_j+l_k)/2, Y_i=l_j−l_k. The quadratic is chi_i=[(2b_i−b_j−b_k)^2−5(b_j−b_k)^2]/8. Then
    sum W_i S_i = sqrt(|s|/(2v))·(4v²/s²) [sum β_i sqrt(U_i) chi_i + O(v/|s|)].
Consequently exterior angle has no effect on leading sign if the bracket quadratic is nonzero, even for moving exterior angles with |s|/v→infinity. This is signed score after stripping a positive carrier; no exterior maximization of the absolute original density is implied.

## Polar layer as an exact finite null rotation

Suppose c→1 and s/v→λ finite. Then v(X_0'+X_1')→U, (X_0'−X_1')/v→V−λX_⊥+λ²U/4=[1+(X_⊥−λU/2)^2]/U. Set Z=X_⊥−λU/2. Thus l+log v→log U−(1/2)log(1+Z²) and W→β(1+Z²)^(1/4). This is precisely the Fermi coordinate and marked weight after the finite null rotation U unchanged, X_⊥→Z, V→V−λX_⊥+λ²U/4: it preserves UV−X_⊥² and future sheet. The c→−1 branch is the same under a common axial reversal. Exact polar λ=0 simply shifts every l by a common amount at all v. This layer need not have the generic quadratic sign. At a quadratic or layer sign zero higher orders can matter.

## Univariate right-source reduction

For a=(0,−r,ir), let t=tan(ϕ/2) encode input rotation e^(iϕ). Put P=(1+t²)(1−r²), N_L=(1−r)²+(1+r)²t², N_F=(1+r²)(1+t²)−4rt. Then U0=1, b0=0, U_L=N_L/P, U_F=N_F/P, b_L=4rt/N_L, b_F=−2r(1−t²)/N_F, in Cayley sign convention. Let Y_i=8 N_L²N_F² chi_i, polynomials of degree ≤8, and κ=β(R)/β(H). The generic sign is that of
    Y0 sqrt(P)+κ YL sqrt(N_L)+κ YF sqrt(N_F).
In particular all real finite zeros satisfy the explicit degree≤36 polynomial
    [Y0²P−κ²(YL²N_L+YF²N_F)]²−4κ⁴ YL²YF² N_L N_F=0.
The necessary equation is not sufficient: branch sign checks after squaring and t=∞ separately are needed. This gives an exact one-variable route to optimize input signs for fixed r and κ (and no need to sample exterior angles away from polar layer). No root count/threshold uniqueness is asserted.

## One exact r=.54 finite placement

This shrinks the upper bound on first positive appearance from .55 to strictly below .54 by continuity. At r=27/50, use the existing tuned rotation −2atan u with u=529/12916=(1−r)²/[4(1+r²)] and v=1/1000, z=i. The unrotated finite negative placement follows from the universal right tie proof. At the positive orientation 0.526<g_L/g_F<0.5262 and 0<g_F<.002 exactly. Extreme score lower bounds .1505g² (apex) and .0983g² (far), median score ≥−.6251g² follow from the cosh series for scores. Geometric marker factors d_j=A_j^-1/2(K_j/K0)^1/4 satisfy d_F>1.395 and d_L<.552, and common tip β ratio <.718. Thus normalized signed score >[.1505+.718(1.395·.0983−.552·.6251)]g²W0 = (6043147/5000000000)g²W0>0. This uses no projection optimization or unknown β coefficient. The original full-Haar sign, pointwise no-positive region r≤.328, and all-r≥.55 both signs are separate known results.

Exact single-witness rational checker:
```python
from fractions import Fraction as F
r=F(27,50);u=F(529,12916);v=F(1,1000)
c=(1-u*u)/(1+u*u);ss=2*u/(1+u*u);K0=(1+v*v)**2
def data(a,b):
 D=(1+a)**2+b*b;A=(1-r*r)/D;B=2*b/D;Q=((1-a)**2+b*b)/D
 return A,((1+v*v*Q)**2-(2*v*B)**2)/K0,2*v*B/(1+v*v*Q)
AL,KL,xL=data(-r*c,r*ss);AF,KF,xF=data(r*ss,r*c)
assert xL/xF*(1-xF*xF)>F(526,1000)
assert xL/xF/(1-xL*xL)<F(5262,10000)
assert xF/(1-xF*xF)<F(2,1000)
assert AL>F(329,100) and KL<F(10001,10000)
assert AF<F(5134,10000) and KF>F(9999,10000)
assert F(9999,10000)**2/F(5134,10000)>F(1395,1000)**2
assert F(10001,10000)**2/F(329,100)<F(552,1000)**2
C=(1+r*r)/(1-r*r);er=(1+r)/(1-r);e=er/F(718,1000)**2
assert C*C>(e+1/e)/2
assert F(9,8)/(1-F(3,16)*F(2,1000)**2)-F(1,2)<F(6251,10000)
slo,shi=F(526,1000),F(5262,10000)
assert ((1+slo)/2)**2/2-F(6251,10000)*(1-slo)**2>F(1505,10000)
assert (1-shi/2)**2/2-F(6251,10000)*shi**2>F(983,10000)
m=F(1505,10000)+F(718,1000)*(F(1395,1000)*F(983,10000)-F(552,1000)*F(6251,10000))
assert m==F(6043147,5000000000)>0
```
