# Complete equal-ratio real-root census for every compact physical time range
This extends the [equal-ratio real-phase profile](FOUR_TERMINAL_EQUAL_RATIO_PHASE_PROFILE.md) using the pinned U polynomial alone, not a density atlas. For every compact I⊂(0,1), there is δ_I>0 such that t∈I and 0<δ=1−1/b<δ_I imply that the entire finite real phase axis has exactly two zeros of H, both simple. Their uniform positive-infinity expansions, including the earlier offsets, remain valid: ρ_left=√2−1 and ρ_right=3 in the coordinate ρ=δξ. This does not claim uniformity as t→1 or outside a small b≈1 strip. No density/source replay is required.

## Uniform exclusion of the other positive-phase scales
Use k=t/(1+t) in a compact subset of (0,1/2), z=1−δ, q=(1+z)k. For ξ>0 put λ=1/ξ and r=δ/λ, and set x=1−λu, xs=1−λv. On the wedge 0≤u≤v≤1/λ, the kernel for G=e^(−ξ)H is exp(−v) and measure λ^(3/2) / [π√u (1−λu)^(3/2)(1−qx)^(3/2)] du dv. The exact polynomial identity already checked in the δ-scale is a bivariate Taylor identity: in (δ, 1−x), U_j has no terms of degree <j and its homogeneous degree-j part is just δ^j L_j(k) (coefficient equality for every u in the substitution x=1−δu proves this). Thus on x≥1/2,
λ^(−j) U_j = r^j L_j(k) + O((δ+λ)(1+r)^j(1+u)^(j+1)),
uniformly in k; finitely many higher terms are bounded by (δ+λu)^(j+1) on this half-wedge. The factors s^j=(1−λv)^j/(1−λu)^j differ from 1 by O(λv), since 0≤s≤1 and x≥1/2. The angular and Jacobian weights differ from their constant limits by O(δ+λu) after pulling out u^−1/2; q stays uniformly below one. Integrating against the dominated wedge gives
λ^(-3/2) G(1/λ) = L(r,k)/[√π(1−2k)^(3/2)] + O((δ+λ)(1+r)^3),
where L=8(k−1)^2(2k−1)^3(r−3)(r²+2r−1). On x<1/2 the original integral is O(λ^(−3)e^(−1/(2λ))) and remains negligible after normalization; likewise extending the leading wedge integral. The constants are uniform for all r≥0, not just bounded r. Outside any fixed disjoint small neighborhoods of √2−1 and 3, |L|/(1+r)^3 is uniformly bounded below (k compact, leading coefficient bounded away from 0). Choose δ and λ small enough; then its sign is inherited. This excludes all other sufficiently large positive phases, including r→0 and r→∞. Within each root neighborhood use the exact fixed-r differentiated wedge expansion from the equal-ratio note, which is uniform in k compact by the same denominator/moment bounds. The nonzero limiting root derivative and opposed face signs give exactly one simple zero in each. The first subleading offsets carry over unchanged.

## Uniform exclusion of the negative-phase axis
For ξ=−σ, σ≥1, write F_j(y)=∫₀¹(ys)^j exp(−ys) ds, V_j(x;z,k)=(−1)^j U_j(x,z,k)/x^j, and w_z(x)=1/[π√(x(1−x))(1−qx)^(3/2)]. The exact pinned jets show all V_j are polynomials and V_0(0)=A, V_1(0)=−2A, V_2(0)=V_3(0)=0 with A=−32(k−1)^2(2k−1)(z−1)=O(δ). Then H(−σ)=Σ∫w_z V_j F_j(σx). Separate A∫w_z(F_0−2F_1). The model integral of x^−1/2(F_0(σx)−2F_1(σx)) over (0,∞) is exactly zero: each term converges absolutely, and scaling followed by s-integration gives 2Γ(j+1/2)σ^−1/2 for its j-th term. Replacing the model by the true weight on [0,1] costs O(1/σ) since w_z−x^−1/2/π=O(√x) near zero, is integrable elsewhere, and |F_j(σx)|≤j!/(σx). Removing the model's x>1 segment also costs O(1/σ). Thus the entire constant pair is O(δ/σ), uniform in k. In the other terms subtract V_j(0); their normalized polynomials differ from the z=1 polynomials by O(δ x), by polynomial divisibility. Changing the physical weight from z to 1 costs O(δ) relative uniformly, since 1−q stays bounded away from zero. The same F_j bound shows |H(−σ;z,k)−H(−σ;1,k)|=O(δ/σ) uniformly.

At z=1 only U_0 survives, and equals 24x²(k−1)^2(2k−1)^2(2kx−1)<0 for x>0. Restricting the integral to x∈[1/4,1/2] gives −σH(−σ;1,k)>c_I>0 for all σ≥1 (use σF_0(σx)=(1−e^(−σx))/x≥(1−e^(−1/4))/x there). Hence no negative far-phase roots survive near equality. On the remaining compact phase interval [−1,1/λ_min] the z=1 integral is strictly negative uniformly and persists for b sufficiently near 1 by continuity. Combined with the high-positive proof this is a whole-axis census independent of any atlas curvature gate.

## Pinned exact jet verification
Regenerate `scaled_u.json` with the procedure in the [0.76 certificate](FOUR_TERMINAL_DISCRIMINANT_SEVENTY_SIX.md) and pass its path to the replay. No numerical density integration. Replay passed.
```python
import sympy as s,json,sys,hashlib
from pathlib import Path
x,z,k,d,u,r=s.symbols('x z k d u r')
raw=Path(sys.argv[1]).read_bytes()
assert hashlib.sha256(raw).hexdigest()=='c181f3112f6b8b165727214f51c9a0273bb06851f09cc71fb8117cb155aeb413'
U=[sum(s.Rational(n,den)*x**i*z**j*k**l for ((i,j,l),n,den) in L) for L in json.loads(raw)]
T=[s.Poly(A.subs({x:1-u*d,z:1-d}),d) for A in U]
K=(k-1)**2*(2*k-1)**3
C=(3,-7,-1,1)
for j,A in enumerate(T):
 assert all(A.nth(i)==0 for i in range(j))
 assert s.factor(A.nth(j)-8*K*C[j])==0
 print('M',j,s.factor(A.nth(j+1)))
assert s.factor(U[0].subs(z,1)-24*x**2*(k-1)**2*(2*k-1)**2*(2*k*x-1))==0
assert all(A.subs(z,1).expand()==0 for A in U[1:])
L0=sum(r**j*A.nth(j) for j,A in enumerate(T))
assert s.factor(L0-8*K*(r-3)*(r*r+2*r-1))==0

V=[]
for j,A in enumerate(U):
 P=s.Poly(A,x)
 assert all(i>=j for (i,),co in P.terms())
 V.append(s.cancel((-1)**j*A/x**j))
C0=[s.factor(A.subs(x,0)) for A in V]
a=-32*(k-1)**2*(2*k-1)*(z-1)
want=[a,-2*a,0,0]
assert all(s.factor(x-y)==0 for x,y in zip(C0,want))
print('exact paired left constants',C0)
```
