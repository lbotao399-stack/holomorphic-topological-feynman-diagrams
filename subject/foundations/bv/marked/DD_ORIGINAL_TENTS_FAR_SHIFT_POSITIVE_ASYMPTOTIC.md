# Positive far-ratio coefficient and eventual positivity at arbitrarily displaced Gaussian centers

For each of the two actual named original DD labels, its fully uncut signed log-ratio density has a strictly positive far-positive coefficient:
   g_±(u)=C_{+,±} e^(−2u)+o(e^(−2u)) as u→+∞, with C_{+,±}>1/50.
(This is the large physical ratio w=|x1/x0| endpoint, not the narrow-width Gaussian Mellin endpoint.) Consequently for fixed A,L>0 and center ξ of the old1 Gaussian sent far from the original physical tents,
   K_±(L,ξ) ~ (7√π/3840) C_{+,±} A² L / |ξ|³   as |ξ|→∞,
in physical normalization including 5/48. Both actual labels are therefore positive for sufficiently large |ξ| at each fixed A,L. No explicit far onset or monotonicity in ξ is inferred, and the new statement does not exclude zeros between separate small- and large-center regions.

## Exact active endpoint and directed native mixed upper

Earlier full-native proof DD_UNCUT_FAR_LOG_RATIO_ENDPOINT_EXPANSIONS.md gives the existence and dominated time integration of C_+. Use the standardized folded ratio u=w/d_g, where d_g=√(Var x/Var y)≤1 in the mixed chart, q=|Cov|/√(Var x Var y), and c=|1−2y| so q=d_g c. The standardized positive folded bare and x²-weighted Wick densities have large-u respective coefficients 4q√(1−q²)/π and 16q(1−q²)^(3/2)/π in u^−3. In the unstandardized ratio density multiply these coefficients by d_g². The Wick also carries its actual factor ell=l Var x.

At far ratio, use X=old1 as the radial coordinate at y=0. The compensated folded Gaussian difference yields Gamma shape 2 for bare, shape 3 for Wick, and the two ears both tend to F_m(a) for F_m(a)=E√[Z/(Z+a p)] with Z∼Gamma(m,1), p∼Gamma(4,1). Each ear has a≥1: at reciprocal ratio zero the precision is k0=(2−t)²+1/r, so a=k0 r/(1+t²r)≥1, by 2−t≥t. Thus their sum is bounded by 2F_2(1)=256/231, or by 2F_3(1)=1280/1001 for Wick. Already established domination of the far endpoint makes these inequalities legitimate after complete native conductance integration. Drop the square-root numerator factors only for an upper, and use q d_g²=c d_g³. The adverse upper for minus uses bare on b≥0 and Wick on b<0, and plus uses the reverse. It suffices to bound K*c*d_g³ and K*ell*c*d_g³ on each covariance half; the replay uses the same 128×256 directed positive phase boxes, adding monotone corners of d_g²=t/(t+4ly). The strict upper rationals (times 10^−6) are
                 b≥0    b<0
  K*c*d_g³       9923   4595
  K*ell*c*d_g³    1538    579.
Taking π>25/8 gives elementary directed adverse endpoint upper from bare factor 8 F_2(1)/π and Wick factor 32 F_3(1)/π.

Active can be integrated exactly: d_g=1, paired h law is (5/24)q dq, and at y=0 the precision is 1+h and λ=p/(1+h). Thus the Gamma(2) sum is exactly 2F_2(1), and the active endpoint coefficient is
   (5/24)(4/π)(256/231) ∫₀¹ q² √(1−q²)dq =40/693.
Subtract twice the appropriate directed mixed adverse bound. Both cleared differences strictly exceed 1/50, verified by rational multiplication.

## From far ratio to large centered displacement

Use w=|x1/x0|, positive normalized exterior variable x=|x0|/A≤1/2, d=L/A>0 fixed, a=|ξ|/L. Pair reflection to replace the old1 shifted Gaussian by h_a(u)=[e^(−(u−a)²)+e^(−(u+a)²)]/2 at u=wx/d. The actual signed ratio density is f_±(w)=C_{+,±} w^−3+o(w^−3). The contribution with u<a/2 is bounded by exp(−a²/4) times the finite total variation, uniformly in x. For u≥a/2, change w to u. Then w=ud/x≥ad grows uniformly for x>0, so
   f_±(ud/x) d/x = [C_{+,±}+o(1)] (x/d)² u^−3
with a uniform o(1), and x=0 may be omitted as a measure-zero exterior endpoint. After centering u=a+v, dominated convergence gives a³∫_(a/2)^∞ h_a(u) u^−3 du → √π/2 (the reflected Gaussian is exponentially small). Finally, the normalized exterior second moment is (24/5)∫₀^(1/2)x²(1−2x)(1−x)dx=7/200. Multiply by 5/48, the exterior mass, and note d^−2a^−3=A²L/|ξ|³. This is a true physical displaced-Gaussian asymptotic rather than positivity inferred from sampled centers.


Replays: [DD_ORIGINAL_TENTS_FAR_SHIFT_POSITIVE_ASYMPTOTIC_REPLAY.js](DD_ORIGINAL_TENTS_FAR_SHIFT_POSITIVE_ASYMPTOTIC_REPLAY.js).
