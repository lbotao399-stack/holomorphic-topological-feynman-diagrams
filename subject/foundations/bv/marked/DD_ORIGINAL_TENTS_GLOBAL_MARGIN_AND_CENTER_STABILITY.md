# Uniform physical margin and width-proportional center stability for the two named DD tents

Take exactly the two true all-width named compensated DD labels, original exterior tents, and the common positive active orientation. Let d=L/A. In the physical normalization that retains the exterior mass 5/48, each original centered amplitude obeys the uniform strict lower
  K_±(L,0) > (1/9600) min(d,1).
Moreover keep everything fixed but replace the old1 Gaussian center by ξ, so its profile is exp[−((x1−ξ)/L)^2]. For every L>0 and |ξ|≤L/25, both actual shifted physical amplitudes satisfy
  K_±(L,ξ) > (1/240000) min(d,1).
These are conservative deterministic lower margins, not asymptotics, and no other label or class of profile is claimed. Reverse the physical exterior parity to reverse the signs if using that convention.

## Uniform centered margin

Temporarily normalize by dividing out 5/48. It suffices to show the lower coefficient (1/1000) min(d,1). On the closed initial ranges d≤11/64 (minus) and d≤1/8 (plus), use the finite active endpoint lower divided by d0 and normalized upper 2(21276/5000)β for adverse mixed response divided by d. The active quotient is decreasing. Use β<.007991 and <.007668 in the respective labels. The exact comparisons leave >.001 in each. The all-width bridge verified >.001 gap in amplitude/d on its full slab families (through d=1/2 minus and d=23/64 plus).

For larger widths, evaluate the prior fixed-shell positive loss comparator twice per label rather than guessing monotonicity of the physical response. For minus at d=.50 and d=.51 the strict absolute normalized margins exceed .00051 and .001 respectively (directed values approximately .000528427 and .001053573). For plus at d=23/64 and .37 they exceed .00037 and .001 (approximately .000788182 and .001438687). Decrease of the *positive loss comparator* extends each verified lower to all larger d. Thus on d∈[.50,.51] or [23/64,.37] respectively it implies .001d, and beyond the subsequent endpoint it implies .001 min(d,1). Restore physical factor 5/48.

## Off-center Gaussian error

The original two tents are even. Global real sign reflection acts simultaneously on both old endpoints. The active/mixed Gaussian laws are centered, the compensated ear sign(y)[f(y+x)−f(y−x)] is invariant under simultaneous reflection, and the Wick factor is also even. Thus after this exact reflection pairing replace a shifted profile by h_a(r)=[e^(−(r−a)^2)+e^(−(r+a)^2)]/2 with a=ξ/L, r≥0. No odd source term is silently discarded in a non-reflection-invariant geometry.

Let f(r)=e^(−r²). The central second-difference representation gives ||h_a−f||_∞ ≤ a² since ||f''||_∞≤2. Its half-line L¹ norm satisfies
  ∫₀∞ |h_a(r)−f(r)|dr ≤ (a²/4)||f''||_(L¹(R)) = a² sqrt(2/e) < (7/8)a².
The half-factor follows from evenness, and the full-line bound is Young's integral inequality with the triangular second-difference kernel of mass a²/2. The exact f'' integral follows from the maximum |f'|=sqrt(2/e) at r=1/sqrt2 and variation on both rays. The strict rational comparison uses e>8/3.

In normalized exterior mass, the pointwise marker difference for ratio w therefore has absolute bound
  min[a², (24/5)(7/8)a² d/w].
The first bound averages the uniform profile error over unit exterior mass. The second uses the variable r=wx/d in the bounded nonnegative tent polynomial and the half-line estimate, without discarding any physical tail in the actual integral.

Let μ_± be the signed physical absolute ratio pushforward before the Gaussian factor and after division by the exterior mass. Its total variation is below 5/126+2·4/20<3/5: the active ratio is positive with total E0=5/126, and each conditional mixed bare/Wick Gaussian total has magnitude ≤2 before multiplication by the positive K law with mass <1/20. Its absolute inverse moment is <7/50. For the active use Cauchy–Schwarz with total 5/126 and the proved active inverse-square bound M_E=(5/24)(1/3+111/1600), yielding <.058. For each folded mixed shape use uniform inverse ear factors 311/200 and 41/25 for bare and Wick (direct at most one). The bare standardized sign mass is ≤q; Wick divided by l Var x has mass ≤(32/25)q; q≤c=|1−2y|. Thus the mixed inverse absolute mass is ≤ (311/200)(.013326+.005923)+(41/25)(32/25)(.003607+.001285) using the directed covariance shape data, and restoring its two copies and adding active gives <.14=7/50. All these bounds concern folded pushforwards, not an unfurled near-pin absolute moment.

These two variation estimates imply normalized shift error <(3/5)a² min(d,1), since (24/5)(7/8)(7/50)=.588<.6. Restoring 5/48 and using |a|≤1/25, the physical error is bounded by (1/10000)min(d,1). Subtract from the centered physical lower to obtain (1/240000)min(d,1). The replay verifies the strict rational constants and the tightened broad endpoints; the all-width bridge replay supplies its previously verified middle gaps.


[Exact directed replay](DD_ORIGINAL_TENTS_GLOBAL_MARGIN_AND_CENTER_STABILITY_REPLAY.js).
