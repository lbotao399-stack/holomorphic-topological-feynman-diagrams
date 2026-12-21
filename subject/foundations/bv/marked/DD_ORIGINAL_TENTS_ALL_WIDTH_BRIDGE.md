# All finite original Gaussian widths: both actual named DD tent amplitudes are strictly positive

With the original exterior tents f0=tent_(A/2), g=tent_A, original centered old1 Gaussian exp(−(x1/L)^2), and complete native conductance integration, both named compensated DD old cores have the same strict positive active orientation at **every L>0**:
* E−2J: core (N,D,N,D,D,N), DD ears, exterior N,N,D.
* E+2J: core (N,N,D,N,N,N), DD ears, exterior N,N,D.

This extends the previously proved initial and broad intervals, and excludes any genuine width-induced zero/crossover for exactly these labels and exterior profiles. Exterior reversal changes both signs as usual. It is not a universal statement for other DD labels, marker centers, signed exterior profiles, or arbitrary boundary kernels.

## What is bridged and how

Let d=L/A and normalize the physical exterior mass to one (factor 5/48 removed). On physical absolute ratio w=|x1/x0|, the exact normalized tent multiplier is
  G_d(w)= (24/5)∫₀^(1/2) p(x) exp[−(w x/d)^2]dx,
  p(x)=(1−2x)(1−x) for 0≤x≤1/2, zero otherwise.
Write C=(12/5)√π and H_d(w)=wG_d(w)/(C d) for w>0. Equivalently
  H_d(w)=(2/√π)∫₀∞ p(dR/w)e^(−R²)dR.
Hence H_d(w) increases in w and decreases in d, ranging between zero and one. Active E is a positive ratio measure, so E(d)/d decreases in d.

The directed mixed calculation rigorously bounds the same positive inverse-ratio **adverse measure** in every use: after folding the two physical endpoint signs at fixed native shape and absolute ratio, take the positive part detrimental to the named label (including the exact signed Wick factor in that conditional projection), and then multiply by w^−1 and integrate the native law. Call this positive measure η. Its total mass lies below β=7991/10^6 (minus), 7668/10^6 (plus). The adverse physical mixed contribution /d is at most C∫H_d(w)dη(w), containing no interpolation assumption on actual J. The named amplitude /d is therefore at least E(d)/d−2C∫H_d(w)dη(w).

## Directed total and angular tail data

The total minus cap is the previously executed fine native inverse phase replay DD_ORIGINAL_TENTS_MINUS_INVERSE_PHASE_REFINEMENT_REPLAY.js. For plus, DD_ORIGINAL_TENTS_PLUS_EAR_REFINEMENT_REPLAY.js starts from the swapped mandatory-Wick comparator, keeps the tightened conditional phase, and adds the reciprocal ear bounds of DD_INVERSE_RECIPROCAL_NEAR_EQUAL_EAR_CAP.md at physical reciprocal ratios .625, .8125, .9375. This uses 7744 shape boxes and verifies Wick and bare interior bounds 34411/10^7 and 39819/10^7, respectively; sum plus discarded strip 1/4096 is <.007668. In this calculation each subtracted lower reciprocal cap is applied only in the guaranteed physical reciprocal branch and is multiplied by the same mandatory radial residual used on that angle band.

For W≥1 the inverse tail w≥W lies entirely on the physical reciprocal wedge. At a native shape box its reciprocal standardized angle z=1/u satisfies 0≤z≤d_hi/W. Bound inverse-ear magnitude there by c_m z/d_lo, c_m=311/200 bare or 41/25 Wick. The old radial mandatory subtraction factors hold throughout W≥1. The remaining angle integrals use the positive beta-Gaussian forms
  bare: z² / D(z),   Wick: z²(1+z²) / D(z)²,
  D(z) = (1+z²)²−4 q_hi² z² = [z²+1−2q_hi²]²+1−(1−2q_hi²)².
The q sqrt prefactors are separately maximized at the clipped exact critical q²=1/2 (bare) or 1/4 (Wick), as before. Each integral uses 12 monotone-positive subinterval uppers: bound the quadratic-in-z² denominator interval below, take positive numerator at the upper bound where needed, and integrate z² exactly by cubic endpoint difference. No narrow Gaussian difference is subtracted numerically. Directed tail replay DD_ORIGINAL_TENTS_INVERSE_ANGULAR_TAIL_REPLAY.js verifies the following strict interior uppers (times 10^−6), with a further exact 1/2048 added to each for common omitted shape strips:
 W         minus       plus
 5/4       3324        2761
 3/2       2068        1726
 2          937         786
 3          293         247
Tail and total estimates therefore concern one and the same adverse measure η in each label and may be used together.

## Rational positive shell ceiling and lower active endpoints

At fixed d put b=d/W and a=1/(2b). Since the omitted quadratic taper p(bR) is negative only on 1/(2b)<R<1/b with magnitude at most 1/8, integrating the full quadratic exactly gives
  H_d(W) ≤ 1−(3/√π)b+b² + (1/8) erfc(a).
Use Mills' bound erfc(a)≤e^(−a²)/(a√π), prove by inserting R/a≥1 in its tail integral, then use e^(−a²)≤1/(1+a²+a⁴/2+a⁶/6). Directed rational π constants give the implemented upper
  1−(3000/1773)b+b²+[5b/34]/[1+a²+a⁴/2+a⁶/6].
Here √π<1773/1000 and √π>17/10. Cap this at one and enforce nondecreasing upper ceilings H_j along the four cuts by running maximum. Then the whole adverse moment obeys
  ∫H_d dη ≤ H_1 β + Σ_(j=1)^4 (H_(j+1)−H_j) η([W_j,∞)),  H_5=1.
This is a positive shell decomposition, not subtraction of similarly sized signed quadratures. All shell constants are exact rationals.

The fully directed active replay DD_ORIGINAL_TENTS_ALL_WIDTH_BRIDGE_ACTIVE_REPLAY.js applies the finite Beta/actual marker lower of DD_ORIGINAL_TENTS_FINITE_ACTIVE_BETA_CERTIFICATE.md to all dyadic widths j/64 for j=8..32 using the same 128² active boxes and positive binomial truncation 36. It checks each displayed integer active floor under directed arithmetic:
  9343 10253 11109 11915 12675 13390 14064 14700 15298 15862 16394 16896 17369 17815 18236 18633 19009 19364 19700 20017 20318 20603 20873 21129 21373
(all ×10^−6, in ascending width order). Thus each slab [j/64,(j+1)/64] uses the active lower /d at its right endpoint, and the mixed H upper at its left endpoint. Exact rational replay DD_ORIGINAL_TENTS_ALL_WIDTH_BRIDGE_RATIONAL_REPLAY.js verifies strict gap >.001 in E(d)/d−2C∫H_d dη, with minimum numerical display .001683824266. For minus use j=11..31, covering 11/64 through 1/2; plus use j=8..22, covering 1/8 through 23/64>.35.

Earlier exact initial ranges 0<d≤11/64 and 0<d≤1/8 are in DD_ORIGINAL_TENTS_FINITE_ACTIVE_BETA_CERTIFICATE.md. Earlier exact multishell broad ranges d≥1/2 and d≥7/20 are in DD_ORIGINAL_TENTS_MULTISHELL_WIDTH_CERTIFICATE.md. Therefore all finite positive widths are covered without any grid interpolation of the unknown signed response. Restore physical mass 5/48 at the end.


Directed replays: [DD_ORIGINAL_TENTS_PLUS_EAR_REFINEMENT_REPLAY.js](DD_ORIGINAL_TENTS_PLUS_EAR_REFINEMENT_REPLAY.js), [DD_ORIGINAL_TENTS_INVERSE_ANGULAR_TAIL_REPLAY.js](DD_ORIGINAL_TENTS_INVERSE_ANGULAR_TAIL_REPLAY.js), [DD_ORIGINAL_TENTS_ALL_WIDTH_BRIDGE_ACTIVE_REPLAY.js](DD_ORIGINAL_TENTS_ALL_WIDTH_BRIDGE_ACTIVE_REPLAY.js), [DD_ORIGINAL_TENTS_ALL_WIDTH_BRIDGE_RATIONAL_REPLAY.js](DD_ORIGINAL_TENTS_ALL_WIDTH_BRIDGE_RATIONAL_REPLAY.js). The four cold executions reproduced the two adverse bounds, all 25 active endpoint floors, and the rational bridge margins.
