# Broad localization of physical triple-root degeneracy

> **Correction — phase normalization correction (2026-12-21).** The triple-root exclusion claims in this note, including the all-pin monotone-domain closure, are withdrawn pending a corrected phase replay. The independent density results are not affected. The shared phase replay used the same power of the common tilt for four different numerator weights; the required power in term \(j\) is \(1/2-p_j\), with \(p=(2,2,1,0)\). An exact replay of the wrong expression does not certify the original amplitude.


Let b_sh=1.5262191694... be the exact sharp all-pin decreasing-density threshold. In the physical separated domain with b≥b_sh, every zero of multiplicity at least three, if it exists, is confined to
**8/5 < b < 4 and 0 < t < 9/100.**
Any such zero has exactly multiplicity three. In particular the entire unbounded ratio region b≥4 is free of triple zeros for every finite pin; the distant maximum-fold branch cannot change to a minimum fold while it stays there. This statement does not exclude simple finite folds and does not apply below b_sh.

## Why a positive derivative at just one phase is sufficient

Use the normalized source F and G=e^(-xi)F, as in the other four-terminal notes. In the decreasing-density region, if C≤0, the density in the exact squared-endpoint-weight curvature transform is strictly negative, hence G''<0 on the whole real line. If C>0, the density changes sign once from positive to negative: G'' has at most one real zero counted with multiplicity by the signed Laplace transform. The actual differentiated tails give G' negative at both ends. If G' is positive at even one finite phase, it has at least two distinct zeros. The bound on its derivative forces exactly two zeros, both simple; a multiple stationary point would consume another multiplicity. Hence there can be no phase satisfying G=G'=G''=0. A triple zero cannot occur with C≤0, and the multiplicity cap for C>0 is three.

## Exact phase coverage

The two independent replays derive the original finite rectangular weights, put z=1/b, k=t/(1+t), and absorb positive factors 96(1-z)/[b² sqrt(L(0))] and (1-k)^3 into F. In these variables the four weights are polynomials U_j(x,z,k) over the common inverse square root (1-(1+z)kx)^(-1/2). The summed absolute weight bound is 15000, checked from the numerator norms while retaining their positive denominators. The chart z∈[0,82/125] covers all b≥b_sh (z=0 is algebraic only).

1. The first replay proves F_xi(0)-F(0)>0 for every 3/20≤t≤1 on one exact tensor Bernstein chart z∈[0,82/125], k∈[3/23,1/2]. Only the coefficient U_1/2+(x/2-1)U_0 is needed. Truncate the positive binomial tilt at degree 105 and integrate the arcsine moments exactly. Since q=(1+z)k<.83, the rigorous uniform tail bound is below 1/2000. The rational Bernstein minimum exceeds that number (display minimum about .005053, not used for certification). The t=1 edge only bounds the actual t<1 family.
2. The second replay proves F_xi(-1)-F(-1)>0 on three continuous low-pin boxes, covering: b≥4 and 0≤t≤3/20; b_sh≤b≤8/5 and 0≤t≤3/20; and all b≥b_sh and 9/100≤t≤3/20. It uses degree 20 in the tilt and degree 32 in the phase exponential and its first derivative, integrating all powers with exact arcsine and uniform moments. Because q<.22, all combined omitted tails are below 10^(-6), and every signed Bernstein coefficient exceeds that margin. The t=0 edge only bounds actual t>0. The display minima are approximately .079108, .090926, .028390; they are not used as proof bounds.

The integer Bernstein conversion first translates dilates the monomial polynomial on the desired rectangle, then applies the standard binomial degree elevation matrix. Common denominators and binomial lcms retain exact integer tests; no numerical phases, parameter sampling or interpolation are used in the certificates. The proof leaves the compact low-pin hole and the b<b_sh region open.

## Final closure: no triple degeneracy anywhere for b≥b_sh

The compact low-pin hole is also excluded. In the closed algebraic chart 8/5≤b≤4, 0≤t≤9/100 one exact Bernstein calculation proves G(0)>0 and G''(0)<0. Indeed, under the common tilted measure the integrands for these two quantities are U_0 and (2/3)U_2+(2x/3-1)U_1+(x²/3-x+1)U_0. The tilt q<.135. A degree-20 binomial truncation has uniform absolute error below 10^(-6) under the elementary coefficient and weight bounds in the replay; all Bernstein coefficients strictly surpass that margin for the two signed polynomials. The replay passed. At actual pins in this chart C>0 by the constant-curve theorem, so the squared endpoint transform gives the exact one-inflection orientation: G'' is positive at the far left and negative at the far right. If a triple zero existed, it would lie at the unique curvature zero, strictly to the left of zero because G''(0)<0. The derivative G' is maximal at that curvature zero, so a stationary inflection implies G'≤0 everywhere, with strict inequality except at the inflection. A triple zero to the left of zero would then force G(0)<0, a contradiction.

Together the three replay files certify that **no actual finite zero of multiplicity ≥3 exists anywhere in b≥b_sh and 0<t<1**. Consequently every continuous saddle component in that entire region has a fixed strict curvature sign: no maximum fold can become a minimum fold there. A putative connection of the known two orientations must enter b<b_sh. Nothing here excludes triple degeneracy below the density threshold or proves global disconnectedness.


### Exact replays
- [degeneracy_localization_origin_replay.py](hepp_HT_mixed_four_terminal_triple_degeneracy_localization_origin_replay.py)
- [degeneracy_localization_phase_minus_one_replay.py](hepp_HT_mixed_four_terminal_triple_degeneracy_localization_phase_minus_one_replay.py)
- [degeneracy_localization_low_pin_closure_replay.py](hepp_HT_mixed_four_terminal_triple_degeneracy_localization_low_pin_closure_replay.py)
