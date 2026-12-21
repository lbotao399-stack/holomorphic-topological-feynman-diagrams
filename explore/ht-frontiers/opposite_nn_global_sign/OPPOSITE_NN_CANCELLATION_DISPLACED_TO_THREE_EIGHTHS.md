# The actual cancellation NN density is strictly negative out to |u|/A=3/8

For the original opposite cancellation NN label (N,N,N,N,D,N), NN ears and exterior N,N,D in calibrated γ=+ orientation, the physical density is strictly negative for 0<|u|/A≤3/8. This improves the previously certified finite range .155. The independently exact far negative range starts at |u|/A≥50, so the intermediate gap (3/8,50) remains. The cubic opposite NN label is already globally signed in its separate proof. Here neither a signed witness nor all-offset negativity is inferred.

## Strictly stronger mixed comparison: proven mandatory Wick also in reciprocal chart

Use the same swapped canonical rays and a_σ as in OPPOSITE_NN_CUBIC_ALL_CENTERED_CANCELLATION_PARTIAL.md. The relevant positive mixed branch is the bare-minus-Wick combination. For F₁(a)=F₁(1)E[(1+(a−1)U)^−1/2], U~Beta(4,3/2), the gamma identity F₂=F₁−aF₁′ and its derivative imply
   F₂(a)/F₁(a) ≥ 1+(7/20)min(1,a),
   F₂′(a)/F₁′(a) ≥ (21/20)min(1,a).
To see this, write the first derivative correction as (1/2) E_tilt[aU/(1+(a−1)U)], with tilt weight [1+(a−1)U]^−1/2. The second ratio is (3/2) times the same random factor under tilt U[1+(a−1)U]^−3/2. Each tilted U has mean at least 7/10: relative to weight U^−1/2, both density ratios are increasing powers of U/(1+(a−1)U), so the covariance identity compares them to Beta(7/2,3/2), whose mean is 7/10. The random factor is at least min(1,a)U. This argument is valid for every positive a, not just an expansion near 1.

Apply the first comparison to both summands in the direct ear; their arguments are ≥a_σ/(1+v)^2. Apply the second to the reciprocal ear difference written as the positive integral over radial length s∈[1−v,1+v]; every argument a_σ/s² has the same lower. With B=β−1 (and keeping the physical old0 Wick insertion), the lower mandatory fractions to subtract from the bare ray are thus
   direct: (2B/a_σ)[1+(7/20) min(1,a_σ/(1+v)^2)];
   reciprocal: (21/10) B v² / max(a_σ,(1+v)^2).
Take their positive-part residual; no claim on the net mixed sign at a fixed native shape is needed. This is a real improvement over omitting the entire reciprocal Wick subtraction.

A second improvement is the reciprocal bare ear upper. Its Γ(1) derivative representation weights U by U, giving Beta(5,3/2) of mean 10/13. For each radial length s use the secant upper of the convex inverse-power factor between U=0 and 1:
   [(1−U)s²+a_σ U]^−3/2 ≤(1−U)s^−3+U a_σ^−3/2 .
Integrate on s∈[1−v,1+v] to get the ear difference upper
   (2048/3465) v [(3/13) a_σ/(1−v²)^2+(10/13)a_σ^−1/2].
Use the minimum of this, the exact scalar generic v cap, and all previous available bounds. At the reciprocal endpoint v=1 omit this new secant term. The same pure bare fallback applies whenever an outward angle denominator touches zero. Shape weight p_tent(s_phys/w)/w is handled exactly via the compact cubic maximum of the earlier NN displaced certificate.

## Stronger active reciprocal lower

Retain the exact paired active q measure (5/48)(1+q²)dq and the two precisions b_σ=1+v²±2qv. Differentiate the reciprocal ear in its radial length and multiply by the bare ray factor √(1−q²)/(π b_σ). The b_σ numerator cancels. Tilt U by U as above, then Jensen lower gives the remaining radial-length integrand
   [(3/13)s²+(10/13)b_σ]^−3/2.
The overall factor is (5/(48π)) F₁(1)(8/11) times the integration of (1+q²)√(1−q²) over q and the sum over σ. For each v box, shrink the radial length interval to [1−v_low,1+v_low]. On each of 192 q boxes take the lower prefactor, upper b_σ, and integrate the radial length exactly using s/[d√(cs²+d)] with c=3/13 and d=(10/13)b_σ. This is a rigorous lower, used in the reciprocal angle v≥1/4; use the larger of this and the older Jensen lower. It does not rely on approximation to the mixed shape law. The direct active lower remains unchanged.

## Exact directed finite cover

At each displacement interval use the active lower at the larger endpoint and the nonnegative adverse mixed upper at the smaller one. Values below are directed floors and ceilings in units 10⁻⁶; each active floor is strictly greater than twice its partner adverse ceiling:
   [.155,.18] (22987,9941);
   [.18,.20] (19757,8416);
   [.20,.22] (17023,7408);
   [.22,.24] (14693,6544);
   [.24,.26] (12697,5798);
   [.26,.28] (10980,5150);
   [.28,.30] (9500,4582);
   [.30,.315] (8525,4084);
   [.315,.33] (7650,3750);
   [.33,.34] (7118,3445);
   [.34,.35] (6623,3256);
   [.35,.3575] (6275,3078);
   [.3575,.365] (5946,2952);
   [.365,.37] (5736,2832);
   [.37,.375] (5534,2754).

The companion standalone replay uses 64×128 native shape boxes with the existing 16-step positive phase bound, 64 mixed angle cells per half, and 1024 active angle cells. It checks all rational floor and ceiling assertions. The new Gamma comparisons are used as pointwise interval operations and not as estimated kernel values. The previously replayed interval 0<|u|/A≤.155 joins this entire cover. No GitHub writes or offset extrapolations were made.