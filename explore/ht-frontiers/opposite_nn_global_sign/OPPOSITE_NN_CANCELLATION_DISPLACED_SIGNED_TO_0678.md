# Signed reciprocal enclosure extends the actual cancellation NN density to |u|/A≤.678

For the physical cancellation NN label (N,N,N,N,D,N), NN ears and original exterior, calibrated γ=+, the signed density is strictly negative for 0<|u|/A≤339/500=.678. This is a verified extension from .6, not a claim at offset 1 or everywhere. The separately certified far density negative interval starts at 50. Independent midpoint observations at offset 1 remain negative, but they are not a certified sign and are not used in this proof.

## Exact signed ray volume rather than an adverse sample

All new slabs have displacement s=|u|/A≥.6, so the tent cut w≥2s forces reciprocal coordinate v=1/w≤5/6; no direct angular contribution is present in the actual displaced density. Use the calibrated mixed combination from OPPOSITE_NN_CANCELLATION_DISPLACED_TO_THREE_FIFTHS.md. For each reciprocal ray the bare upper retains the exact beta/length primitive and cancellation of geometric 1/a. The true Wick **lower** is refined by integrating the same length primitive construction for power −5/2: for E_{V~Beta(5,3/2)} V(c x²+d)^−5/2 take the 64 positive exact polynomial mass boxes in y=√(1−V), the smallest V in each box, largest D bound there, and evaluate over the shared length interval [1−v_lo,1+v_lo]. For the exponent use
   ∫(c x²+d)^−5/2 dx = x(3d+2c x²)/(3d²(c x²+d)^(3/2)).
Here choose c=(y_upper)², d=a_upper(1−y_lower²), which simultaneously upper-bound the true length precision, with a additionally rounded upward to the matching dyadic table. Multiply by the true old0 Wick prefactor 3u_lo/2. Take maximum of this lower and the previous Jensen lower; the subtraction from the combined bare upper is therefore valid. Crucially retain the **signed** resulting ray upper, not its positive part. For a negative signed ray use the lower geometric prefactor √G·7/22 when multiplying, whereas for positive use the upper √G·8/25. An older nonnegative adverse bound is also available as a fallback. Sum the two rays before applying physical attenuation.

Inside reciprocal v intervals the physical inverse-test integration factor is v p_tent(sv), because the stored ray result is the reciprocal density (not its quotient by v). Avoid any pointwise product overestimate by integrating this weight exactly:
   ∫ v p_tent(sv)dv = (1/2) v²(1−sv)²   up to v=1/(2s).
Beyond that support boundary freeze the primitive. Use exact BigInt endpoints, including a slab-specific cutoff inside a cell. For nonnegative ray upper use this positive volume at the smaller displacement s of the slab. For negative ray upper use the **lower** positive volume at the larger displacement; the product is still a rigorous upper. The same exact volume at the larger displacement is used with the active density lower. Thus bare/Wick and physical cutoff near h=1/(2s) are not flattened into independent large positive corners. This is an integration of the exact weight, not assuming a monotonic signed amplitude in s.

## Negative native shape intervals are retained with a true phase lower

If the complete angular upper at a native shape box is negative, multiply by a lower native mass rather than clipping it. In the established z,y representation let l=z², t=1−l, D=t(1−y)+ly, s₀=√(ly/D), and R_s=(1−y)/(1−ty). The positive native weight is (5/6)y(1−y)²√R_s/[D(1+s₀)] times its phase integral. In the phase parameter u∈[0,1], X=s₀+(1−s₀)u, ξ=t/(1−lX²), C=u[u+(2−u)s₀]/[(1+s₀)X²], and phase density C^(3/2)(2/π)Φ(ξ). Take outward lower corners of the positive prefactor and the positive integrand on 24 phase intervals, omitting the first if needed. The lower for (2/π)Φ(ξ) is
   (14/33) ξ^(3/2) Σ_{k=0}^9 [3 binom(2k,k)/( (2k+3)4^k )] ξ^k,
from the positive power series of Φ′ and 2/π>7/11. If a denominator corner is degenerate or lower mass cannot be positive safely, use zero lower. All lower operations and conversion to the native fixed point are outward-down rounded. For boxes with nonnegative mixed upper retain the established 16-step native phase upper and the older capped whole-shape alternatives. A negative box uses the lower native mass only; in multiplication of signed integer bounds BigInt truncation towards zero gives an upper. Consequently both positive and beneficial negative shape boxes are treated safely.

## Exact finite cover and limitations

In units 10^−9, active floor and signed-mixed upper ceiling (taken in the directions above) are:
   [.600,.620] 1207701 / 602481;
   [.620,.635] 1121664 / 557170;
   [.635,.645] 1068810 / 526281;
   [.645,.655] 1019231 / 507024;
   [.655,.662] 986340 / 488743;
   [.662,.668] 959267 / 476498;
   [.668,.671] 946102 / 466343;
   [.671,.674] 933177 / 461382;
   [.674,.678] 916308 / 456498.
Every active floor exceeds twice its upper strictly. The previous finite domain covers 0<|u|/A≤.6, so all nine slabs extend the density continuously to .678. The companion replay uses outward arithmetic, exact rational tent volumes, 64×128 native shape boxes, 96 reciprocal-angle boxes and 1024 active angle boxes. Full execution takes several minutes because of the Beta ray and signed phase tables. This explicit finite extension does not settle the gap (.678,50), despite suggestive negative midpoint values there. No public writes were made.
Reproducibility audit: the checked replay's nativeLo routine includes the physical native prefactor 5/6, while the common final rational aggregator (shared with upper native boxes) also carries 5/6. For negative signed cells this means the effective lower native weight is smaller by an additional factor 5/6, a conservative weakening of the negative contribution; the table uses precisely this conservative form. The standalone nine-slab replay completed and passed every threshold assertion.
