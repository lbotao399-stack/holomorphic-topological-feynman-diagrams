# Erratum: zero-label horizontal Watson term, and corrected reciprocal-axis transition

The fixed rectangular horizontal axis has leading exact coefficient **−61π/54** at ρ^(5/2)e^(−2π/ρ), not −26π/27. Its sign is unchanged. This is a correction to the physical-minus-real-lateral-average flat sector, not the ordinary Borel jump or actual amplitude. The vertical axis coefficient, distinct nonzero-label mixed orbit coefficients, and all zero-a-label corrections are unaffected.

## Source of the missing term

Write active A=(T,A_y), transverse B=(0,B_y), and let the two doubled transverse centers be B,−B, with single active center A (then take the exact sign average). Let t be the single-line simplex weight and v the negative transverse weight. The normalized simplex density is 2 on t,v≥0,t+v≤1. Phase is exp(iKt), K=2π n, n=λT a nonzero integer. If V is the center variance, average over v at fixed t:
`
E[V|t]=|A|² t(1−t)+B_y²[(1−t)−(1−t)²/3].
`
Consequently Re E[V exp(iKt)]=2(|B|²−|A|²)/K². In particular for rectangular horizontal (active a, transverse b) this is −1/(2π²) at n=1, not zero. The first Watson functional is U(H)=15H/8+(3i/2)H_x+H_yy/2 at w0=(−i,0). Here H=H_B and H=H_x=0 at w0, but U=2d_yB_y/3. The missing h² term is exactly the product of U h and the linear variance exponential. Its relative correction is
`
ΔS=(|A|²−|B|²)/T² · (2d_yB_y/3).
`
All earlier X/Y and variance-square calculations for the remaining h² terms remain valid. The physical numerator uses d'=L^(−T)(1,−1), so d'·a=0 and d'·b_source=−1 for all Grams. Thus a zero a-label gives ΔS=0 for every Gram, while a zero b-label, with k=(1,0), gives
`ΔS_h=−2(Q11+2Q12)Q22/(3 det Q).`
The latter corrects the published generic horizontal S_h by simple addition, before applying the old physical prefactor π/(4√λ). In particular the correction is −2/3 for all rectangular Grams. At the equal-diagonal +1/2 shear endpoint, the horizontal magnitude is **11π√t/9**, not 7π√t/9 in the conventions t=√3/2. At the −1/2 endpoint it is unchanged; the zero-a-label third direction is unaffected. The exact equal-norm nominal exceptions have no added term.


The companion [correction register](torus_axis_and_zero_label_audit_notice.md) treats the independent repeated-opposite-label scaling error. The [diagonal axial tie](../torus/diagonal-shell-tie-logarithmic-transition.md) and [general horizontal shear](../torus/horizontal-offdiag-exact-flat-coefficient.md) use the corrected value.
