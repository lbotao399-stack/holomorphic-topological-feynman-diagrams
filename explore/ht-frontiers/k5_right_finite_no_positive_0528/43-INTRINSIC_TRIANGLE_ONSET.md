# The three shape coordinates exhaust all near-right scalene deformations

This clarifies geometry for the actual three-source mode-one K5 prephase Haar observable in the hyperbolic disk. It does not concern configurations with extra source points or extra non-geometric parameters.

## Exact isometric identification and Haar covariance

Given any ordered noncollinear disk triple (a_0,a_+,a_-), apply the orientation-preserving disk isometry z↦(z−a_0)/(1−conj(a_0)z), then a rotation by minus the midpoint of the two ray arguments (choose their nonreflex opening). The resulting source is exactly
    (0,(r+e)e^(iγ),(r−e)e^(−iγ))
on one orientation sheet, and the reflected form on the other. Here γ is half the true opening since the disk is conformal, r±e are the two recentered disk radii. Reflection identifies the two sheets for the signed scalar and its positive part. A disk isometry fixing the three labeled noncollinear vertices is the identity, so no continuous shape freedom is left after these three isometry degrees of freedom.

This reduction transports the actual prephase Haar integral and its positive part, not just the local score. In the original ordered ideal-boundary coordinates ζ_−,ζ_5,ζ_+, the measure multiplier is a fixed constant times
    |ζ_+−ζ_-|³ |ζ_+−ζ_5|² |ζ_-−ζ_5|² dω_+ dω_- dω_5.
Indeed ζ_±=exp(i(θ±α)), ζ_5=exp(i(θ+α−2b)); the three chords give the original sin³α sin²b sin²(α−b), and the angular change has constant absolute Jacobian 4. The triangle 0<b<α<π is precisely one labeled cyclic ordering. For a disk Möbius isometry g, write J_i=|g′(ζ_i)|. The exact chord identity is |gζ_i−gζ_j|=|ζ_i−ζ_j|√(J_i J_j), and d(gω_i)=J_i dω_i in absolute value. Thus the measure transforms with weights J_+^(7/2) J_-^(7/2) J_5^3. Every original signed Poisson row has exactly these TOTAL exponents at the three boundary anchors: axial exponents sum to (4+5+5)/4=7/2 because the signed tilt powers sum to zero, spectator exponent is 1 at each of the three source vertices, totaling 3. The source factors are the true Poisson powers, including the marked deficit already present in the exact carrier. Since P_(g a)(gζ)=P_a(ζ)/J_i, the covariance cancels exactly row by row. The beta factors depend on intrinsic opposite-side lengths and stay fixed. Orientation-preserving isometries preserve the ordered chamber; for a reflection, reverse the boundary cyclic order and swap the two axial anchors, which exactly preserves all rows (ℓ↦−ℓ) and the measure. All transformed multiplicative factors are positive and common where needed, so the positive-part integral transforms identically, not just the signed sum. This proves exact source-shape invariance for this pinned measure. It also shows that in the explicit carrier conventions no dependence on the arbitrary location of the apex survives.

## Intrinsic dimension, rank, and local symmetry wall

Let R_±=d(a_0,a_±), H=d(a_+,a_-). Exactly
    R_±=2 atanh(r±e),
    cosh H=cosh R_+ cosh R_-−sinh R_+ sinh R_- cos(2γ).
The inverse uses r±e=tanh(R_±/2) and the arccos of the hyperbolic cosine law. In a nondegenerate triangle, ∂γ H=2 sinh R_+ sinh R_- sin(2γ)/sinh H>0. The determinant for (R_+,R_-) against (r,e) is −8/[(1−(r+e)²)(1−(r−e)²)], so (r,e,γ) and the three side distances are analytic local coordinates for exactly the same three-dimensional shape space. On the raw six-dimensional ordered disk source coordinates this shape map has rank three; its kernel is precisely the three isometry directions, as follows also from the explicit local canonical section. Orientation sheet is discrete, not a fourth shape variable.

The right source has a unique longest side H, so for unordered nearby shapes the opposite apex can be chosen intrinsically. The only residual local permutation is exchange of the two tips, which sends e→−e and fixes r,γ. The scalar signed and positive Haar quantities are symmetric under relabeling (the three marked rows are summed with their opposite markers, and the spectator product is symmetric). Thus the unordered local quotient is the e-reflection half-space; equal legs are its fixed wall. On labeled shapes the two angular threshold families exchange there. Their cusp is the lower envelope of two analytic branches, not an extra continuous geometric degree of freedom.

## Full shape rank of the generalized onset

Use the already verified jointly analytic thresholds r_±(γ,e) and their exact derivative data. The intrinsic common detuning and signed half splitting are
    s=r−(r_++r_-)/2,
    σ=(r_+−r_-)/2.
At the right critical source, ds=dr−r_c'(π/4)dγ, dσ=c de, with r_c'<0 and c>0 nonzero. They are independent; the map to (s,σ) has rank two on all three shape directions, with one-dimensional common tangent \(de=0, dr=r_c' dγ\). Pulled back to the six raw coordinates it still has rank two, and kernel dimension four (three isometry directions plus the lift of this common shape tangent). Equivalently the phase-free leading susceptibility tensor retains one positive, one negative and one null direction on the shape quotient, with the three additional null directions coming solely from isometries before quotienting.

At the critical point an entirely intrinsic differential expression is
    ds = a_R (dR_+ + dR_-) + a_H dH,
    dσ = a_E (dR_+ − dR_-),
    a_R=(1−r_*²)/4 + r_c'(π/4)/(2T_*),
    a_H=−r_c'(π/4)/H_γ,
    a_E=c(1−r_*²)/4.
This follows from differentiating the cosine law at γ=π/4 and the two radial transformations. Directed intervals are −.009924<a_R<−.009920, .216877<a_H<.216882, and .225598<a_E<.225601, so both normal covectors are explicit in true side units.

Thus the previously derived two-lobe law is a full local statement for ALL actual scalene disk triangle deformations up to source isometry:
    I_+ = C_1(s,σ,γ)(s−σ)_+^(9/2) + C_2(s,σ,γ)(s+σ)_+^(9/2),
with analytic positive prefactors, exchanged by tip swap. An external common positive analytic phase, if used, merely multiplies the coefficients and not rank, edge order, or normalized susceptibility. Along any analytic source path that enters at least one edge transversely, a positive contribution has exponent 9/2 in path parameter. More precisely if an entering analytic detuning has leading positive Taylor coefficient at order m, that branch contributes order 9m/2; the earliest such nonzero contribution wins because coefficients are positive. This distinction rules out claiming 9/2 in an arbitrary tangent reparametrization. No statement about remote shapes or extra geometric dimensions follows.

## Exact scalar guard for intrinsic covectors


Replay the intrinsic covector arithmetic with `python 44-check-intrinsic-shape.py`. The statement concerns transverse directions entering an active lobe; an inactive one-sided path need not have positive mass.
