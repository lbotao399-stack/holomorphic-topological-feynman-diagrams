# Holomorphic finite-width zero hypersurface of one named simple physical label

Use the simple rank-seven graph, named original-measure physical D/N assignment, and sparse profiles in NAMED_RANK7_SOURCE_SWITCH_AND_ROOT.md. In particular only sites 0 and 5 have bounded even continuous marker profiles supported in [−δ,δ], equal to one at zero; the other six are fixed bounded continuous even profiles with value one at zero, all with magnitude at most one. Fix A>0 and any 0<δ/A≤10^-138. There is an actual complex zero hypersurface of the complete physical inward lower chain near the previously pinned real root.

Use independent complex parameters μ,z,η and one unknown complex coordinate w. The sources in integrated site order 0,...,7 are

    λ(μ,z,η,w)=(-1,+1,η,-η,-μ+μ z, μ+μ z, -μ z+μ w, -μ z-μ w).

Thus s=μz and v=μw in the even leaf. The passive ear at site 4 continues to carry zero **central-block** hol divergence; its global entry −μ+μz is the shared leaf terminal. The complex parameter η gives two opposite old passive-center source perturbations, with arbitrary phase and no change in the center's active endpoint drives. The local independent domains are

    |μ−1|<1/10,   |z|<1/50,   |η|<10^-127.

There is exactly one zero w=w_δ(μ,z,η) in |w−(1−cube_root 4)|<1/8. It is simple, holomorphic jointly in all three parameters, and lies within 4.4·10^-6 of the holomorphic localized branch w0(z) on that domain. It is not asserted that the finite-width zero is independent of η or μ; the localized branch happens to be independent of them in these coordinates. In original coordinates this gives the graph v=μ w_δ(μ,s/μ,η). The result is a local hypersurface, not a description of other zeros elsewhere.

## Exact factorization and nonzero central multiplier

The hol current and wedge are complex linear/polynomial in the source before any real Gaussian computation. On the full detached low term the original corrected two-block gluing makes the localized coefficient factor as

    K_0(μ,z,η,w) = A(η) E_ref μ³ f(z,w),
    f(z,w)= ½(w−1)³+2−6wz−6z²−2z³.

Here A(η) is the odd central physical marked coefficient (a quartic polynomial in its local source, restricted to η); E_ref is the even leaf normalization with |E_ref|=1/9, with common orientation absorbed in A. The cubic follows from the exact leaf stencil. No explicit evaluation of the off-reference central quartic is assumed.

To bound A away from zero, use at (μ,z,w)=(1,0,0) the earlier original normalized reference |K_0(1,0,0,0)|>1/252. The unclipped Lipschitz version of the fractional column bound gives a localized difference at most (14/15) C_θ |η|<10^-3. Indeed varying η changes just two source entries, and telescoping the seven angular slots gives factor 2h/E=14/15 on the source ball ||λ||_1<E; the same affine bound with no clipping is dominated by the clipped constant C_θ<10^124 (replace conditional clipped Gaussian mass by full mass, omit the extra retained-ratio/affine moment losses, which only reduce the estimate). The d=0 chart is absent by the positive-root marker support. Thus |K_0(1,0,η,0)|>1/504, so since f(0,0)=3/2,

    |A(η)E_ref|>1/756,     |A(η)E_ref μ³|>1/1100.

This lower bound is deliberately conservative and proves nonvanishing for every allowed complex phase of η, not only real directions.

## Complex zero and comparison to the localized branch

Put κ=cube_root 4, w_*=1−κ and r=1/8. For z=0 the three roots are w_* and the two roots at distance sqrt(3)κ>5/2 from it. On the circle |w−w_*|=r, factorization gives

    |f(0,w)| > (r/2)(5/2−r)².

Since κ<8/5, |w|<8/5−1+r. The deformation is bounded by 6|w||z|+6|z|²+2|z|³, so |f(z,w)|>1/4 uniformly on this circle. Rouché gives exactly one localized root w0(z) in the disk, counted with multiplicity. The finite-width error |K_δ−K_0| is <10^-8 on the full parameter box and the closed w disk: source norm is less than six there, the same two-marker separation applies, and C_θ(δ/A)^(23/24)<10^-8. The holomorphic source polynomial and coefficientwise affine bound justify this for complex inputs, not just real signs. Since |K_0|>1/4400 on the circle, Rouché gives exactly one actual root, again counted with multiplicity, so it is simple. The root is holomorphic jointly, for example by the contour formula (2πi)^−1 ∮ w (∂_w K_δ)/K_δ dw on the fixed circle. For real parameters this branch is real by uniqueness and conjugation up to the fixed overall orientation.

For a quantitative bound between the roots, the divided difference

    [f(z,w)−f(z,w')]/(w−w')
      = ½[(w−1)²+(w−1)(w'−1)+(w'−1)²]−6z

has modulus greater than 5/2 throughout the disk (at w=w' interpret it as a derivative). Indeed its difference from (3/2)κ² is bounded by 3κr+(3/2)r²+6|z|, and 3/2<κ<8/5. At the actual zero |K_0|<10^-8; combine the divided difference with the central prefactor >1/1100 to get |wδ−w0|<4.4·10^-6. Independently, differentiating the width error in w costs at most (h/E)2|μ|<1.1 times the same worst error bound, by telescoping the source-linear hol rows. Consequently the actual ∂_w derivative at the zero is bounded away from zero also by direct comparison. The localized surface is not constant in s: w0'(0)=4w_*/κ²≠0 by its cubic.

The checker check_named_rank7_complex_zero_surface.py verifies the exact factorization and rational inequalities. No exact value of the finite-width amplitude or general zero outside this box is claimed; there is no use of an offcenter BV mark as a fixed physical profile.
