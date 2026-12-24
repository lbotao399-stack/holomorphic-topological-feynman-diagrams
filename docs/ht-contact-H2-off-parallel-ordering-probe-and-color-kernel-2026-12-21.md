# Off-parallel H2 angular closure: ordering probe and rank/kernel

This supplements the [four-loop beta closure](ht-contact-H2-off-parallel-angular-channel-gluing-and-exact-beta-closure-2026-12-21.md) using the same normalized fields and orientation.

## A whole-graph ordering distinction at six loops

Append a third scalar piece P'' directly to the hub pair 0,y of the off-parallel graph. Thus N=13 relative vertices (14 total), E=19, L=6. Keep the primitive order direct, base, nested, then hub probe. In the notation above let A be the product of base source A₁B₁C₂ z_(x,1) and nested source A'_2B'_1C'_2 z_(w,2), and B the product with the color assignments reversed: base A₂B₁C₂ z_(x,2), nested A'_1B'_1C'_2 z_(w,1). This is exchange of which off-diagonal channel is assigned to the base versus the actual nested endpoint, on the **same** graph. The isolated nested-then-bare-edge values coincide by exchanging the two holomorphic colors; the conditional functions need not coincide.

Put D=(|Z₁|²−|Z₂|²)/R, T=u_y²/R, and choose for the appended hub piece the balanced traceless source

    P_probe = −A''₂B''₁C''₂ z_(ξ,1) − A''₁B''₁C''₂ z_(ξ,2).

It has exact transfer +(64π^11/15)D. Orientation signs of A and B have the same common scalar prefactor −1024π^20/15. Their J difference on the actual hub is exactly

    J_A−J_B=(8π²/315) D(2T−1),

by exchanging |Z₁|² and |Z₂|² in the explicit beta output. Thus placement order is visible already at separated y, while its bare-edge angular average is zero. Closing with the traceless probe distinguishes it at a full invariant contact: E[D²]=8/35 and E[TD²]=8/315, hence E[D²(2T−1)]=−8/45. The ordered exterior sum on (A−B) P_probe is therefore

    Λ = − 2^24 π^(71/2) / 3189375 ≠ 0.

This is a strict ordering-sensitive angular closure on one fixed graph. The scalar functions themselves are not asserted to be noncommuting operators; the failed operation is exchanging two color channels assigned to distinct terminal differences before doing their shared conditional integration. The extra probe turns that local ordering difference into an exact full contact rather than a mere pointwise discrepancy. Again all individual involved beta shapes converge; the exact replay checks the conditional difference, probe moments, and overall sign and normalization.

## Sharp finite-dimensional conditional color kernel

Normalize each balanced source by multiplying its raw source by −κ_i (and keep its second-arm pair indices 1,2). Thus the isolated transfer labeled (m,e) is +(32π^11/15) M_(me). Apply one normalized base channel (m,e) and one normalized attached channel (a,b) at its midpoint x. The outgoing conditional tensor field is exactly (1024π^22/45) R^−2 times the homogeneous quartic Q_(me;ab) in (Z,bar Z,U), where Q is given by the conditional Gaussian polynomial rule on

    (U−u) Δ_m z_(x,e) [u²δ_(ab)+2 bar z_(x,a)z_(x,b)].

Here use radial powers |x|^−5 |y−x|^−6; each conditional Wick term with ℓ pairs contributes its polynomial τ moment, Gamma(3−ℓ), and R^(ℓ−1) to Q. The factor 1024π^22/45 consists of the normalized base prefactor +16π^9 times the inserted positive source coefficient 32π^11/15 and Gaussian mass 2π²/3; Δ_m includes its own 1/2. The quartic numerator can use only 14 features (U⁴, four U² bar Z_i Z_j monomials, nine bidegree-(2,2) monomials). No identification by R=1 affects rank because the numerator is homogeneous and the denominator common.

This 16-input ordered color map has **exact rank 12**. Its complete four-dimensional kernel is the sum of the following independent subspaces, with explicit coefficient arrays in (me;ab) slots:

    3 δ_(me) A_(ab) − 2 A_(me) δ_(ab)       for each traceless 2×2 A,
    δ_(mb) δ_(ea) − (13/14) δ_(me)δ_(ab)    (one singlet).

The independent exact replay `ht-contact-H2-off-parallel-balanced-conditional-matrix-rank-kernel-replay-2026-12-21.py` populates the complete rational 14×16 matrix by Wick substitution and beta integration, verifies rank 12, and checks these four kernel directions exactly. Thus “keep one trace per piece” is not even dimensionally adequate. The pointwise order difference Q_(21;12)−Q_(12;21) has numerator (8/105)(|Z₁|²−|Z₂|²)(2U²−R), and is **not** in the kernel. Multiplying the physical normalization yields the same conditional difference used by the extra hub probe, after accounting for the signs of the raw sources A,B above. This is a finite exact color-to-angular kernel on one off-parallel step; there is no claim that repeating arbitrary such steps closes on the same 12-dimensional space without additional polynomial moments.