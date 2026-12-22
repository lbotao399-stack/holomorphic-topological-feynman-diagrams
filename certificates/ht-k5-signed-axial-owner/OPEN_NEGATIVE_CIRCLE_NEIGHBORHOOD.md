# Explicit asymmetric neighborhood of the negative mode-one circle mean

Use the fixed template and original signed circular mean in COMMON_CIRCLE_ORIENTATION_MOMENT.md. The single authorized directed run of evaluate_fixed_circle_k1.py, source SHA-256 302db7398aef30dfb76ebdf931f532538591c7cfc053d87ab9a669cf6eb700e3, gave the outward printed unphased intervals
    outer mark each: [-.0000637439650445065764620, -.0000637439650445065764619];
    middle mark:     [ .0000020793311037274924069,  .0000020793311037274952735].
The exact sum of the three upper decimal endpoints is less than -.000125. We prove the same strict sign for an open neighborhood including independent radii and asymmetry perturbations. No new angle computation is used.

## Uniform original-template bound on total positive monomial magnitudes

On the unperturbed circle all Poincare radii are below .751. Thus exp of the hyperbolic distance from the disk origin is below 7.04; the axial Fermi coordinate is 1-Lipschitz and zero at the origin, so exp|s_j|<7.04 as well. Each of the six signed axial exponential terms in a fixed mark has tilt coefficient absolute sum 3. Its tilt magnitude is therefore below (7.04)^3<350.

The exact centered marked product before tilting has P0P3 powers d_j with sum 7/2, and P0P3<=1/4 at every point, so that factor is at most 1/128. One can bound the original P5 triple much better than a uniform cube of a worst Poisson value. In the unrotated template, one base vertex at (t_0,h) is within true hyperbolic distance cosh(t_0)h of (t_0,0), which is the exact disk-origin antipode of the apex. At e^h=101/100, tanh(t_0)=24/25, the distance is less than (25/7)(1/100)=1/28. This displacement bound persists at every common rotation. For any ideal anchor, its normalized Poisson factors at two origin-antipodal points have product at most 1/4: from the original disk formula the product is
    (1-r^2)^2 / [4((1+r^2)^2-4r^2 cos^2(theta))] <= 1/4,
for their common Poincare radius r and the angle theta relative to the chosen anchor. Since log P5 is 1-Lipschitz, the apex and that base have P5 product at most e^(1/28)/4 < .26. The last inequality follows already from e^x<=1/(1-x). The third P5 is below 7.04/2=3.52.

Also f_1(D)/pi<=exp(D/2)/16<7.04/16, because J_1(m) decreases in m, J_1(0)=pi/16, and every true side distance is at most the sum of the endpoints' origin distances. Summing absolute score coefficients gives 2 per mark, so 6 total. With the common physical normalization and true phase removed exactly as in the directed mark outputs, the sum of all absolute positive monomials at every original circle angle is therefore less than

    6 * 350 * .26 * 3.52 * (1/128) * (7.04/16) < 7.

## Hyperbolic perturbation

Move each of the three labelled template points independently by true hyperbolic distance at most epsilon=1/1000000, then rotate the new triangle by the same common angle around the unchanged disk origin. The perturbation distances are unchanged by this rotation. For every angle, the total Poisson exponent of each original monomial is 10, and every log P anchor is 1-Lipschitz in its point. Thus the monomial's positive profile ratio is between exp(-10 epsilon) and exp(10 epsilon). Each mark distance changes by at most 2 epsilon. The original beta estimate 0<=partial_D log f_1(D)<=2 gives a further factor between exp(-4 epsilon) and exp(4 epsilon). For completeness, write m=exp(-2D), J_k=integral_0^1 w^(2k) sqrt[(1-w^2)(1-m w^2)] dw. Then
    partial_D J_k = m integral_0^1 w^(2k+2) sqrt(1-w^2)/sqrt(1-mw^2) dw.
Integrating the derivative of w^(2k+1) sqrt[(1-w^2)(1-mw^2)] shows that (2k+1)J_k is the sum of this nonnegative derivative and
    integral_0^1 w^(2k+2) sqrt(1-mw^2)/sqrt(1-w^2) dw.
The latter is at least the former because 1-mw^2>=m(1-w^2). This proves partial_D log J_k <= k+1/2 and the stated f_1=e^(D/2)J_1 estimate. It holds down to D=0 by dominated continuity (the integrals are finite there), and hence on all intervening side distances. The same statement applies to f_1/pi.

Therefore, before the common positive phase, the change in the signed score at any angle is bounded in absolute value by

    7 (exp(14 epsilon)-1)
      <= 7 * (14 epsilon)/(1-14 epsilon) < .000099.

This uniform bound applies to the normalized whole circular mean as well. The perturbed mean before phase is thus less than -0.000026. Its new actual true phase exp[-2 L_true] is positive and constant over its own circle, preserving strict negativity. Independent point perturbations change radii, distances, and all relative asymmetries, so this genuinely supplies a quantitative open family, not merely a global rotation of one shape. The claim is only for the mode-one circular mean at the stated fixed origin, not the full Haar placement integral, an integrated mass lower on the whole manifold, or any numerical debit.
