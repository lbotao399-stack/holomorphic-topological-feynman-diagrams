# Uniform shifted-pole sign at epsilon-scale near-antipodal escape

Fix a finite labelled Poincare point x, a finite integer k>=0, and fixed comparable radial constants c_y,c_z>0. Let
    r_y=1-c_y epsilon,   r_z=1-c_z epsilon,
and let the separation of the two escape origin rays be delta=pi+kappa epsilon, with |kappa|<=K for an arbitrary fixed finite K. The first escape y is directed toward P3 at reference angle zero. Apply the actual common rotation angle phi, original centered folded profiles W=(P0P3)^(5/4)P5, and original mark B_i=sqrt(cosh t_i) f_k(D_i), f_k(D)=exp(D/2) J_k(exp(-2D)). Let F be the unphased regular A-E integrand with the same common positive physical constants stripped as in [generic and normalization notes](GENERIC_AND_NORMALIZATION.md). The original true phase exp[-(k+1)L_true] is positive and independent of phi.

Uniformly for |kappa|<=K, epsilon times the normalized original prephase circular mean tends to a strictly negative function of kappa. In particular the normalized phased circular mean is negative for sufficiently small epsilon, with a threshold uniform on this compact kappa interval. This does not assume a placement-independent sign.

## Uniform pole powers

Use two fixed small arcs near angles 0 and pi, containing both near-coincident axial alignments once epsilon K is small. In the zero arc put phi=epsilon u. The hot anchor denominators at y,z satisfy, uniformly on their growing rescaled domains,
    |1-r_y exp(i phi)|^2 >= C epsilon^2 (c_y^2+u^2),
    |1-r_z exp(i(phi+kappa epsilon))|^2
        >= C epsilon^2 (c_z^2+(u+kappa)^2),
where C>0 is independent of bounded kappa and small epsilon. These are the elementary trigonometric bounds using |1-r exp(i theta)|^2=(1-r)^2+4r sin^2(theta/2). Nonaligned factors at each escape are O(epsilon) uniformly. For each original positive Poisson monomial let S be the total of the two escaping-site exponents and p_y,p_z the two local hot exponents. On the rescaled arc the profile is bounded by
    C epsilon^(S-2p_y-2p_z) /
          [(c_y^2+u^2)^p_y (c_z^2+(u+kappa)^2)^p_z].
Because the two exponents are each at least 1/2 and bounded kappa shifts preserve uniform comparability with 1+u^2, the rescaled angular factor is uniformly integrable. Including the angular jacobian gives arc mass O(epsilon^(S-2(p_y+p_z)+1)).

At the finite mark x, S=7. Exactly one original -E monomial aligns exponent two at both opposite axial poles, so p_y+p_z=4. Its arc profile mass is O(1) and its true opposite f_k(D_yz) is O(epsilon^-1). All original A terms have p_y+p_z<=7/2, because their two escaping tilt exponents differ by at most two, and the remaining E term is subleading. These finite-mark terms have arc mass O(1) or less after their true side factor. At either escaping mark S=13/2 and p_y+p_z<=7/2 (the marked hot exponent is at most 3/2). Its opposite side connects an escape with the fixed finite point, so f_k=O(epsilon^-1/2), giving total arc mass O(1) or less. Multiplication by the outer epsilon makes all these terms vanish uniformly.

Outside these paired arcs the possible P5 alignments remain well separated from the other escape's anchor alignments. The original P5 exponent is one, so the one-pole bounds of the generic two-escape estimate make them subleading even before multiplication by epsilon. Between all pole arcs both escape profiles are nonaligned. No subleading contribution can retain a signed epsilon^-1 term.

## Shifted axial-pole limit with the actual beta weight

On any bounded u interval the original two leading-profile factors, uniformly for bounded kappa, converge after their explicit epsilon rescaling:
    (P_cold^(1/2) P_hot^2 P5)_y
        ~ c_y^(7/2) epsilon^-1/2 / [4 (c_y^2+u^2)^2],
    (P_cold^(1/2) P_hot^2 P5)_z
        ~ c_z^(7/2) epsilon^-1/2 / [4 (c_z^2+(u+kappa)^2)^2].
There is only a shift in the second local denominator; the exponents, exact sign coefficient -1/2, and normalization are unchanged. The true opposing side weighting also stays uniform. With R_i=log[(1+r_i)/(1-r_i)], the true hyperbolic cosine law at the angle delta is
    cosh D_yz = cosh R_y cosh R_z - sinh R_y sinh R_z cos(delta).
Since cos(delta)=-cos(kappa epsilon), this gives exp(D_yz)/exp(R_y+R_z)->1 uniformly, and J_k(exp(-2D_yz))->J_k(0)>0. Hence
    f_k(D_yz) ~ 2 J_k(0)/(sqrt(c_y c_z) epsilon),
not a radial proxy with an assumed exact antipodal side. At the finite marked site the genuine factor W_x sqrt(cosh t_x) tends to its own positive value at the central orientation.

It follows that
    epsilon^2 F(epsilon u) ->
       - C_0/[(c_y^2+u^2)^2 (c_z^2+(u+kappa)^2)^2],
    C_0=J_k(0) W_x(0) sqrt(cosh t_x(0)) c_y^3 c_z^3/16 >0.
At the other axial arc set phi=pi+epsilon u, exchange P0 and P3, and use the finite site's actual profile there. The shifted pair gives the same kernel and its own strictly positive C_pi. Uniform rescaled domination on both expanding arcs follows from the pole estimates with p_y=p_z=2, yielding a bound C/(1+u^2)^4. Combining bounded-domain uniform profile/side convergence and this integrable tail gives uniform convergence of the integral as a function of |kappa|<=K. No dominated-convergence step depends on uncontrolled angular samples.

Thus for the normalized prephase mean Z_k the limiting relation is
    epsilon Z_k(epsilon,kappa) ->
      -(C_0+C_pi)/(2 pi) *
        integral_R du /[(c_y^2+u^2)^2 (c_z^2+(u+kappa)^2)^2].
Uniform strict negativity follows even without evaluating the shifted integral: on [-1,1] it is bounded below by
    2 /[(c_y^2+1)^2 (c_z^2+(K+1)^2)^2] >0.
The original common true phase is positive for each epsilon, so its reinstatement preserves the sign. We make no claim for unbounded kappa, arbitrary varying radial-rate ratios, a growing mode index, or the full signed Haar integral. No numerical run or public action was taken.
