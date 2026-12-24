# Intermediate co-ray escape and the fixed-parameter all-path neighborhood

Fix one finite point x, positive radial constants c_y,c_z, and a finite integer mode k. Let the other two labelled radii be r_i=1-c_i epsilon, with origin-ray separation delta=eta, where eta->0 and epsilon/|eta|->0. Keep precisely the original folded regular A-E circular mean Z of the preceding notes: symmetric positive profiles W=(P0P3)^(5/4)P5, actual restoring mark sqrt(cosh t_i) f_k(D_i), true opposite distances D_i, and original A-E axial scores. The mean is normalized by dphi/(2 pi) and is displayed before the original common positive physical constants and actual positive phase exp[-(k+1)L_true]. Both can be reinstated without altering its sign.

For each of the two reference axial alignments alpha=0,pi let a_alpha be the finite site's actual axial coordinate there, reversed in sign at the negative axial alignment for the local positive-axis formula. Define strictly positive constants
    K_alpha = W_x(alpha) sqrt(cosh t_x(alpha)) J_k(0)
                 exp(-2 a_alpha) (c_y c_z)^3/64,
    H_alpha = W_x(alpha) sqrt(cosh t_x(alpha)) J_k(0)
                 exp(-a_alpha) (c_y c_z)^3/256.

Then along this intermediate hierarchy the full fixed-mode prephase normalized mean satisfies
    Z ~ - (K_0+K_pi)(c_y^(-3)+c_z^(-3)) epsilon^3/(4 eta^2).
There is a real positive finite-mark contribution caused by the new large true side. In fact the separate finite-mark mean is
    ~ +(H_0+H_pi)(c_y^(-3)+c_z^(-3)) epsilon^3/(4 |eta|).
It is strictly subleading relative to the negative escaping marks. This decomposition is a statement about the finite marked pieces prior to their original fold, not a replacement of the common physical weights.

## Actual side growth, two axial cores, and signs

The two escapes are not now at a bounded mutual true distance. With R_i^rad=log[(1+r_i)/(1-r_i)] the exact hyperbolic cosine law gives
    cosh D_yz=cosh(R_y^rad-R_z^rad)
       + sinh R_y^rad sinh R_z^rad (1-cos eta),
hence exp(D_yz/2) ~ |eta|/[sqrt(c_y c_z) epsilon]. The fixed-mode positive J_k(exp(-2D_yz)) tends to J_k(0). Thus the finite mark really has the large original coefficient f_k(D_yz), and we retain it.

At the positive axial arc choose phi=0 at y's own P3 alignment. Its second pole z is centered at -eta. Write h=|eta| and chi=sqrt(epsilon h). In the y-core |phi|<=chi put phi=epsilon u and R_y(u)=sqrt(c_y^2+u^2). The exact original Poisson denominators, uniform along the two shrinking cores with their appropriate local variables, give at this y core
    exp(s_y) ~ 2/(epsilon R_y),  exp(s_z) ~ 2/h,
    W_y ~ c_y^(7/2) epsilon/[2*4^(5/4) R_y^(5/2)],
    W_z ~ c_z^(7/2) epsilon^(7/2)/[2*4^(5/4) h^(5/2)],
    sqrt(cosh t_z) ~ sqrt(h/(c_z epsilon)).
For a direct verification, the hot P3 factors are asymptotic to c_i epsilon/(c_i^2 epsilon^2+phi_i^2), with phi_y=phi and phi_z=phi+eta. P0 and P5 at either escape are respectively c_i epsilon/4 and c_i epsilon/2 at leading order. The respective local model denominators approach their exact true factors uniformly on the shrinking cores. In particular the z denominator is asymptotic to eta^2 uniformly across the y core.

For the negative E part of escaping mark z, the actual opposite leg is x-y. Its true cosh is exactly cosh t_x cosh(R_y^rad-a_0) evaluated when y is on its axial ray, and true distances do not vary with common rotation. Thus
    f_k(D_xy) ~ sqrt(2/(c_y epsilon)) sqrt(cosh t_x) exp(-a_0/2) J_k(0).
The E_z axial score is asymptotic to [1/2] (2/(epsilon R_y))^(3/2) exp(-3a_0/2), since it is the cosh of three halves of the positive axial gap to y. Multiplying the exact marked weights and W_y W_z gives the original regular signed core term
    - (epsilon^2/eta^2) K_0/(c_y^2+u^2)^2.
The opposed line's positive physical profile W_x is included in K_0. Under the same local expansion the finite-mark A score has dominant part
    (1/4) exp(-a_0+3s_y/2-s_z/2)
       ~ (1/2) exp(-a_0) epsilon^(-3/2) R_y^(-3/2) h^(1/2).
It multiplies the true growing f_k(D_yz) above, hence the positive finite-mark core term
    + (epsilon^2/h) H_0/(c_y^2+u^2)^2.
At z's own core, centered at phi=-eta, exchange y,z in these two calculations. The finite data and signed coefficients converge to the same limiting values at that alignment. The negative axial arc uses the P0/P3 exchange and replaces a_0 by a_pi; the sign structure remains. The restored factors outside the mark sum are positive. Integrating each core with the exact normalized angle produces the factor
    (1/(2 pi)) integral_R (c_i^2+u^2)^(-2) du = 1/(4 c_i^3)
times the associated epsilon Jacobian. The mark-wise signs and constants displayed in the theorem follow once the remaining terms are controlled.

## Full error hierarchy and intervening angular regions

In an axial paired arc a monomial at the two nearby hot poles is bounded by its positive epsilon prefactor times
    [(epsilon^2+phi^2)^p (epsilon^2+(phi+eta)^2)^q]^(-1),
with uniform fixed constants absorbing c_y,c_z and the exact sine inequalities. For the leading escaping negative E there is precisely a pair of exponents (2,1), one assignment for each E core; its prefactor is O(epsilon^6). Off both cores, split by nearer pole. For the region nearer the exponent-two pole, the farther one costs O(h^-2) and the truncated integral of the squared near factor is O(chi^-3), so this piece is relatively O((epsilon/chi)^3). Nearer the exponent-one pole the global bound is O(h^-4 epsilon^-1), hence relatively O((epsilon/h)^2). The same control applies to the leading finite-mark positive A pair (2,1), now with prefactor O(h epsilon^6). Local prefactor and distant denominator errors tend uniformly to zero since chi/h->0, h->0 and epsilon/chi->0; the core tails are controlled by the exact squared-pole integral.

For all other escaping-mark A terms at a positive shared axial peak, the hot exponents are at most the pairs (2,1/2) or (3/2,3/2), up to swapping and lower powers. This follows directly from the two tilt signs: the marked hot power is 1+/-1/2, and the unmarked partner's hot power is 5/4+(-(+/-1)/2 +/-1)/2. All these terms have prefactor O(epsilon^6) after their genuine opposite side f_k=O(epsilon^-1/2). The (3/2,3/2) bound integrates to O(epsilon^-2 h^-3) by splitting at the nearer pole. For (2,1/2), the exponent-two core gives O(epsilon^-3 h^-1), the exponent-one-half core O(h^-4[1+log(h/epsilon)]), and the part more than order h from both centers O(h^-4). The logarithm comes from integrating the single half-power only out to order h, not to the whole pole-free domain. Thus the corresponding physical error is
    O(epsilon^3/h + epsilon^6 h^-4[1+log(h/epsilon)] + epsilon^4/h^3),
all o(epsilon^3/h^2). The subleading escaping E exponent assignment is bounded by these as well. The finite-mark E monomials have hot exponents (2,1/2) up to interchange; their prefactor is O(h epsilon^6) because the exact finite opposite side grows as above. Their contribution is o(epsilon^3/h); other finite-mark A terms also have a lower hot pair and are subleading. The ascent of this finite side therefore causes precisely the positive but smaller term, not a leading cancellation.

On the shared P5 arc both hot exponents are one, and the product profile integral is bounded uniformly by O(epsilon^-3) after extracting its epsilon prefactor (Cauchy or the elementary shifted pole bound). The full escaping marks are O(epsilon^3), and the finite mark is O(h epsilon^3), both negligible. Between all arcs every escaping profile is nonaligned, also negligible. These controls are relative to the displayed scales and include all original monomials. Restoring the true common positive phase preserves eventual strict negativity, but not the unphased magnitude.

## Uniform all-path comparison near the co-ray resonance

The companion bounded-detuning result gives a uniform strictly negative limit for epsilon^(-1) Z when eta/epsilon ranges over any fixed compact interval; its limiting continuous shifted kernel is strictly negative. The present result gives the same sign along every sequence with eta->0 and |eta|/epsilon->infinity. Consequently there exists a genuine rectangular neighborhood 0<epsilon<tau, |eta|<tau with negative Z for the fixed c_y,c_z,x,k. If not, a nonnegative sequence limiting to (0,0) has a bounded-ratio subsequence (further subsequence with signed ratio convergent), or an absolute-ratio subsequence tending to infinity. Each contradicts its directed limit. The same exhaustive argument yields positive constants bounding -Z above and below by multiples of
    epsilon^3/(epsilon+|eta|)^2.
The bounded case follows by multiplying the epsilon-normalized limit by (1+|eta/epsilon|)^2; the diverging case follows by the intermediate asymptotic.

This neighborhood does not assert uniformity over variable radial constants, fixed-site locations, growing mode, angular parameters away from these controlled neighborhoods, or a whole signed Haar/graph integral. There is no numerical run or ledger debit.
