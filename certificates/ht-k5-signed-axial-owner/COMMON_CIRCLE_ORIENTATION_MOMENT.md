# Both signs on one common rotation circle, and a bounded exact zero-mode design

The two placements in SAME_SHAPE_BOTH_SIGNS.md already belong to a single ordinary rotation circle about the disk origin, not just the same full isometry orbit. In the first placement the perpendicular bisector of the isosceles base is s=0, since axial reflection exchanges the two base endpoints and fixes the apex. The axial line is t=0. These two geodesics meet orthogonally at the Fermi origin. Rotation through pi/2 about this point therefore takes that perpendicular bisector to the axial line exactly. The second placement and its exact opposite sign are those proved in SAME_SHAPE_BOTH_SIGNS.md. Each labelled disk radius and each labelled true side is unchanged.

For the first placement define the Klein coordinates
    p_i=tanh(s_i), q_i=b_i/cosh(s_i), R_i=c_i/cosh(s_i)
with c_i=7/25. Set a_i=(p_i+i q_i)/(1+R_i), the associated Poincare complex coordinate. The rational inputs e^h=101/100 and b_i=+/-24/25 make every a_i an exact rational complex number. The apex is a=-3i/4, and |a_i|<751/1000 for the outer points, by comparing (1-R_i)/(1+R_i) with (751/1000)^2. Rotation is a_i -> a_i exp(i phi); it leaves the true phase and the paired beta factors fixed.

## Exact weighted Laurent numerator, not an unweighted average of the score

Use anchor units xi_0=-1, xi_3=1, xi_5=i. In the actual original marked term i let d_i=1 and d_j=5/4 at the two unmarked sites. After extracting the common positive physical normalizations and the phase, the signed regular A-E term is the sum over marks of exp(D_i/2)J_k(exp(-2D_i)) times the original marked Poisson product and the score A_i-E_i. Here A_i,E_i denote the axial cosh scores, not the separate kernel symbols used in the height comparison.

Expand each E_i cosh in its two exponential terms, with coefficient -1/2 for A-E, and each A_i product of coshes in its four exponential terms, with coefficient +1/4. Each term is a tilt exp(sum_j ell_j s_j) and sum_j ell_j=0. Since exp(s_j)=(P3/P0)^(1/2), the actual exponents at site j are
    p_(j,0)=d_j-ell_j/2, p_(j,3)=d_j+ell_j/2, p_(j,5)=1.
All are positive rationals, at most two. Their sum over anchors and sites is exactly S=10. Formula for each anchor at z=exp(i phi) is
    P_(j,a)=(1-|a_j|^2)/
          [2(1-a_j conj(xi_a) z)(1-conj(a_j) xi_a z^(-1))].
Thus for each of the 18 signed monomials let
    C_i=prod_j [(1-|a_j|^2)/2]^(2d_j+1),
    G(z)=prod_(j,a) (1-a_j conj(xi_a) z)^(-p_(j,a)).
The monomial at the angle has the exact positive form C_i |G(exp(i phi))|^2. With G(z)=sum_n g_n z^n, its normalized full circular average equals C_i sum_n |g_n|^2, by absolute convergence or Parseval. The g_n are exactly rational complex since positive rational powers have rational generalized binomial coefficients and all a_j are rational complex. The constants C_i are positive algebraic numbers. The final signed zero-mode is the signed sum of these positive moment series with their *own* mark beta and algebraic true side factors. Neither the sign nor the third anchor factor has been discarded.

Averaging by simultaneous transverse reflection can be used for symmetry of the integrand but is not necessary in the coefficient computation; each change phi -> pi-phi leaves the full circle integration invariant as appropriate. In the reflection-averaged original fold the angle function F is even and pi-periodic. Axial reflection leaves the centered scores and P0P3 invariant and takes this symmetric template to itself up to exchanging base labels. Joint transverse reflection only replaces the common positive P5 product by the exact two-term average. Hence F(phi)=a0+sum_(m>=1) a_m cos(2m phi), with absolute exponential convergence. The already proved strict signs F(0)>0>F(pi/2) give sum_(m odd) a_m=(F(0)-F(pi/2))/2>0. They do not fix the zero mode a0.

## One bounded exact mode-one pilot design (not executed)

For each monomial, truncate the ordinary power series G at n=N, computing g_n by convolution of the nine exact generalized binomial series. At R=5/4, r_*=751/1000 and R r_*<1, so Cauchy gives
    |g_n| <= (1-R r_*)^(-10) R^(-n).
Hence the omitted sum of squares after n=N lies between 0 and
    (1-R r_*)^(-20) R^(-2(N+1))/(1-R^(-2)).
This is a uniform rational upper for every term; no pointwise samples of the angle enter. N=256 is a concrete finite cap for a first pilot, without assuming it settles the sign. Real and imaginary coefficients can be computed by directed fixed-point rational intervals if exact rational bit sizes are inconvenient, with every error propagated before the signed pairing.

The fixed true side distances have rational cosh from the initial Fermi data. Compute z_i=exp(-D_i)=cosh D_i-sqrt(cosh(D_i)^2-1) by directed algebraic bounds, and enclose exp(D_i/2)=z_i^(-1/2). For the mode-one beta use the exact expansion
    J_1(m)=J_1(0)-sum_(ell>=1) c_ell m^ell J_(1+ell)(0),
    J_j(0)=pi Cat(j)/4^(j+1),
    c_1=1/2, c_(ell+1)=c_ell(2ell-1)/(2ell+2).
After L terms the positive subtracted remainder is at most m_hi^(L+1) J_(L+2)(0) (or multiply by the exact remaining sum of the c_ell), since m<1 and J_j(0) decreases. Directed brackets for m=z_i^2 and pi then yield the original J_1. An initial L=192 ceiling is finite; the base and identical legs can reuse their own exact beta enclosures. Keep their distinct weights until the signed sum.

For each positive monomial use its enclosing product of C_i, zero-mode interval, f_1(D_i), and common true factors. Add or subtract the corresponding directed endpoints using coefficients +/-1/2 or +1/4 as above. Only a resulting interval strictly away from zero would determine the fixed-radius orientation mean; no estimate or sign is claimed here. Even a definite mean here would not determine the subsequent full Haar placement or whole K5 contrast.
