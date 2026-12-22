# Positive dual moment kernel for each exactly folded axial row

Use the fixed-curve row of AXIAL_COEFFICIENT_BIELLIPTIC_MOMENTS.md. In its reference right-half-plane template, write lambda_i=a_i+i b_i with a_i>0. Here a_i is a Cayley real part, not a Poincare vertex. The shape, original fixed true-side beta coefficient, and signed row coefficient are unchanged throughout. Let e_i be the original Q_i powers and alpha_i the profile powers, so sum e_i=7, sum alpha_i=10. Put n_i=2 alpha_i-e_i, positive integers with sum n_i=13.

After the exact boundary Möbius coordinate change and normalized internal angle, the row's real t kernel at fixed p is
    K_n(p)=integral_R |1+t p|^5 R_n(t) dt,
    R_n(t)=(1+t^2)^3 product_i q_i(t)^(-n_i/2),
    q_i(t)=|1-i t lambda_i|^2=1+2 b_i t+|lambda_i|^2 t^2.
This kernel is positive. It is not legitimate to replace the absolute fifth power by a polynomial on the full line. At p!=0 one can split at t_b=-1/p to obtain the exact finite truncated-moment formula
    K_n(p)=sign(p) sum_(ell=0)^5 binom(5,ell) p^ell
        [ integral_(t_b,infinity) t^ell R_n(t) dt
         -integral_(-infinity,t_b) t^ell R_n(t) dt ].
All moments shown are finite since R_n(t)=O(|t|^-7). At p=0 use the whole positive zeroth moment instead; no singularity of the real kernel is present there.

## Exact inversion and Fubini

A cleaner expression follows by splitting t at zero, then changing t=-1/s (each branch is increasing, and the two images cover both half-lines in s). With
    qtilde_i(s)=(s-b_i)^2+a_i^2,
we have q_i(-1/s)=s^-2 qtilde_i(s) and
    R_n(-1/s)=|s|^7 (1+s^2)^3 product_i qtilde_i(s)^(-n_i/2).
The powers |s|^7, |s|^-5 from the absolute numerator, and |s|^-2 from dt cancel exactly. Therefore
    K_n(p)=integral_R |p-s|^5 rho_n(s) ds,
    rho_n(s)=(1+s^2)^3 product_i qtilde_i(s)^(-n_i/2)>0.
The density extends regularly at s=0 and decays as O(|s|^-7) at infinity. This equality integrates the original t weight with its correct real branches and moving sign split. It does not identify a signed sum as a positive kernel.

The remaining p profile is Q_i(2p)^(-e_i) per site with Q_i(2p)=2 sqrt(qtilde_i(p)), so apart from the common exact factor 2^-7 it is
    rho_e(p)=product_i qtilde_i(p)^(-e_i/2).
It also decays as O(|p|^-7). Each row of the double integral is finite absolutely: |p-s|^5<=16(|p|^5+|s|^5), and both densities have finite moments through order five. Thus Fubini applies before or after this change to each original row, and then to the finite signed sum with the actual f_k(D_m) and other original constants. The symmetric factor |p-s|^5 does not make the two densities equal; n=2alpha-e and the (1+s^2)^3 factor distinguish them.

## Sixth derivative and smoothness at the split origin

On any compact p interval, the absolute values of the differentiated |p-s|^5 kernels up to degree five are bounded almost everywhere by C(1+|s|)^5. Derivatives through degree four are continuous, and at degree five the derivative is 120 sign(p-s) except at a single s of zero measure. The fifth derivative is continuous in p by dominated convergence of that sign function against the smooth density. More explicitly,
    K_n^(5)(p)=120 [integral_(-infinity,p) rho_n(s) ds
                       - integral_(p,infinity) rho_n(s) ds].
This gives the exact ordinary derivative, including at p=0,
    K_n^(6)(p)=240 rho_n(p).
Equivalently d^6 |p-s|^5/dp^6=240 delta(p-s) in distributions, with the continuous rho_n making the distributional right-hand side an ordinary continuous function. There is no extra singular term at the coordinate split p=0. The original t expression also gives
    K_n^(ell)(0)=5!/(5-ell)! integral_R t^ell R_n(t) dt, 0<=ell<=5,
since those moments exist and 1+t p is positive near zero for each fixed t. Thus K_n is exactly specified by those six constants and the positive sixth-order density, or equivalently by a finite Taylor polynomial plus its single-algebraic-density integral. This is not a numerical estimate.

## Parity-dual integration classes

Use the order (mark; two unmarked sites), with the unmarked positions interchangeable as appropriate:
    E row:          e=(2;1,4), n=(4;6,3);
    A, exp(+X):     e=(3;1,3), n=(3;6,4);
    A, exp(-X):     e=(1;2,4), n=(5;5,3).
For E and A exp(+X), the t or s side has one odd n exponent, so it rationalizes by the ordinary Euler substitution for its one quadratic square root. The truncated t moments then have rational/logarithmic primitives with algebraic moving endpoints (with consistent branches). The A exp(-X) t side has three odd n exponents and its algebraic curve is the same fixed bielliptic family, now with t reflection exchanging the two outer quadratics and the middle even; the exact two parity quotients are as in the fixed-curve note. However this row's p side has only one odd e exponent. Thus one can choose a rationalizable first side for every original row, with the coupling |p-s|^5 retained by its moving-endpoint split. A one-side rationalization does not establish an elementary or arithmetic class for the second integrated quantity.

No signed cancellation, nonzero coefficient, numerical value, or arithmetic independence follows from this positive-row kernel identity. No runs or public writes were made.
