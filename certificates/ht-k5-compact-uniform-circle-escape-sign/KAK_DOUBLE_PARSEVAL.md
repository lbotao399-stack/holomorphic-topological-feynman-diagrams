# Exact double Parseval reduction on the original fixed K5 shape

Separate an oriented shape from its placement; the three labelled true distances are fixed. Let a_i be its fixed rational-complex Poincare template from COMMON_CIRCLE_ORIENTATION_MOMENT.md. Write the Cartan placement as rotation z, real boost B_tau, then rotation w, acting from right to left on each a_i, with
    B_tau(v)=(v+tau)/(1+tau v), tau=tanh(R/2), 0<=tau<1,
    |z|=|w|=1.
With Haar dA(origin image) times normalized outgoing direction, the measure is 2 pi sinh R dR times the two normalized circular measures. Thus up to that explicit common positive 2 pi it leaves only 4 tau d tau/(1-tau^2)^2 after both angles, since sinh R dR=4 tau d tau/(1-tau^2)^2. This placement center is the fixed template origin, which need not be a labelled vertex. It does not change the prescribed side lengths and no phase or beta factor is averaged away.

## Exact original monomials and double zero-mode

At each mark i, restoring its original profile from the symmetric centered one gives P0P3 power d_i=1 at the mark and d_j=5/4 otherwise; P5 power is one at every site. The original A-E score has four monomials of weight +1/4 and two of weight -1/2. For their axial exponents ell_j the exact anchor powers are
    p_(j,0)=d_j-ell_j/2, p_(j,3)=d_j+ell_j/2, p_(j,5)=1.
All are positive (in [1/2,2]); at the mark the axial tilt has absolute value at most one, and at each unmarked site at most 3/2. Independently of the signed row, the total site power is 2d_j+1: 3 at the mark and 7/2 at each other site, total exactly 10. Each row retains its own side factor f_k(D_i) and exact original sign. We may divide all f_k by pi and retain the same mark convention as the authorized fixed-circle receipt; this removes only a common positive factor.

Let xi_a be the three unit disk anchor values. Put
    L_(j,a)(z,w,tau)=1+tau a_j w-conj(xi_a) z (a_j w+tau).
The exact original Poisson factor of the placed point is
    (1-tau^2)(1-|a_j|^2)/(2 L_(j,a) conj(L_(j,a)))
on the real boost and angle tori. Indeed, b=(a_j w+tau)/(1+tau a_j w); the numerator 1-|b|^2 has denominator |1+tau a_j w|^2, which is canceled by writing both factors of |1-conj(xi_a)z b|^2 over the same denominator. This cancellation neither changes the original anchor weights nor merges different marks.

For one monomial put G(z,w)=prod_(j,a) L_(j,a)^(-p_(j,a)), using its holomorphic branch at z=w=0, where every L=1. The original positive monomial profile equals
    C_i(0)(1-tau^2)^10 |G(z,w)|^2,
    C_i(0)=prod_j [(1-|a_j|^2)/2]^(2d_j+1).
There are nine factors. At a real rational tau and original a_j in Q(i), G has ordinary Taylor coefficients g_(m,n) in Q(i); no negative powers occur in G. The exact average over both normalized angle measures is
    C_i(0)(1-tau^2)^10 sum_(m,n>=0) |g_(m,n)|^2,
by Parseval. Sum the 18 positive moments with the original signed coefficients and the beta for the appropriate mark. This gives a single scalar radial integrand before the true common phase e^[-(k+1)L_true], which stays constant in all placements of this fixed shape.

For a uniform angular tail on any fixed compact real |tau|<=tau_0<1 choose R_w>1 with rho_* R_w<1, and R_z>1 with
    R_z [ (rho_* R_w+tau_0)/(1+rho_* R_w tau_0) ] <1,
where rho_*>max_j|a_j|. The maximum radius of B_tau(v) for real |tau|<=tau_0 and |v|<=rho_* R_w is the bracket shown, by the disk Mobius formula. Factor each L=(1+tau a_j w)(1-conj(xi_a)z B_tau(a_j w)). The product of the two uniform lower denominator gaps gives
    |G|<=M=[(1-tau_0 rho_* R_w) *
       (1-R_z(rho_* R_w+tau_0)/(1+rho_* R_w tau_0))]^(-10).
Hence |g_(m,n)|<=M R_z^(-m)R_w^(-n); the uncomputed rectangular square-sum excess is at most
    M^2 [R_z^(-2(N_z+1))+R_w^(-2(N_w+1))]
         /[(1-R_z^(-2))(1-R_w^(-2))].
This is an exact analytic tail, not a signed sample average. The same approach works with any fixed real radial interval strictly inside tau<1 by using sufficiently small annular radii above one.

## Analytic negative radial window without a new run

For the fixed template, the single authorized directed circle run of evaluate_fixed_circle_k1.py (SHA-256 302db7398aef30dfb76ebdf931f532538591c7cfc053d87ab9a669cf6eb700e3) gave outward unphased mark intervals
    each outer: [-.0000637439650445065764620, -.0000637439650445065764619],
    middle:     [ .0000020793311037274924069,  .0000020793311037274952735].
Their upper endpoints sum to less than -.000125, stripping the common positive placement normalization and pi. At tau=0 the extra angle is redundant, so this same value is Phi(0).

For a direct bound on the absolute sum of all positive base rows: at tau=0 the template radii give exp|s_i|<7.04, each tilt has absolute exponent sum three, and (P0P3) product with total d=7/2 is at most 1/128. The apex and one base are within 1/28 of being an exact antipodal pair at the origin, since the base moves from the antipode along fixed Fermi height by axial distance h=log(101/100) with length cosh(t_0) h<(25/7)/100=1/28. The exact original normalized P5 antipodal product is at most 1/4 from the disk formula; moving one endpoint increases it by at most exp(1/28) because log P5 is 1-Lipschitz. Hence their product is below .26 and the other P5 is below 3.52. The actual f_1(D_i)/pi is at most exp(D_i/2)/16<7.04/16. The six signed terms in each of the three marks have absolute coefficient sum 2, so the total is bounded by the rational product
    6 * 350 * (1/128) * .26 * 3.52 * (7.04/16) < 7.
This is uniform over the tau=0 angle tori, not only over particular orientations.

The signed double-mean Phi is even in tau, since B_(-tau)=Rot_pi B_tau Rot_pi^(-1) and both Haar angles are integrated. For complex tau, continue each paired conjugate denominator analytically in tau with its conjugate angular coefficients (do not conjugate the complex tau itself). On the angle tori write L(tau)=L(0)(1+tau Lambda). Directly |Lambda|<7.04 since all template radii are below .751. The monomial numerator is (1-tau^2)^10, so on |tau|<=1/80 the complex continued signed integrand is dominated in absolute value relative to the base row by
    (1+1/6400)^10/(.912)^20.
The total analytic disk bound is therefore below 45; the exact rational comparison is
    7*(6401/6400)^10*(125/114)^20 < 45.
No angle or side weight is changed in this bound. Uniform domination allows continuation and the even identity for the integrated function. Cauchy's inequality, with only even positive degrees, now yields
    |Phi(tau)-Phi(0)| <= 45*(80|tau|)^2/[1-(80|tau|)^2].
At 0<=tau<=1/50000 its exact right-hand side is less than .000116. The original unphased signed radial integrand Phi(tau) is thus below -.000009 at every tau in this interval. Integration against 4 tau d tau/(1-tau^2)^2 gives a strictly negative genuine partial fixed-shape Haar integral, with magnitude greater than .000009 * 2/(50000)^2 = 7.2e-15 in the stated stripped unphased normalization (before the factor 2 pi if retaining the unnormalized first angular convention). The original positive true phase is unchanged by the boost, so it does not change this sign. No sign of the rest of the radial scale or of the whole graph follows.

## Optional bounded directed algorithm for a larger window

For an independently reviewed pilot pick small exact rational annular radii R_z,R_w above one and radial disc |tau|<=r such that
    r rho_* R_w + R_z(rho_* R_w+r) <1.
This elementary triangle bound controls each L on the joint complex domain and hence supplies a uniform angular Parseval tail for complex tau as well, by analytically pairing conjugate coefficients (equal to squares on the real interval). Expand G in the finite bivariate rectangle (m<=N_z,n<=N_w) and finite tau degree J; all coefficient operations before the original algebraic profile and beta intervals are exact rational complex. Terms of larger m or n cannot affect any retained coefficient because only nonnegative bidegrees enter. Include the exact numerator (1-tau^2)^10, actual marked f_1(D_i)/pi enclosure, and the signed row coefficients. Cauchy on |tau|=r bounds the Taylor remainder on any smaller window; directed enclosure of both Taylor and angular remainders before the signed pairing yields an actual uniform interval for Phi there. A polynomial sign on a real interval can be tested via interval Bernstein coefficients of that same finite polynomial. The untested radial complement would still need a separate estimate. No such coefficient computation or public action has been taken.

The numerical input is the independently verified [fixed-circle anchor](https://github.com/lbotao399-stack/holomorphic-topological-feynman-diagrams/commit/edb830d9); the new reduction and small-radius sign argument are analytic. No sign of the radial complement is assumed.
