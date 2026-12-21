# Cold quantitative audit: two marginal tails and exact transverse rotation

This supplements the post-ear multiplier theorem only. No statement is made about changing pre-ear propagators, contact normalization, or a physical renormalization scheme.

## Absolute integrability after one explicit subtraction

Use physical radii a=|u|, c=|v|, |p|=1. The original exact homogeneous-order verifier cold-ran exit 0: U=a⁻⁵ Uhat(n)+O(a⁻⁶) with Uhat(n)=4 bar z_n bar z_p t_p, V=O(c⁻⁵), U has focal orders −1 at both ends (its cubic marker numerator is zero after a=1, P=2), and V has focal orders −2 and −1. Take uniform constants Ap=4, B for |U−a⁻⁵ Uhat|≤B a⁻⁶, D for |V|≤D c⁻⁵ at a,c≥2. Put F=Ap+B/2, so |U|≤F a⁻⁵ for a≥2. All estimates below are before the final orientation average and can be made uniform over its compact p orientations.

Write `A={a≥2 max(c,1)}`, and subtract `M=1_A a⁻³ z_p z_n² Uhat(n)n_t V(v)` from the original two-order signed physical kernel K. For a≥2c,
     
    | ((u−v)·e_t)/|u−v| − n_t | ≤ 2c/a,
     
by first replacing the denominator by a (using the reverse triangle inequality), then replacing the numerator vector u−v by u. Consequently
     
    |K−M|≤[B+(2Ap+F)c] a⁻⁴ |V(v)| on A.
     
This uses the distinct effects of the U Taylor error, normal error, and z_u z_v rank term. Let C1=2Ap+F, J0=∫|V|, J1=∫c|V|; both J constants are finite by the exact focal/far orders. The large-u tail on A is bounded by (B J0+C1 J1)/R. In the large-v tail on A first integrate a≥2c: for R≥2 the bound is D[B/(6R³)+C1/(4R²)].

Outside A use |K|≤a²|U||V|+a|U| c|V|, from the two raw ranks and the normal bound 1. If a>R≥4, then c>a/2 and the two v-integrals respectively give 2D/a² and 2D/a. Including the u measure gives outside-A u-tail ≤2FD/R². If c>R≥2, then a<2c and

    ∫_(a<2c) a²|U| ≤ K2+F log c,   ∫_(a<2c) a|U| ≤ K1,
    
with K2=∫_(a≤2)a²|U| and K1=∫a|U| both finite. Therefore the outside-A v-tail is at most
    
    D[K2/(2R²)+F((log R)/(2R²)+1/(4R²))+K1/R].
    
All measures above are mass-one angular measures times radial a²da or c²dc; constants omit or harmlessly absorb the overall 1/32. Both radial marginals are now explicitly O(R⁻¹) and compact foci/diagonal are harmless. Before subtraction raw pre-angular absolute convergence is false: for example take p=(1,0,1)/√2, v direction top (Vhat=2 bar z_p(1−t_p)≠0), and n=(1,0,1)/√2, so the leading M has a nonzero real coefficient on an open set. Its radial modulus carries da/a and the integrable subtracted remainder cannot remove that divergence. This is consistent with absolute convergence after the angular tally.

For any bounded fixed shift b and positive-definite Q, the translated heat difference on the large-a wedge obeys the earlier mean-value inequality C ε(a+|b|) exp[−λ_min ε(a−|b|)²] once a≥2|b|. After the raw marginal da/a this integrates to O(√ε); the bounded radius remainder gives O(ε). For the L¹ part, min(1,C ε(1+a)²) integrates to O(√ε) from the explicit tail bounds; same for c. All constants depend on the given shifts and quadratic bounds, not the relation between ε_u and ε_v.

## External azimuth cancellation and exactly when that argument is unavailable

The transverse rotation weights of the *polynomial* components are E=(−1,−2), F=(0,−1), hence U numerator has weight −2 and V numerator weight −1. Distances and denominators have weight zero even if formal coordinates are treated independently. The exact cold checker `ht-contact-entry10-cutoff-cold-rotation-check-2026-12-21.py` compares every monomial of those six polynomials. It independently evaluates the unexpanded original star in F_101 and F_65537 on 160 rotated tuples per field and validates nontrivial root-of-unity projections; exact weight assignment does not rely on those finite samples. It also checks ∫ n_t² n_x²(1−n_t²)dΩ=4/105. Both the old homogeneous-order checker and the new covariance checker ran exit 0.

Let J(p)=∫V(v;p)dμ(v) (absolutely convergent), so J(H_φp)=e^(-iφ)J(p). The only candidate marginal displacement left by a general positive centered fixed-coordinate q_u is the log moment from the prior Frullani formula,

    −1/64 · Π[4 |z_p|² t_p J(p) A(p)],
    A(p)=∫ z_n² bar z_n n_t log(q_u(n;p)) dΩ(n).

For q_u independent of p, A is constant in p and the external azimuth average kills the spin −1 contribution exactly. More generally the cancellation holds provided A has no azimuthal Fourier mode +1 as a function of p (at fixed t_p) in that external average. For translated anisotropic profiles the comparison to centered profiles on M costs O(√ε_u) as above. On the centered Frullani remainder, the bounded cutoff integral from 0 to a₀=2max(c,1) is also bounded by C min(1, ε_u(1+c)²)≤C√ε_u(1+c). For the full logarithm term the error replacing the v cutoff by 1 is O(√ε_v) by J1. These estimates are uniform in p with fixed positive-definite matrices; hence the two independent Gaussian parameters give the stated O(√ε_u+√ε_v) rate after the genuine p average.

The cancellation cannot simply be applied at fixed p, or when q_u rotates covariantly with p. In the latter case A can carry exactly spin +1: take q_u(n;p)=1+δ t_p n_t(n_⊥·p_⊥) for sufficiently small real δ. Its linear coefficient in A is (4/105)t_p z_p by the exact angular moment. The product with J can then have spin zero (and the displayed t_p factor removes any automatic top-reflection oddness). This is an explicit condition under which the **averaging argument** fails; it is not a claim that the integrated anomaly of that actual p-dependent family is nonzero without a further evaluation of J. The separate smooth localized anisotropic shell construction still shows that general bounded multiplier invariance fails at the raw level. None of these scopes alters the policy for arbitrary pre-ear regulator changes.
