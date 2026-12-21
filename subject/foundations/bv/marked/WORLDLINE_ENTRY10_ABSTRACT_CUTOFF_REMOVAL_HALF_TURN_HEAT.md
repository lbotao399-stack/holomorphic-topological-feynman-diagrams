# Cutoff removal with a marginal angular-zero subtraction

This concerns the **post-ear position-space entry-10 kernel**, with bounded multipliers on the same integral. It does not claim equivalence for arbitrary pre-ear changes of heat propagators, new contact counterterms, or mismatched collision prescriptions. Keep the external marker p unit, the original top axis e_t, and normalized position measures d³u/(4π), d³v/(4π). Write a=|u|, c=|v|, n=u/a, and include the original final orientation average as the bounded linear operation Π. Use original integrand
     
   K=z_p z_u(z_u+z_v) U(u)V(v) (t_u−t_v)/|u−v|,
     
with the archived overall factor 1/32. The two terms z_u²U·V and z_uU·z_vV are the physical two-rank factors. The known exact far row is U(a n)=a^−5 Uhat(n)+O(a^−6), Uhat(n)=4 bar z_n bar z_p t_p. Also V(v)=O(c^−5) at infinity, U,V have local integrable orders at both fixed foci (U has order −1 at each, V has order −2 at origin and −1 at p), and all constants are uniform in the compact external orientation.

## The obstruction and its subtraction

On A={a≥2 max(c,1)} the leading original kernel is
     
   M=1_A a^−3 Q_p(n) V(v),
   Q_p(n)=4 |z_p|² t_p z_n² bar z_n n_t .
     
For generic p, Q_p is nonzero on an angular open set. In absolute value its radial integral is logarithmically divergent on A for v in a fixed compact subset on which V≠0. Thus a blanket raw dominated-convergence argument relying only on bounded pointwise cutoff convergence is invalid **before the u angular tally**. There is no contradiction with absolute convergence in a representation that has already performed the relevant angular cancellation. This distinction is essential and is independent of the local focused-ball raw bounds.

The leading mode Q_p has exactly transverse azimuthal weight +1. In particular, under the half-turn H fixing t and reversing both transverse coordinates, Q_p(Hn)=−Q_p(n). The sphere measure is invariant under H, and every u sphere at fixed a,v,p in A is complete. Thus M has angular mean exactly zero, even with any bounded weight invariant under n→Hn at fixed a,v,p. This includes any radial family in the two ordinary radii and allows independent choices in the two radius orders. It also includes nonradial u weights with no azimuthal Fourier component −1, wherever this property holds for the entire multiplier.

Let K_reg=K−M. On A the Taylor estimate for U, one lower power in z_u z_v, and |(t_u−t_v)/|u−v|−n_t|≤C c/a show

   |K_reg|≤ C (1+c) a^−4 |V(v)|.

The bound follows directly from |u−v|≥a/2 and ||u−v|−a|≤c. The first radial moment of |V| is finite, using the known orders. Outside A, apply the two rank majorants |z_u²U||V| and |z_uU||z_vV|, with the normal ratio bounded by one. On large u outside A, c≥a/2, so their v integrals contribute O(a^−2) and O(a^−1) respectively, leaving an a-measure density O(a^−3) for both. For large v outside A, the u range ends at 2c and the two corresponding u integrals are O(1+log c) and O(1); the resulting c-measure densities are O(c^−3 log c) and O(c^−2). On A itself the large-u tail is O(R^−1) by integration of a^−2 and the finite V first moment, and the large-v tail is O(R^−2) by first integrating a≥2max(c,1) in the displayed wedge bound. Compact fixed foci and the collision diagonal are absolutely integrable by the local orders and the bounded normal ratio. Consequently K_reg is absolutely integrable and has both marginal tail masses O(R^−1), explicitly
     
   ∫_{a>R}|K_reg| dμ(u)dμ(v) + ∫_{c>R}|K_reg| dμ(u)dμ(v) ≤ C/R, R≥2.
     
This is not the assertion that each of the unsubtracted rank factors is separately L¹.

## Finite signed profile changes and quantitative cutoff removal

Let χ_ε be any uniformly bounded, possibly signed or complex, measurable multiplier, with pointwise a.e. limit 1 and half-turn invariance of its u angular dependence on A. Define the regulated value by angular integration first or by symmetric radial exhaustion. The exactly averaged M term vanishes for every sufficiently large symmetric truncation, so the values are precisely (1/32)Π∫χ_ε K_reg and converge to the original normalized value. These conclusions continue for arbitrary cutoffs with an unbounded envelope if that envelope is integrable against |K_reg| and the half-turn conditions hold. The two radius orders are separately covered. This is a finite-change theorem: positivity of the profile is not needed for convergence.

If |1−χ_ε|≤C[ min(1,ε_u^α a^(2α)) + min(1,ε_v^α c^(2α)) ] with α>0, the marginal estimate gives separately
     
   O(ε_j^α) for α<1/2,
   O(√ε_j (1+|log ε_j|)) for α=1/2,
   O(√ε_j) for α>1/2.
     
Indeed split at r=2 and r=ε_j^−1/2 and use integration of the plane-tail function (or integrate the derivative of the increasing function min(1,ε_j^α r^(2α))). In the large r range the integral is bounded by C ε_j^α ∫_2^{ε_j^−1/2} r^(2α−2)dr and the tail by C√ε_j. No relation between the independent rates is required.

A concrete post-reduction heat family is exp[−ε_u q_u(u−b_u)] exp[−ε_v q_v(v−b_v)], where q_u,q_v are fixed positive-definite real quadratic forms, shifts b_u,b_v are bounded, and q_u is invariant under the half-turn H about t (equivalently no top–transverse mixed term). There is no corresponding restriction on q_v for this particular entry, whose marginal obstruction is on u. Centered products satisfy the cancellation exactly and give O(√ε_u+√ε_v). For shifted q_u compare its factor with the centered one only in the M term. The mean-value bound on A for a above a fixed shift-dependent radius is

   |e^(−ε_u q_u(u−b_u))−e^(−ε_u q_u(u))|
       ≤ C ε_u(a+1)e^(−κ ε_u a²), κ>0.

Since M gives da/a, integrating this difference costs O(√ε_u) (on the lower bounded-radius part it costs O(ε_u)). K_reg is handled directly by its same marginal estimates, with a fixed shift absorbed in 1+a. A homogeneous nonnegative but degenerate q_u is harmless when centered and half-turn invariant; the uniform translated estimate above uses positive definiteness. The same argument by bounded telescoping handles finitely many independent profile factors of this stated class. This proves heat-scale continuity, not a claim about pre-ear heat differential contact normalization.

## What fails without angular cancellation

Let k_p(n,v)=Q_p(n)V(v). On a compact v subset and generic external orientations there is a real smooth bounded weight h(n,v,p) with 0≤h≤1 and ∫Re(k_p h) not zero: choose h=(1/2+δ Re k_p) times an angle-independent compact cutoff, with δ small enough and using the zero mean of Q_p. A smooth nonnegative bump η supported in a/R∈(1,2) creates multipliers 1−η(a/R)h, uniformly bounded in [0,1] and pointwise tending to 1. Their K_reg modification vanishes. Their M modification has a fixed nonzero limit from ∫η(s) ds/s times the selected angular/compact-v coefficient. This is an explicit obstruction to general anisotropic cutoff invariance even for smooth bounded profiles. It is a counterexample to **arbitrary multiplier** invariance, not a counterexample for the half-turn-even scalar heat family or for a physical renormalized regulator with appropriate counterterms.

For a rigid centered anisotropic Gaussian q_u(u)=a²ν(n) with a uniformly positive ν not satisfying the half-turn condition, the candidate finite shift relative to the isotropic Gaussian is *exactly* the marginal-mode contribution

   −(1/64) Π[(∫V(v)dμ(v)) (∫ Q_p(n) log ν(n) dΩ(n))].

This follows from the Frullani identity ∫₀∞[e^(−ε a²ν)−e^(−ε a²)] da/a=−(1/2)log ν and domination uniform in ν bounded above and below; replacement of the finite wedge lower endpoint by 0 has vanishing effect by pointwise convergence and the uniform log bound. Independent bounded v profiles tending to 1 do not alter this shift formula. The conditional angular log moment is not automatically zero: for ν=1+δ n_t n_x its derivative at δ=0 is 4|z_p|²t_p times the real exact moment ∫n_t² n_x²(1−n_t²)dΩ=4/105 (imaginary part zero). Nonetheless the *global* displayed shift may vanish by the remaining v or external orientation averages; no nonvanishing claim is made for the rigid Gaussian family without computing them.

## Stronger final-average result for fixed anisotropic heat forms

There is a useful distinction between a fixed externally oriented p and the final projected amplitude which includes its azimuthal average about t. In the latter case, for any fixed positive-definite quadratic form q_u in the chosen t-coordinate frame, independent of p, the preceding Frullani shift **vanishes after projection**, even if q_u mixes top and transverse coordinates. This is an exact common-mode cancellation, not an assumption of rotational symmetry of the modified individual stars. Under a transverse rotation by φ, the two components of L_n have weights 0,−1, the components of E have weights −1,−2, and those of F have weights 0,−1, directly in the archived star formulas. Thus V rotates with weight −1 (both terms: z·det(E,L) and det(F,L)). Its absolutely convergent integral J(p)=∫V(v;p)dμ(v) has J(R_φp)=e^(−iφ)J(p). The rest of the p-dependence in Q_p is |z_p|²t_p, invariant under R_φ, while the logarithmic n integral for fixed q_u does not depend on p. Averaging these factors over φ gives zero. If the quadratic form rotates with p, or p is fixed without this angular projection, this cancellation is not asserted.

The same quantitative O(√ε_u+√ε_v) holds for independent centered or bounded-translated fixed positive-definite q_u,q_v in the finally averaged amplitude, now without the half-turn restriction on q_u. For centered u write the radial integral of the anisotropic-minus-isotropic factors as the full Frullani term minus the integral over [0,2max(c,1)]. The latter is bounded uniformly by min(C,C ε_u(1+c)²), hence by C√ε_u(1+c). This uses both positive definiteness and the elementary difference of the two scalar exponentials. On the full log term replace the independent v Gaussian by one; this costs O(√ε_v) after integrating |V(v)|(1+c), because |1−e^(−ε_v q_v(v−b_v))|≤C√ε_v(1+c). The remaining unweighted full log term is exactly killed by the azimuthal external average. Bounded u translation changes the centered comparison by the same O(√ε_u) argument already proved. This is a result about the *p-averaged physical entry* for fixed coordinate matrices, not uniformity over unbounded matrix condition numbers, external-p dependent profiles, changes to the pre-reduction propagator, or new residue branches. Since the corrected complete entry is strictly positive, sufficiently small such parameters preserve positive real part (and the positive real sign for reality-preserving profiles); no explicit numerical cutoff threshold is asserted here.
