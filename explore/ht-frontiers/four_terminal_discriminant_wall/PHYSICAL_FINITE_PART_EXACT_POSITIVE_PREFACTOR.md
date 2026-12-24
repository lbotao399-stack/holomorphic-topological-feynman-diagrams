# Exact physical normalization of the finite-part quartic

For the corrected regularly normalized angular source F_s (without any optional positive source factor S), define C=lim_{s→∞} s F_s(−s) on the separated physical pin domain. Use z=1/b, q=(1+z)t/(1+t), M(q)=E_arc[(1−qx)^−1/2] and m(q)=E_arc[x(1−qx)^−1/2]/M(q). The exact identity, not only a sign rule, is
`C=M(q) (1+z−q)²/(1+z)³ * P_C(q,z,m(q))`,
where P_C is the literal quartic in the global fixed-q finite-part atlas. In the original all-ratio row notation this is
`C=− M(q) z³(1+z−q)^4/(1+z)³ [A(b,t)+B(b,t)m(q)]`.
Both displayed scale factors are strictly positive and analytic at every separated physical pin. In particular a simple reduced quartic zero is a simple zero of this actual C, without any additional multiplicity assumption.

## Finite part and the normalization

The corrected angular source weights U_j(x,z,k), j=0,…,3, have exact divisibility by x^j; the replay literally checks this from the physical source. Write P_j=U_j/x^j. At negative phase −s, substitute a=sxv in the angular integral in v. Then
`s F_s(−s)=(1/π)∑_(j=0)^3 (−1)^j ∫₀¹ x^(-3/2) P_j(x) [(1−x)^(-1/2)(1−qx)^(-3/2)] γ(j+1,sx) dx`,
with the lower incomplete gamma. Let Ψ_j denote the regular weighted P_j multiplying x^(-3/2); subtract its constant at x=0. The remainder is dominated by an integrable function and tends to j! times its integral. For the constant term use
`∫₀¹ x^(-3/2) γ(j+1,sx)dx = 2 Γ(j+1/2)√s − 2 j! + O(e^(−s) s^j)`.
This follows from Tonelli for the integral over the full rescaled positive axis and the explicit tail of the incomplete gamma at integer j. The exact combination of Ψ_j(0) Γ(j+1/2) vanishes, as independently checked in the symbolic replay. The surviving coefficient is exactly the finite part of the physical x integral with T=∑(−1)^j j!P_j; no undisplayed finite boundary term is discarded.

Use the tilted arcsine measure w(x) dx=dx/[π√(x(1−x)(1−qx))]. In this measure the finite-part rational multiplier is T/[x(1−qx)]. For a rational h put
`D h = x(1−x)h′ + [ (1−2x)/2 + qx(1−x)/(2(1−qx)) ]h`.
Then w D h is the derivative of `h √[x(1−x)/(1−qx)]/π`. The exact source replay subtracts h proportional to 1/x to remove the x=0 pole, h constant to remove the 1/q pole, and h=(1−qx)x^i to remove successive degree≥2 polynomial terms. The constructed h has at most a simple pole at x=0 and is regular at x=1; its primitive is x^(-1/2) times a regular function at zero (zero constant finite value) and vanishes at the right endpoint. Hence these exact derivatives have zero integrated finite part. The remainder is exactly
`[(1+z−q)²/(1+z)³] [A_new(q,z)+B_new(q,z)x]`,
which the script independently checks against the original A,B expressions. Integration now gives the stated physical C.

As endpoint checks, at t=1 (z=2q−1) this reduces precisely to the public collision normalization `(1−z)²(1+z) M(q)(2q m(q)−1)/4`; at z=1 it is the finite tilted x moment from the surviving negative angular weight U_0. The identity is asserted at separated pins and does not identify the analytic boundary extension with a direct collided graph.

Portable symbolic replay author EXIT0. It verifies normalization and exact analytic factor, not any bounded-phase census.

The independent symbolic replay reproduced the complete rational residual and exact positive normalization at all separated physical pins. Consequently the simple reduced roots in the [global finite-part atlas](GLOBAL_Q_FIBER_FINITE_PART_ATLAS.md) are also simple zeros of the original normalized physical C. This does not itself count the complete finite-phase roots.
