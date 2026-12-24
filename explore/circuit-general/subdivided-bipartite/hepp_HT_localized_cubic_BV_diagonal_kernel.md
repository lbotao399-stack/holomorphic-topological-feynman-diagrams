# Localized cubic BV test legs: strictly nonzero regulated diagonal kernel

Work in the flat HT complex with Q on scalar functions equal to the Dolbeault plus topological de Rham differential. Use the flat metric convention in which Q*Q on functions is minus the Euclidean scalar Laplacian and heat evolution is the corresponding Euclidean Gaussian. Let u be one real topological direction, and write P_t=Q* H_t. Use fixed ordered cyclic orientation for the cubic vertex. In sl2 choose degree-zero even color elements H,E with [H,E]=2E. Inserting a degree-one external form χ with color H in the cubic dg Lie bracket acts as exterior left wedge by χ times ad_H: the sign from moving the external form through the internal form cancels the graded-bracket exchange sign. Evaluate the resulting two-arm operator on the exterior/color input du⊗E and take its scalar output at x=y=0. This is a genuinely cubic external test leg, not an added dynamical bivalent interaction.

Set R=a+b, τ=ab/R, A=1+4στ for σ>0, and let D be the real dimension. The Gaussian bridge has r=x−y and m=(b x+a y)/R. The second arm derivative index is u because the input is du. For the first arm, each profile component must be included. At r=m=0 every mixed r/m term vanishes because the free Gaussian has vanishing first derivative. The rr piece has only its u/u Hessian and contributes −H_R(0)/(2R) times the u component of the smoothed profile. The mm piece has coefficient −τ/R multiplying the sum of the signed first- and second-arm derivatives of the smoothed profile.

## Any-width localized degree-one leg

Take χ=e^(−σ|X|²) du. Then the only first-arm index is also u, and the smoothed coefficient is A^(−D/2)exp(−σ|m|²/A). The mm contribution adds 2στ/(R A) times its value, so the rr+mm factor is −1/(2R A). Multiplying by open color 2 gives exactly
−H_R(0) A^(−D/2−1) E/R.
The coefficient has strict negative sign at every a,b>0 and cannot cancel on any nonempty finite box [ε,L]². It is a smooth diagonal kernel value at finite heat times, not a distributional UV contact.

## Q-closed localized alternative

Take g=u exp(−σ|X|²) and χ=Q g. This external form is localized and Q-closed (indeed Q-exact). Its heat-smoothed primitive is G=A^(−D/2−1)u exp(−σ|m|²/A). The smoothed u component at zero is A^(−D/2−1). For the mm part, denote the components of QG by (QG)_i and the signed metric derivative in Q* by L_i. Since L_u=−∂_u and sum_i L_i (QG)_i=−∇²G, the full mm derivative sum is ∂_u∇²G(0)=−2σ(D+2)A^(−D/2−2). Thus after doubling by the color factor the exact result is
H_R(0) A^(−D/2−2) [−1+4στ(D+1)] E/R.
On the finite box a,b∈[ε,L], τ≤L/2. If 2σL(D+1)<1 this coefficient is strictly negative throughout the box, and the integrated diagonal is nonzero. The condition is sufficient, not asserted necessary. The open regulated kernel is not a cohomological S-matrix element: the two other tests, propagator cutoff boundary terms, and Ward-completing graph sum have not been taken. In particular this does not claim nondecoupling of a BRST-exact state in a complete physical observable.
