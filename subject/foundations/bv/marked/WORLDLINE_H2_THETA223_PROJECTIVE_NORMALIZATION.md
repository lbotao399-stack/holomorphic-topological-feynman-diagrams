# Independent H=2,T=1 theta223 replay of the universal projective Wick theorem

Use relative blocks (y,x,w,b,c), interleaved anti-top (bar z_1,bar z_2,u) in each block, and ordered arms [x,y−x], [w,y−w], [b,c,y−b−c]. Let f=z_(x,1) z_(w,2) z_(b,1) z_(c,2). The general projective formula gives exactly

    Λ(f)=+128 π^(27/2)/15,

agreeing with the established fixed hub-cutoff result in this orientation. The calculation below uses the global projective Schwinger integral rather than assuming equality of contact limits from internal-first arm integration.

## Exact evaluation

Write s_(ij)=1/λ_(ij), S_i=Σ_j s_(ij), R=Σ_i 1/S_i and D_i=(Π_j s_(ij))/S_i. Conditional on the shared hub, the internal complex Gaussian covariance of arm i is diag(s_(ij))−s s^T/S_i, restricted to its k_i independent increments, with determinant D_i. The Gaussian mass from internal arm i is π^(5k_i/2) D_i^(5/2) exp(−|y|²/S_i).

To compute the Wick source transfer, extract the cofactor missing the hub du. Within each arm the residual contraction is alternating in its k_i+1 contracted vectors. Subtract parallel copies of v(y) to make the last vector v(y), then the selected k_i holomorphic factors match exactly the k_i prescribed distinct antiholomorphic directions. All antiholomorphic-antiholomorphic pairings vanish; any top-top internal pairing repeats the top direction in the residual arm determinant and vanishes. Any unpaired mean from an internal contracted vector is parallel to v(y) and also vanishes. The one legitimate set of Wick pairings supplies the covariance determinant D_i, including both assignments in the two-increment arm. The purely antiholomorphic hub cofactor now contributes (u_y/2)^3 times its orientation sign σ. Dividing by the omitted hub Euler slot u_y/2 gives conditional Jf expectation σ (u_y/2)^2 Π_i D_i. The independent tiny exterior replay determines σ=−1 by evaluating the formal internal contraction vectors (e_1,e_2,e_1,e_2), hub vector e_top, and computing the whole ordered wedge in the 15-component anti-top basis. No sign is read off a general magnitude formula.

Integrating the hub Gaussian gives π^(5/2)/(8 R^(7/2)) for (u_y/2)^2. Since total internal dimension is four 5D blocks,

    Gλ(0)=−π^(25/2)/8 · R^(−7/2) Π_i D_i^(7/2).

The general prefactor is (-1)^E C_(2,5)=−4^5. Under coordinatewise reciprocal substitution λ_e↦s_e the projective volume supplies Π_e s_e^(−2), because λ_i dλ_others retains s_i times the common full Jacobian. The factor λ_e^(3/2) contributes s_e^(−3/2), canceled by s_e^(7/2) from D_i^(7/2). The remaining density is (S_1 S_2+S_1 S_3+S_2 S_3)^(−7/2). Integrate the three within-arm simplices to obtain the factor S_1 S_2 S_3²/2. In projective gauge S_3=1 this gives the remaining exact scalar

    I=(1/2)∫_0^∞∫_0^∞ x y/(x y+x+y)^(7/2) dx dy
      =(1/2) B(2,3/2) B(1/2,3/2) = π/15.

Hence Λ=+128π^(25/2) I, as stated. Replay [worldline_h2_theta223_projective_normalization_replay.py](worldline_h2_theta223_projective_normalization_replay.py) checks the fixed ordered quotient sign, covariance minor, exact beta factors and signed answer.

## Cold audit: rank, bridges, and overall phase

- A bridge is included in every spanning tree. In a high-edge tree component e=r and there is no antiholomorphic-surplus argument to invoke; none is needed. The sorted sector has exponent plus one at least r/2. This includes pure bridge cuts and disjoint tree components. For a high edge subset connected on all vertices, r=N, no small-covariance direction remains and the positive measure exponent suffices. For equal-rate ties use any Kruskal tie break; sector intersections have measure zero and the q comparisons remain weakly valid.
- The equality case is `He=(H+1)r` for a proper connected high cluster, not e=r. Its wedge is full degree in the cluster anti/top block and still annihilated by the common contraction vector, hence is zero off the exceptional collision and, by smoothness for finite widths, identically zero. Saturated clusters cannot introduce a missing logarithmic contribution. For a union of independent high components its rank and edge count add, so every nonzero proper cut has strictly positive total margin.
- For finite heat widths the edge radial integral exactly cuts Schwinger α_e at L_e=1/(4t_e). Writing α_e=sλ_e gives 0<s<1/m_0 with m_0=max λ_e/L_e. Gaussian d'χ insertion contributes |X|² after the two exterior integration signs cancel (Euler derivative χ=−|X|²χ). The scale identity follows since dN+(E−1)+HL=dE: after X→X/√s the remaining factor is s^−2 times −∂_mG at m=1/s, hence the result is G(m_0) with positive sign. Independent widths require no comparability.
- Complex volume per H=2 block is dz1 dz2 dbar z1 dbar z2 du = +4 d(Re z1) d(Im z1) d(Re z2) d(Im z2) du, so C_(2,5)=+4^5. The seven negative primitive signs then give the prefactor −4^5, not a hidden sign from projective inversion, where positive volume is used. The H=2 explicit positive result therefore independently checks the massive Wick formula's phase as well as magnitude.

Scope remains the fixed ordered radial exterior Leibniz sum. Neither arbitrary mark weights nor arbitrary graph periods are evaluated.