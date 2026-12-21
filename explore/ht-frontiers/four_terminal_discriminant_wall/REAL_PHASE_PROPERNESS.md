# The finite real four-terminal discriminant is proper over the entire separated-pin domain

**Proposition.** For the corrected physical four-terminal kernel, let b>1, 0<t<1, and consider only real source phase ξ. Over every compact set of these parameters, all multiple real phase roots lie in one bounded phase interval. In particular, the incidence set of a finite phase root with vanishing phase derivative projects properly to the open physical parameter domain, and its image is relatively closed. The endpoint replay regenerates all four source weights and checks the jets over the rational function field. This holds also below the sharp pushed-density threshold; it does not classify the number of finite roots inside the bounded interval, or constrain complex roots or pin-boundary limits.

**Exact normalization.** Write q = (b+1)t/[b(1+t)] and use the positive source gauge
`F(ξ)=(1/π)∑_{j=0}^3 ξ^j ∫₀¹ x^(j−1/2) A_j(x) ∫₀¹ v^j e^(ξ xv) dv dx`,
where `A_j(x)=P_j(x)(1−x)^(−1/2)(1−qx)^(−3/2)` and
`P_j(x)=V_j(1−x)(2/(1+b))^j (1−qx)^2/x^j`.
The raw coefficients V_j are the four rational physical contact-jet weights in the accompanying standalone replay (`replay_real_phase_discriminant_properness.py`), evaluated at τ=t/b. The common factor is the corrected (1−qx)^2. The usual normalized angular source differs by the positive parameter factor 96(1−1/b)(1−t)/[b²(1+t)^3]. Multiplicity and all tail signs below are unchanged if this factor is restored.

The exact endpoint jets in this gauge are
`A_0(0)=−b²/3, A_1(0)=−2b²/3, A_2(0)=A_3(0)=0`;
`A′_0(0)=−b(b−t)/[6(1+t)], A′_1(0)=2A′_0(0), A′_2(0)=A′_3(0)=0`;
`P_3(1)=−(b−t)^2(b−1)^2/[12b²(1+t)^2]`.

**Left tail.** Put s=−ξ>0 and S(s)=sF(−s). Using the finite exponential sum E_j(u)=∑_{l=0}^j u^l/l!,
`S(s)=(1/π)∑(−1)^j j! ∫₀¹ x^(−3/2) A_j(x)[1−e^(−sx)E_j(sx)] dx`.
The bracket vanishes to order j+1 at x=0. Differentiating before any limit gives
`S′(s)=(1/π)∑(−1)^j s^j ∫₀¹ x^(j−1/2) A_j(x)e^(−sx) dx`.
Expanding the analytic jets at x=0 and using the elementary gamma integrals, the s^(−1/2) term cancels and
`S′(s)=K(b,t)s^(−3/2)+O(s^(−5/2)),  K=b(b−t)/(6√π(1+t))>0`.
The estimate is uniform on every compact physical parameter set: on x≤1/2 use the uniform quadratic Taylor remainder of A_j; on x≥1/2 exponential decay dominates the integrable endpoint singularity. Thus S′>0 for all sufficiently large s uniformly on these parameter sets. A zero there cannot be multiple, because at a zero S′(s)=−s F′(−s). Integrating the uniform expansion gives
`S(s)=C−2K s^(−1/2)+O(s^(−3/2))`,
where C is the corresponding positive gauge of the physical finite-part constant. In particular, near any interior point with C=0 there is exactly one far-left zero on the C>0 side, none on the C≤0 side, and escape obeys `s=(2K/C)^2(1+o(1))`. This assertion counts only the far-left tail zero, not all finite zeros when C crosses.

**Right tail.** Substitute y=xv. The j-th contribution to G=e^(−ξ)F is
`ξ^j/π ∫₀¹ y^j e^(−ξ(1−y)) ∫_y^1 x^(−3/2)A_j(x) dx dy`.
The inner integral is `2P_j(1)(1−q)^(−3/2)√(1−y)+O((1−y)^(3/2))` uniformly near y=1. The y=0 endpoint is integrable (at worst y^(−1/2) before the factor y^j). Applying the convergent endpoint estimates separately proves
`G(ξ)=−J(b,t)ξ^(3/2)+O(ξ^(1/2)),  J=(b−1)^2√[(b−t)/(b(1+t))]/(12√π)>0`.
The same differentiated integrals give `G′=−(3/2)J ξ^(1/2)+O(ξ^(−1/2))` and `G″=−(3/4)J ξ^(−1/2)+O(ξ^(−3/2))`. In particular the right tail has no zero, uniformly over compact parameter sets.

Combining uniform tails bounds all simultaneous zeros of F and F_ξ over a given compact pin set. The simultaneous-zero set is closed there by continuity, hence compact. Properness yields relative closedness of the projected finite real discriminant. It disallows any fold component terminating in the interior of pin space merely by escaping to infinite real phase. No claim of global connectedness or a global discriminant graph follows.
