# Source factorization and the full antisymmetric two-plane

Consider the ordered six-loop graph with primitive axis 03 and ear 0–7–3, in exactly the previously evaluated orientation. The injections λ=(λ₀,…,λ₇) are balanced. Denote its fully integrated signed coefficient by K(λ). This note is a source-degree statement, not a new numerical evaluation of the coefficients.

**Factorization.** On the balanced source hyperplane, K(λ)=λ₆ λ₇ L(λ) for a homogeneous degree-four polynomial L. In particular fixing λ₆ and λ₇ leaves total degree at most four in the other balanced variations. Fixing the entire reflection-even source component leaves an odd cubic of two variables on the corresponding antisymmetric source plane.

The established global Stokes reduction writes K as λ₇ times an oriented sum of four singleton-face terms, with five linear holomorphic current factors on each face. The ear adds only linear injections at original vertices 0 and 3. Thus K/λ₇ is a homogeneous degree-five polynomial, initially defined by the face formula even at λ₇=0. When λ₆=0, the two W5 faces have identical quotient injections: merging original vertex 6 with one or the other rim terminal adds zero. The canonical quotient edge order and directed orientation coincide, while the two outward signs are opposite, so these faces cancel.

For both marked W4 faces, the relative transfer removes the primitive-axis parallel pair. In the common canonical ordering the original vertex 6 maps to canonical vertex 0, of degree two. Its injection is λ₆; neither the ear nor the rim contraction changes this. Both directed marks miss canonical vertex 0. It suffices to prove that the marked W4 density vanishes on the entire hyperplane of zero injection at a degree-two vertex.

## Degree-two neutral-vertex vanishing, before the time integral

Choose link orientations outward from the degree-two vertex v towards a,b. Let their times be t₁,t₂ and set x=t₁+t₂, q=t₁/x, using another edge as the projective gauge. In each cycle, the coefficients of the two outgoing links are opposite by conservation at v. Consequently the real horizontal row on these two links is a common cycle column times r₁ dt₁−r₂ dt₂, with r₁=(X_v−X_a)/t₁ and r₂=(X_v−X_b)/t₂ for the real Gaussian positions X. It decomposes as

    r₁ dt₁−r₂ dt₂ = ((X_b−X_a)/x) dx + x(r₁+r₂) dq.

The dx coefficient is independent of X_v. Given the other positions, the Gaussian mean of X_v is (t₂ X_a+t₁ X_b)/x, so r₁+r₂ is linear in its centered fluctuation. All other real coefficients are independent of that fluctuation. The same change of variables in the holomorphic row gives dq coefficient x(y₁+y₂), equal to x times the injection at v by the grounded Kirchhoff equation. It is zero at zero injection. A top exterior form in the projective time variables must contain dq once, hence it can only come from one real row and carries one centered Gaussian factor. Conditional expectation annihilates it. A purely holomorphic current mark does not change this parity.

This vanishing is exact at all positive times, for every balanced source with λ_v=0, not only a collection of time samples and not a result of integrating two nonzero time charts. It proves both W4 terms vanish when λ₆=0. Therefore the polynomial K/λ₇ vanishes on that linear subspace of the balanced source space, and ordinary polynomial division gives the factor λ₆. The factorization is global in the stated sources but uses this graph and this ear/axis reduction.

## Antisymmetric plane

The reflection fixes vertices 0,3,6,7 and exchanges 1↔5 and 2↔4. It reverses the signed face sum. Fix any reflection-even balanced source S; write the deviations as

    U(a,b)=(0,a,b,0,−b,−a,0,0).

Then K(S+U(a,b))=−K(S+U(−a,−b)). Since λ₆,λ₇ stay fixed and the restriction has total degree at most four, it contains only homogeneous degrees one and three in (a,b):

    A a + B b + C₁ a³ + C₂ a² b + C₃ a b² + C₄ b³.

This includes the original source line a=b=s and supplies genuinely new lines, for example a=0,b=s or a=s,b=0. No values or signs of the new coefficient combinations are claimed. If the original line has a simple positive zero, the polynomial implicit-function theorem also preserves a nearby simple zero under a small change of ratio b/a (the zero and its shift depend on the still-unknown cubic coefficients); away from its zeroes, strict signs persist on every compact interval by continuity.

As an independent exact all-time control restricted to the anti-plane, the companion script collects the homogeneous fifth-degree marked W4 Wick numerator at six projective source directions. With the leading at-infinity coefficient zero, the remaining degree≤4 one-variable polynomial vanishes at five distinct affine nodes, so the dense control establishes identically zero quintic on that plane. The conditional Gaussian argument above is stronger: it covers all zero injections at the degree-two canonical vertex, not only the plane.
