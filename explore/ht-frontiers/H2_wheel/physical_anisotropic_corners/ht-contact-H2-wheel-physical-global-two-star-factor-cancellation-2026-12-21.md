# Global both-star cancellation **before** the split integration of the physical H2 wheel

For the complete signed D4-averaged Q/8 wheel, **each of the 24 nonempty angular numerator channels contains both split-star quadratics as exact factors, and each factor occurs exactly once**. This holds symbolically for all outer rates a,b and all six effective split conductances, before evaluating the angular factors or integrating split variables. Thus the natural common split denominator can be lowered from (UV)^(13/2) to (UV)^(11/2). This is a graph-source-level source cancellation, not an integrated sign or a general all-graph claim.

## Conductances and exact finite certifying identities

For x=(x_1,x_2,x_3) in the split cube and c=(a,b,1), set u_i=c_i x_i, v_i=c_i(1−x_i). The separate rate powers times split monomials combine exactly into u^(5−m) v^(5−n). Put
    U=u1 u2+u1 u3+u2 u3,   V=v1 v2+v1 v3+v2 v3.
Use source edge order (e0,e1,e2,e3,e4,e5,e6,e7) as in the angular D4 reduction; the row labels are m=(e1,e0,e4), n=(e2,e7,e6), k=e3, l=e5, M=sum m, N=sum n. The source Q coefficients c_e are signed, not absolute. For each fixed angular label (k,l), set z=18−k−l and define C_M as the exact grouped polynomial sum of c_e u^(5−m) v^(5−n) for this label and this M (hence N=z−M). The unnormalized split numerator in that angular channel is
    N_(k,l)=sum_(M,N) U^(M−4) V^(N−4) C_M,
where every physical row has M,N≥4. Shape/angular Euler factors depend only on (a,b,k,l) and therefore are not involved in the polynomial identity.

To test U divisibility, only C_4 can contribute a remainder. The replay proves **every** C_4 is divisible by U, including the one identically zero group, and similarly C_(z−4) is divisible by V. The boundary polynomials before division have 816 aggregate monomials per orientation, and their exact single-factor quotients have 332 aggregate monomials per orientation, across 23 nonempty boundary blocks. These are hard multivariate integer polynomial divisions over six independent conductance indeterminates. U and V are coprime irreducible ternary quadratics in disjoint variables; they therefore divide the total numerator as a product.

For sharp multiplicity, after dividing by U the first possible residue modulo U is, up to the independent nonzero factor V^(z−9),
    V(C_4/U)+C_5.
The symmetric test applies to V. Both reduced residues are **nonzero for every one of the 24 angular labels**, with exact remainders in the same source replay. No channel can be canceled by a second power of either star on its own. This is a sharp per-label statement; across different angular channels further special-shape cancellations would require new evidence.

## Explicit reduced prescription

For rows with M,N≥5 simply replace U^(M−4)V^(N−4) by U^(M−5)V^(N−5). For the M=4 boundary insert its exact quotient C_4/U times V^(z−9). For the N=4 boundary use the reflected quotient; no M=N=4 group occurs. This gives literal equality of the physical integrands on the domain with nonzero stars, and by absolute integrability equality of their complete split integrals. The algebra remains valid under any reweighting of the angular channels by factors depending only on (a,b,k,l). It explains the previously found exact (q−5)(q−R) factors in the special off-balance line, but is not restricted to that line or a=b. The power 11/2 remains half-integral, so neither the verified elliptic line module nor the balanced length-two logarithmic obstruction is thereby erased; their exact classes came from the same physical differential.

The standalone replay reconstructs Q from the original physical D4 source, multiplies each quotient back exactly, and verifies all sharp multiplicity residues and census counts. No bivariate probing, fitted identity, or resort to special angle values enters the proof.

## Equivalent reciprocal cut criterion

The cut triples in the original Q edge order are (e1,e0,e4) incident at rim vertex 2 and (e2,e7,e6) incident at rim vertex 4. For the outgoing triple write p_i=1/u_i. Then U=(u1 u2 u3)(p1+p2+p3), and the degree-four cut component Q_(M=4) is exactly C_4 divided by the common reversal monomial in the u's and v's. Therefore C_4 divisible by U is equivalently a single **linear reciprocal-cut conservation identity** in the original variables: the cut-degree-four component vanishes upon p3=−p1−p2. The same applies to the second vertex. This is also a cheap symbolic test for other projected graph sources, provided their angular sector labels and independent split conductances are genuinely defined: if their minimum source cut degree is d, exactly the homogeneous degree-d part controls whether the effective star power drops once; a second reduction tests the next homogeneous degree plus the once-divided lower part as exhibited above. No general Wick cancellation is assumed; in this graph all 24 labels satisfy the first identity and fail the second.

## Strictly negative lowest outgoing faces, already branchwise

All 332 coefficients of the first-star boundary quotients C_4/U are strictly negative across their 23 nonempty angular labels; the reflected second-star boundary quotient has the same property. This extra source assertion is independent of the positive Euler angular weights. In particular at any fixed positive rates and fixed strictly positive split direction U_i=λ p_i into the outgoing all-zero corner (with complementary conductances tending to their positive outer values), the entire conditional physical density has leading order λ^(-2) with strictly negative coefficient. Indeed the degree-four cut gives numerator degree 11 under scaling the three u_i together, or degree nine after removing its quadratic star; division by the reduced U^(11/2) then gives λ^(-2). The compact v star and angular factors stay positive, and every higher M contributes strictly higher u homogeneity. This is a local fixed-direction theorem; it does not assume a uniform margin in degenerating direction ratios.

The [standalone replay](ht-contact-H2-wheel-physical-global-two-star-factor-cancellation-2026-12-21-replay.py) was independently run from the signed source with no cached numerical data and completed all assertions.
