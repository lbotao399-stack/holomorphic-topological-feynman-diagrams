# Negative phase: large-normal overlap and the exact quartic tail

Continue the separated negative contact core at T=−iε. Use R=(x+z)/ε and normal coordinates τ=Rt, ν=R(v−s0/2), w=τ/2+iν, N=|w|. Work where 1≪R, εR≪1, and in the angular-to-normal overlap L<N<cR for fixed sufficiently large L and small c. This is an annular overlap, not an estimate on the far non-diagonal cube.

## The complete quartic model has an exact nonzero inverse fifth-power tail

Normalized leading stars are B=−(w+i)/2 and D=w. The source is Q4=−4(1+i)(1−iw)^4/45045. The physical per-dR model coefficient includes phase exp(−9iπ/4), and the Jacobian half precisely cancels the factor two in dτ dν=2d²w. For N large each star has principal branch, not a product phase assigned after multiplication. Ignoring relative O(N^−1) shifts, B differs by the positive scale 1/2 from −w, and the replacement has only O(N^−1) angular cut-width error. For w=N exp(iφ), the leading angular factor of w^4(−w)^−11/2 w^−11/2 is −i sign(φ) exp(−7iφ), whose exact angular integral is −4/7. The radial measure yields N^−6 dN and hence 1/(5 L^5). Restoring the phase and the positive star scale proves

complete model tail for N>L = 1024/(1576575 L^5) + O(L^−6).

The signed coefficient is positive real and nonzero. Errors in replacing the polynomial, shifting the nonzero stars or moving the cut strips each give an extra N^−1 even after angular integration, so the bound applies to the principal signed model and not merely a pointwise approximation off fixed angular sectors. There is no model logarithm.

## Actual matched annular estimate and regular endpoint subtraction

Let s=z be the original longitudinal variable, of order εR here; the original transverse modulus is of order εN on this large-normal annulus. In the exact source's singular angular branch, the double filtration proved in the contact-core note bounds the source by its s^8 degree-four joint jet plus O(s^9(ε+|w_original|)^4+s^7(ε+|w_original|)^5), after extracting T^(9/2). Together with the exact star expansions this gives, against unit bounded smooth angular tests or complete angular integration, an actual-minus-leading-model error on L<N<cR bounded per dR by
C ε³ R^(5/2) [ εR L^−5 + R^−1 L^−4 ].
Indeed star magnitudes are uniformly comparable to their linear sizes on this annulus, and pointwise non-cut relative errors and cut-strip widths are O(εR+N/R). Integrating these factors against N^−6 is sufficient. A missing model region N>cR is O(ε³R^−5/2), agreeing in order with the regular-angular large-R description where v,t move an order-one distance from the diagonal. This observation is an order match, not an identification of non-diagonal coefficients.

The actual regular joint degree-nine jet has the exact T divisor. Its numerator is bounded by C ε s^8 |w_original|^8. Thus per dR its absolute normal tail from L is O(ε^(7/2)R^(5/2)L^−1). Comparing its nonlinear stars to their tangent versions adds only an O(ε^(7/2)R^(5/2)[εR/L+(log R)/R]) shape error when the near-vertex longitudinal leading scale is also used. The log here comes from integrating N^−2 times N/R and is suppressed.

For the higher regular remainder, subtract the *actual angular endpoint* integrand at the same physical spatial point rather than comparing to a raw singular-source approximation. The original Cartesian remainder estimate is C s^7(ε+|w_original|)^10, with corresponding analytic derivatives. On |w_original|≫ε its difference from T=0 is bounded by C ε s^7 |w_original|^9 by the Taylor/Cauchy derivative bound. The exact star magnitudes are comparable to s|w_original| and |w_original|; their variations from T=0, and the angular widths between their cut strips, are relative O(ε/|w_original|). The annular angular bound remains valid on those strips by applying absolute numerators to strips of that width. The radial difference then integrates as ε s^(3/2)∫dr/r per ds. Equivalently this is O(ε^(7/2)R^(3/2)(1+log R)) per dR. In the standard intermediate s interval up to a fixed small endpoint radius, the latter remainder is O(ε(1+|log ε|)) after integration. It does not yield an order-one logarithm or extra finite part. The leading singular jet's ordinary higher longitudinal powers are not discarded by this statement; to use a much wider longitudinal range one must retain its full s-dependent tangent coefficient.

In particular on R of order ε^−1/4, all these annular contributions are small (the leading per-dr normal coefficient is of the earlier ε^(17/8) order, with an L^−5 normal tail), and none is a local order-one correction. No proof is claimed for the other angular degeneracies, unbounded non-diagonal tail or full negative exceptional finite part.

The standalone replay verifies the signed angular integral, exact prefactor, and radial powers including the one suppressed logarithmic exponent. Source and geometry prerequisites are the exact quartic and double filtration from [the separated compact contact core](NEGATIVE_LARGE_R_DIAGONAL_CONTACT_CORE.md), and the earlier regular T-divisibility and Cauchy remainder estimates used by the tilted untrimmed benchmark.

Independent exact standalone replay passed. This controls only the stated normal annulus and tangent model.
