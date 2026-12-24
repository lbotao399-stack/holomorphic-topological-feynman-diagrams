# Local repair of the protected four-axis signed IBP certificate

On the same actual fixed-source, fixed-other-width A7 ray, the integral is **strictly negative for every raw held width in \([13/20,3/4]\)**. This interval overlaps the [independently verified \([18/25,32/25]\) band](../protected_A7_signed_IBP_theta075_125/README.md), so the combined connected band is **\([13/20,32/25]\)**. It does not bridge to either the separately certified near-zero region or the high-width region.

Use the notation and boundary identities of the [preceding exact certificate](../protected_A7_signed_IBP_theta075_125/README.md). In this patch, the two lists of 196 integers in the [new coefficient manifest](coefficients.json) define the primitives by
\[
Q_j=\sum_{k=1}^7\sum_{i=0}^6[(15-20\theta)C_L(j,k,i)+(20\theta-13)C_R(j,k,i)]x_j^k h_{j,i}.
\]
Set \(s=5\cdot10^6\). Add the four total derivatives of \(Q_j/(2s\,a^{3/2}d^7)\). The new numerator over \(4s\,a^{5/2}d^8\) is \(4s\,adU+\sum_j[2ad\,\partial_jQ_j-3(\partial_ja)dQ_j-14a(\partial_jd)Q_j]\). The exact verifier checks determinant positivity at both parameter endpoints and verifies all \(10\cdot9^4\) integer Bernstein inequalities for the numerator. Its degree bounds and uniform product estimates give the same absolute Fubini and vanishing-boundary justification as before.

Independent exact replay passed. No integration, floating-point optimization, or signed-grid regeneration is required to verify. This shows coefficientwise positivity of the *corrected* integrand, not pointwise negativity of the original. Run `python3 check.py AFFINE_JSON LAYER_MANIFEST_JSON coefficients.json < U_LAYER_STREAM` on the same authenticated inputs as the preceding proof, without enabling Python optimization. The coefficient file has SHA-256 `103d154b94f8a8905296ce7c9a2574f11aa239ea5048667d930c5f38b4822e9d`.
