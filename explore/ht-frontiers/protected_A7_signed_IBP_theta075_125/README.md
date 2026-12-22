# A four-axis signed integration-by-parts certificate on [3/4, 5/4]

For the [same physical protected held-width ray](../protected_A7_signed_IBP_theta1/README.md), with only the width of edge (6,7) varied, the complete four-active-width integral satisfies **\(A_7(\theta)<0\) for every raw \(\theta\in[3/4,5/4]\)**. This extends the preceding interval \([49/50,51/50]\). It does not connect the separate near-zero and high-width sign regions.

Write \(x=(x_0,x_1,x_2,x_3)\) for the integrated positive widths, \(a,d\) for the multiaffine determinant polynomials, and \(U\) for the reduced signed numerator. Thus \(A_7=-720\cdot10^{28}\int U/(a^{3/2}d^7)\). For each \(j\), write \(U=\sum_{i=0}^6 x_j^i h_{j,i}\). The [manifest](coefficients.json) stores two arrays \(C_L,C_R\), in that order, each of 196 integers flattened in \(j,k,i\) order (\(j=0,\ldots,3\), \(k=1,\ldots,7\), \(i=0,\ldots,6\)). Set
\[
Q_j=\sum_{k=1}^7\sum_{i=0}^6
 [(5-4\theta)C_L(j,k,i)+(4\theta-3)C_R(j,k,i)]x_j^k h_{j,i}.
\]
Add the four total derivatives of \(Q_j/(2\cdot10^6 a^{3/2}d^7)\). With common denominator \(4\cdot10^6 a^{5/2}d^8\), the new numerator is
\[
P=4\cdot10^6 adU+\sum_j[2ad\,\partial_jQ_j-3(\partial_ja)dQ_j-14a(\partial_jd)Q_j].
\]

On the closed parameter interval each coefficient of each Boolean active monomial of \(a,d\) is strictly positive. This follows from the exact endpoint tests and their affine dependence on \(\theta\); a common uniform lower bound is therefore a positive constant times \(\prod_i(1+x_i)\). Each primitive is zero at \(x_j=0\), goes to zero at infinity as \((1+x_j)^{-3/2}\) for fixed other widths, and in the remaining coordinates has the factor bound \(\prod_{i\ne j}(1+x_i)^{-5/2}\). The absolute integrands for the original integral and the four derivatives have a product \(\prod_i(1+x_i)^{-5/2}\) majorant. Fubini gives zero for each integrated derivative.

The degree of \(P\) is at most eight in each active variable and at most nine in \(\theta\). The exact checker evaluates the polynomial at \(\theta=1,\ldots,10\) and reconstructs its coefficients by finite differences. For every one of the \(9^4=6561\) active monomials it verifies strict positivity of the ten Bernstein coefficients on \([3/4,5/4]\) after positive denominator clearing. This is a joint affine interpolation of the primitives, not an interpolation of endpoint signs. Positivity of \(P\) and the exact boundary identities prove the negative physical sign. The checker passed an independent cold replay; it uses neither quadrature nor a numerical optimizer.

Run without Python optimization:
`python3 check.py AFFINE_JSON LAYER_MANIFEST_JSON coefficients.json < U_LAYER_STREAM`.
Use the same recomputable authenticated input layers as the [preceding certificate](../protected_A7_signed_IBP_theta1/README.md); the signed arrays are not included. SHA-256 of the exact coefficient file: `61bbd5a88059dcb0ca00975424d925c5a3d7f0a56322f52b4703091da62c8454`.

## Extensions without new primitives

The same numerator and exactly the same two integer packets also pass all 65,610 positivity tests on each of the two strips \([18/25,3/4]\) and \([5/4,32/25]\). The determinant endpoint check now uses the wider endpoints. Thus the full negative-sign interval certified by the three overlapping-at-endpoint Bernstein expansions is **\([18/25,32/25]\)**. This extension also passed independent cold replay. No change to the private signed inputs or to the public coefficient manifest is needed.
