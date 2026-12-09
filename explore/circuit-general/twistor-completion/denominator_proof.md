# Complete joint-fraction denominator

The original five-loop twistor numerator is kept unchanged. The established
series reduction expresses its remaining current determinant as an affine
matrix in the chain fractions, of size at most nine. Its total fraction
degree is therefore at most nine. The existing chain-degree theorem bounds
the degree in each chain simplex by four. Both statements apply before any
source specialization or polynomial interpolation.

Eliminate the last barycentric coordinate in each chain simplex. This is an
integer affine substitution. With the original integer sources, the complete
numerator still has integer coefficients. For a simplex with `d` independent
coordinates and a monomial with nonnegative exponents `a_1,...,a_d`, its exact
ordinary-volume moment is

\[
\int_{x_i\geq0,\;\sum_i x_i\leq1}
 x_1^{a_1}\cdots x_d^{a_d}\,dx_1\cdots dx_d
=\frac{a_1!\cdots a_d!}{(d+a_1+\cdots+a_d)!}.
\]

Across all chain simplices the moments multiply. The least common multiple
of the denominators of **every** product moment with total degree at most
nine and degree at most four in each block consequently clears every
coefficient of the full integrated polynomial. The substitution from
resistances to conductances and the original complete support restriction
are unchanged. No coefficient or source is discarded.

| Positive simplex dimensions | Full bounded monomials | Original product denominator | Joint denominator |
|---|---:|---:|---:|
| 1,1,1,1,1,1 | 3745 | 46656000000 | 259200 |
| 2,1,1,1,1 | 3325 | 4665600000 | 1555200 |
| 2,2,1,1 | 2905 | 466560000 | 3110400 |
| 2,2,2 | 2485 | 46656000 | 15552000 |

The old Hadamard and Cauchy argument remains valid. The new integer
coefficient bound is obtained by inserting the new exact denominator into
the same squared-norm formula and taking the exact integer ceiling of its
square root. Every original integer basis, determinant sign, source factor
and original-bound identity is still independently checked. Reconstruction
still requires the accepted-prime product to exceed twice this proved bound.

`joint_denominator.py` enumerates the entire bounded monomial domain and
archives a digest of all exact moments. It does not infer a denominator
from a sample of reconstructed coefficients. Its certificate contains the
earlier denominator and height fields, permitting the unchanged earlier
certificate to be recovered and verified before the joint improvement is
checked. Earlier case records retain their existing certificates.

`denominator_controls.py` independently enumerates the domains and computes
their moments by repeated one-coordinate beta integration, expressed with
binomial coefficients. All 12460 moments agree, including the least common
multiple and the complete moment digest. It also checks every coefficient
of the five previously completed independent original polynomials, verifies
their exact integer divisibility under the denominator change, and compares
the original grounded-Laplacian numerators at ten rational resistance
points. Altered denominators, height bounds and moment digests are rejected.

This certificate accelerates the existing exact reconstruction; it supplies
no census value before the original rational-fibre, density and period
checks have passed.
