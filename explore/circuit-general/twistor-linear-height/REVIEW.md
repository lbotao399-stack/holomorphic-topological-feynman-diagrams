# Independent internal review of the linear-minor certificate

Reviewed on 2026-12-07 by a separate internal AI agent. This is an internal
mathematical and implementation review, not external peer review.

**Result:** the coefficient certificate and the strict reconstruction
stopping rule are valid for the declared inputs. No source, normalization,
sign, denominator, or coefficient-support omission was found.

## Bound and normalization

The retained matrix and algebraic prefactor reproduce
`current_minor.numerator`: the pivot determinant, complementary-column
denominators, and permutation sign agree with that constructor. The
constructor callback retains its complete linear matrix; its temporary
zero return is discarded and is not used as a claimed graph numerator.

On the original chain simplex, each matrix-entry modulus is bounded by
the sum, over chains, of the largest absolute original-edge coefficient
on that chain. This follows from nonnegative barycentric coordinates
summing to one and applies at every point of the resistance unit torus.
Row and column Hadamard bounds both apply; taking their smaller bound
remains valid. Integrating over the full simplex product contributes
exactly the reciprocal product of the simplex-dimension factorials.
Multivariate Cauchy bounds every coefficient of the integrated
resistance polynomial. Reciprocal reversal is a bijection of its
coefficients, so the same bound applies to the reconstructed polynomial.

The exact Dirichlet denominator clears the integrated coefficients of
the original integral polynomial. The algebraic prefactor denominator
is already included in the absolute bound; it is not an additional
uncleared polynomial denominator. The implementation computes an exact
upward-rounded square root with integer arithmetic.

For rational sources, `_integer_sources` scales each holomorphic
component separately. The numerator has degree equal to the loop number
in each component. Dividing by the product of those component scales
raised to the loop number restores every original coefficient. This
factor is included in the returned denominator. The historical
reconstruction command explicitly restricts itself to integral sources;
the certificate itself supports rational sources.

## Reconstruction and scope

The interpolation retains the full lower set, checks the complete
homogeneous support, and reconstructs every coefficient. A checkpoint
has the existing graph/source/code fingerprint and a checksum, and is
tested again at a fresh homogeneous point. Repeated agreement of
successive reconstructions is not a stopping test.

For graph 58, the independently checked strict uniqueness inequality is

$$
9903519940736477367306812281
-2\cdot4951524753778381712163587860
=470433179713942979636561>0.
$$

The archived payload contains all 174,684 interpolation coefficients,
of which 22,560 are nonzero. Its SHA256, complete length, maximum absolute
integer coefficient, prime product, and coprimality with the denominator
all agree with the certificate. No coefficient was deleted to achieve
the three-prime stopping point.

## Executed independent checks

`python3 explore/circuit-general/twistor-linear-height/verify.py` passed.
It checks four complete small polynomials, including rational source
scalings, one exact zero case, and four complete historical coefficient
dictionaries. Their original grounded-Laplacian density controls also
pass. The verified prior bound reductions are 257 to 107, 263 to 115,
254 to 104, and 268 to 125 bits.

The graph-58 payload and strict inequality above were checked separately.
This review did not rerun its full modular reconstruction; that execution
and its original scalar/fibre integrations are recorded in `case_058.json`
and reproducible through `integrate.py --recompute`.

The new historical value and the improved coefficient bound leave A2
unchanged. They do not close the remaining twistor census or its other
five-loop sectors.
