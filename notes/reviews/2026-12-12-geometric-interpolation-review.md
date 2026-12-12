# Independent review of complete-support geometric interpolation

## Exact reconstruction argument

The original reciprocal polynomial is homogeneous, and the existing
`ReciprocalPlan` proves its complete allowed exponent set from the graph's
degree and graphic-flat bounds. The new method uses every member of that
set. It does not infer a smaller set from previously observed zero values.

Write an allowed exponent vector as `alpha`, and let `B` be one plus the
proved individual degree bound. Encoding it as

\[
\sum_j \alpha_j B^j
\]

is injective because every digit lies between zero and `B-1`. All original
homogeneous exponents, including the exponent of the edge used to choose
the earlier projective chart, are included. Reordering edges of the wheel
only permutes the coordinates of both this encoding and the sampled
conductances; it does not identify different monomials.

For an accepted prime `p`, the implementation requires every code to lie
strictly below `p-1`. It certifies a primitive generator `g` by the complete
prime factorization of `p-1` and the nonvanishing order tests for every
prime divisor. The nodes `r_i = g^(code_i)` are therefore distinct.

Let `N` be the number of allowed monomials and `c_i` their coefficients.
Sampling the original polynomial at conductances
`(g^(m B^0), g^(m B^1), ...)`, for `0 <= m < N`, gives

\[
s_m=\sum_{i=1}^{N}c_i r_i^m.
\]

Define `P(z) = product_i (z-r_i)`. The rational generating function is

\[
\sum_{m\geq0}s_m z^m
=\sum_i\frac{c_i}{1-r_i z}.
\]

Multiplying by `z^N P(1/z)` gives a polynomial of degree at most `N-1`.
Consequently its complete value is obtained from the first `N` samples:

\[
z^{N-1}H(1/z)
=\left[z^N P(1/z)\sum_{m=0}^{N-1}s_m z^m\right]\bmod z^N,
\qquad
H(z)=\sum_i c_i\prod_{j\ne i}(z-r_j).
\]

The implementation's two polynomial reversals and truncated product are
exactly this identity. Evaluating it at each distinct node yields

\[
c_i=\frac{H(r_i)}{P'(r_i)}.
\]

Every denominator is nonzero because the nodes are distinct. Thus the new
algorithm inverts the full square Vandermonde system; it is not an
underdetermined reconstruction or a probabilistic sparsity assumption.
The subproduct tree only accelerates exact polynomial multiplication and
division in the same finite field.

## Original graph domain and arithmetic

For the five-spoke five-loop wheel, the original polynomial has ten
conductance variables, total degree sixteen, and individual degrees at
most four. Its complete proved support contains 168,530 exponents. The
base-five codes are less than `5^10 = 9,765,625`, below the orders of the
accepted fields. After reconstruction the code restores all 387,632
positions of the original lower-set archive, including the positions
proved to vanish by the homogeneous support bounds.

A finite-field circuit pole is never assigned a replacement value. If any
geometric sample is singular, the implementation abandons that entire
sample sequence and uses the established complete positive-grid
interpolation. Both routes return the same coefficient array with the
same original meaning. The original integer denominator, coefficient
height and strict Chinese-remainder stopping inequality are unchanged.
The final comparison against the original scalar sampler, rational chain
integrals and scalar-period reduction remains required.

## Independent controls

The [review program](verify_20261212_geometric_interpolation.py) constructs
complete multivariate polynomial spaces over three finite fields. It
directly evaluates every original monomial, forms the square Vandermonde
matrix, and solves it using plain integer Gauss elimination, independently
of the FLINT polynomial and remainder-tree implementation.

Every basis vector, a vector with many nonzero coefficients, and the zero
vector recover the same complete coefficients. The controls check 1,254
coefficient values against independent elimination and 1,086 independent
multivariate monomial values. Duplicate codes, an exponent equal to the
primitive-root order, negative exponents, a composite modulus, empty
support, and duplicate nodes are rejected.

The [receipt](2026-12-12-geometric-interpolation-review.json) binds the
reviewed source by its SHA-256 hash. This finite linear-algebra check is
distinct from the producer's fresh reconstruction of the entire original
graph-435 archive. That separate control passes at all three reconstruction
primes and reproduces all 387,632 positions, including 118,780 nonzero
integer coefficients, with SHA-256
`4e8bd036d5e2bdd09facbe727370c89cfe1421222a0ff4b3f8662971f465cae0`.
The producer also checks the identical canonical support on all 120
original five-spoke graphs. Its deliberately injected pole control tests
the complete positive-grid fallback; it is not a claimed physical pole.
The proof above, together with the already
proved support and height bounds, supplies the unrestricted algebraic
justification; a finite collection of probes is not being used in its
place.

## Score scope

This is a computation method for the existing graph census. It earns no
additional evaluator credit, changes no source or normalization, and does
not close a partially evaluated census by itself.

```sh
python notes/reviews/verify_20261212_geometric_interpolation.py
```
