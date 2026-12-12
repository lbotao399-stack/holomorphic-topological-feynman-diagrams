# Independent review: complete three-dimensional physical assembly

Reviewed `explore/circuit-general/physical-assembly/{README.md,verify.py}`
and Paper I's new `sections/assembly.tex`. Ran
`python3 explore/circuit-general/physical-assembly/verify.py --symbolic --compare`.
The default stored-data comparison passed together with all optional checks.

## Original integral and normalization

The five original edge forms have coefficient `pi^(-5/2)` and total
time denominator `(product t)^(7/2)`. The three normalized holomorphic
Gaussians and three real Gaussians contribute
`pi^(3/2) det(L)^(-3/2)`. Using `det(L)=U/product(t)` therefore gives
exactly `1/[pi (product t)^2 U^(3/2)]`. Multiplication by the displayed
marked cofactor yields `lambda_0 lambda_3 omega/(8 pi U^(5/2))`.
This independently recovers the relative factor `-1/(4 pi)` between
the original position form and the circuit kernel.

Restoring `(hbar/(2 pi i))^2` consequently gives
`hbar^2/(16 pi^2)` multiplying the rational Wick sum formed from `K/pi`.
The factor of `i^2` and the minus sign of the form comparison cancel.
The code's one-edge slot contraction separately fixes the classical
field convention; it is not fitted to the desired two-loop image.

The beta integration is also correct. For total first-path and
second-path powers `i,j` at current degree `m`, the three gamma
arguments are `m-i+1/2`, `m-j+1/2`, and `i+j-m+3/2`, with denominator
`Gamma(m+5/2)`. Each current numerator selects two different paths,
so `i,j <= m` and `i+j >= m`. All arguments are positive. The three
half-integer numerator factors divided by one denominator leave exactly
one factor of pi, which the reported rational kernels remove.

## Complete contractions and cohomology statement

Every compatible pairing is enumerated from the original letters in
`(psi c phi)_0 (psi c phi)_1 (psi c phi)_2 O`. Signs are the inversion
count of odd letters in the full paired-then-surviving word. Dividing
the labeled interaction sum by `3!` is the correct interaction
exponential factor; adding a second reflection factor would double-count
the graph quotient. Derivatives on the head insertion use the positive
original current. No contraction or surviving field is discarded.

The full counts are 12, 12, and 6. They give respectively
`2 partial^2(c)/3`, `-2 partial(c) partial^2(c)/3`, and
`partial(c) partial^2(c)/6`. The displayed classical cocycle therefore
has rational two-loop image `partial(c) partial^2(c)/2`, hence physical
image `hbar^2 partial(c) partial^2(c)/(32 pi^2)`.

The higher-order truncation is a separate exact field-counting argument:
an n-loop contribution consumes n dual fields from the insertion, while
both terms in the chosen operator contain two. Odd one-loop order is
zero by the centered real Gaussian. These facts establish the complete
perturbative image of this particular operator.

The matter-ideal argument establishes that both **classical** classes
are nonzero. The quantum image itself is, of course, Q-exact by its
definition as Q applied to the displayed operator. Paper I states the
classical qualification correctly. I requested that the shorter README
make that qualification equally explicit.

## Reproduced checks and scope

All 30 marked Gaussian identities passed symbolically at arbitrary
original times and sources. All 126 bare, first-current, and
second-current source polynomials matched the earlier tables after the
independent calculation. All 30 complete contraction records and the
stored operator images matched. The 169 declared finite jet inputs
satisfy the independently computed tree rule, the classical square,
and the classical/two-loop graded commutator.

These finite Ward checks do not establish arbitrary-input nilpotency.
The general descent identity remains the cited higher-operation theorem.
Nor does this calculation add new scientific credit for the already
known physical coefficient. It supplies a complete, independently
reconstructed physical assembly inside the methods paper, including
normalization, signs, original-current integrals, and every contraction.

No scientific or normalization defect was found.
