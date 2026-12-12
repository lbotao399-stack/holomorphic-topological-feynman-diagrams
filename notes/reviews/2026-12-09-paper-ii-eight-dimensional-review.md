# Independent review of Paper II's eight-dimensional additions

Reviewed `papers/II_supercharges/sec9e_eight_sign.tex` and
`sec9f_eight_four.tex` without changing either file. This review follows
the independent original sign review in
`2026-12-08-eight-dimensional-sign-review.md`. The separate reviewer is
replaying the 63-graph archive; the present note does not duplicate or
claim that large computation.

## All-order sign and normalization

The manuscript preserves the essential distinction between the ordinary
marked exterior coefficient and the graded heat-slot sign. In four
holomorphic dimensions the former is `+ U^4 det J^(omit j)`, while
moving forms past the odd component derivatives contributes `(-1)^j`.
These combine to the oriented projective cofactor, as required. The
coordinate/cotree permutation is even.

The scalar calculation retains the complete heat normalization. With
`N=3n+1`, `E=4n+1`, and `c_Omega=16`, the displayed multiplier reduces
exactly to `A0 (A0^4/(16 pi^4))^n`. The native convention remains
`I=(-1)^(n(n+1)/2) K`. Anchoring the one-loop pentagon positively then
gives `epsilon_n=(-1)^(n(n-1)/2)` and the complete geometric multiplier
`A0 (-A0^4/(16 pi^4))^n`. In a composition of orders a and b, its
product depends only on a+b. The manuscript explicitly avoids the
incorrect inference that epsilon by itself has this property.

The interaction factorial and graph automorphism accounting agree with
the earlier proof. Degree-two and degree-three interaction vertices
have six slot assignments; the classical one-edge contraction has
three and retains the factor one half. Its normalization is fixed by
the classical derivative, rather than borrowed from a loop graph.
The statement keeps the graph-dependent native Wick signs inside the
ordered operator and assigns only the universal remaining sign outside.

In the boundary identity the four-dimensional Wang edge shuffle is
retained as `(-1)^sigma`, with another such sign from the odd edge
derivatives. Their product is one. The inner-edge exponent is `4b`
and is even. The collision count and rooted orbit–stabilizer factors
agree with the quoted analytic theorem. No missing extra graph sign,
automorphism factor, or classical factor one half was found.

The all-order identity is a derived statement using the cited analytic
boundary theorem and face factorization. The 79-graph, 1,259-mark and
18,210-parity checks remain clearly labeled finite controls. Arbitrary
finite holomorphic-current insertions multiply the same marked
identity and do not change the parity or Gaussian multiplier.

## Fourth-order kernel evaluation

The original current formula has the correct signs. Along a chain,
conservation gives the sum of sources before the edge; averaging the
chain voltage subtracts the weighted sources after their insertion.
Parallel conductance divides the reduced current by the shares
`w_i`. This gives exactly the stated affine reconstruction. Reversed
original edges retain their minus signs.

The conditions `B^T y=lambda` and `C_T t y=0`, with positive times,
determine the full original current uniquely through the invertible
grounded Laplacian. They therefore verify the reconstruction at every
balanced source, not merely at a selected momentum assignment.
The change between integral cotree bases has determinant plus or minus
one, raised to the fourth power. The reverse-order subtraction of later
loop rows is unit triangular; it changes neither density nor orientation.

For a product of simplices, the displayed monomial integral has denominator
`(|b|+sum alpha_j)!`, including the dependent barycentric coordinate with
exponent zero. The original currents are multiaffine in each ratio.
The derivative column belonging to a ratio is independent of that ratio;
the other 15 columns each have degree at most one. A word of s original
currents consequently gives the exact bound `15+s` in every ratio.
Every row is linear in the original source, so the final source degree
is exactly `16+s` for every nonzero homogeneous kernel. Polynomiality
on the compact simplex closures proves absolute convergence.

The theorem supplies a finite exact factorial sum for each of the
63 graphs and every finite word. The numerical archive's selected-source
values and 4,284 first-current components are finite checks of that
formula; the manuscript does not mistake them for a numerical fit of
the arbitrary-source statement. The holomorphic index on every original
current is retained. Since the native fourth-order sign and epsilon_4
are both positive, the final weight is precisely `1/Aut`.

## Scope

These additions establish the stated operator normalization and the
complete geometric fourth-order kernel family in the specified
conventions. The analytic boundary theorem remains an explicit input.
Finite archive controls do not independently reprove that theorem or
compute every later geometric period. The finite displayed source
assignments do not claim new coefficients outside their declared scope.

No mathematical gap was found in the manuscript arguments reviewed here.
