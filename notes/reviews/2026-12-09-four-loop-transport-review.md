# Independent review of the four-loop scalar transport

## Accepted scope

Accept the exact four-loop-cut transport and the two displayed Z5 scalar periods in `explore/circuit-general/missing-core-scalar-20261209/four_loop.py`. This review does not accept any still unevaluated complete physical numerator or a general finite-period backend. A master-space reduction is used only after the requested Laurent coefficients are available and every regulator pole cancels.

The reviewer independently regenerated the six-element ordinary-integral basis and its complete Gram-insertion reduction in a separate working folder, then replayed the level-three and level-seven evaluations. Both agree exactly. The level-seven result also has a separate sequential graphical-function evaluation recorded by the calculating agent. These are different integration methods; the reviewer replay itself is an independent execution of the four-loop method.

## Dimension and scalar normalization

Cutting the specified nonbridge edge leaves four loop momenta and one external momentum, whose squared norm is one. The complete five-by-five Gram determinant contains that external momentum and all four independent loop momenta. Integrating the four transverse radial variables gives the dimension-change factor

    16 / ((D−1)(D−2)(D−3)(D−4)).

Here D is the lower dimension. All four factors are retained as exact rational functions of the regulator, including the factor that vanishes at D=4. They cannot be cancelled by setting the regulator to zero early.

For every step, the ordinary integral basis at the higher dimension is inverted over the exact rational-function field. Its Gram insertions are then evaluated at the next lower dimension. The substitution in the original reduction is ep → ep−s for D=4+2s−2ep. The code successively applies precisely these basis changes and dimension factors. Closure is checked by rejecting every master outside the verified basis. The preliminary finite-field calculation merely selects basis candidates; the full rational inverse certifies independence.

For a five-loop projective period with sum of positive powers equal to 5q, integrating the Schwinger parameter of the cut edge gives the normalization

    product of Gamma(alpha_e) / Gamma(q).

The implementation uses exactly the corresponding factorial ratio. The original ordered edges and each input power are retained. Its proper-face checks reject nonconvergent inputs before a finite period is claimed.

## Laurent depth and completeness

The six master coefficients are first combined as exact rational functions. This avoids requesting unnecessary high coefficients caused by spurious poles in a chosen ordinary basis. It does not discard any pole or coefficient of the complete sum.

The official FORCER source at revision 68a30bfb2aec3672a2f674ca8666bfc970105e24 confirms that `msbarexpand=4` retains the finite part for a four-loop integral. `ForcerImpl` performs the full rational reduction before its master expansion. No intermediate `polyratfunexpand` option is enabled. The master table retains explicit ALARM symbols for unavailable orders; the new evaluator rejects those symbols and unresolved functions. It also rejects every negative regulator power in the complete output.

For both accepted periods the complete coefficient vector requests master depth three. The needed coefficients are present, every regulator pole cancels, and no unsupported master or symbol remains. This is a checked finite-depth result for these inputs, not a proof of a uniform depth bound for arbitrary powers.

## Exact reproduced periods

| q | Ordered powers | Value |
|---:|---|---|
| 3 | (1,1,1,1,2,2,1,2,2,2) | −73 ζ(3)/2 −65 ζ(5)/2 +147 ζ(7)/2 +25/6 |
| 7 | (4,3,3,4,3,4,3,3,4,4) | −687732763 ζ(3)/997920 −11385931 ζ(5)/18480 +550599 ζ(7)/400 +109885461859/1385683200 |

The new graph-65 original numerator has many scalar orbits beyond these two controls. Their existence, coefficient reconstruction, or master reduction alone is not a completed kernel integration and receives no score from this review.

## Provenance

- FORM version: 5.0.2.
- FORCER revision: 68a30bfb2aec3672a2f674ca8666bfc970105e24.
- Reviewed Python SHA256: `2aa3aa71aa30c69073b0857411ddd13749c5d85b4df83610e9c0ef81755b2a6e`.
- Raw level-seven master reduction SHA256: `5ac999156e7186e5ebccef0b8054fe108cc8a3ac001f77a5910a404dd3f144dc`.
- [Exact reviewer receipt and regenerated basis](2026-12-09-four-loop-transport-replay.json).

The current implementation also binds cached FORM outputs to the exact generated source and dependency hashes. The reviewed topology is simple, connected, and consecutively labelled; the defensive checks prevent silent collapse of a parallel-edge graph by the simple-graph library.

## Final frozen-source replay

The final CLI was replayed after the cache-provenance and input-validation additions. It reproduced the exact six-master basis, every Gram row and both displayed periods. A separate one-thread original-numerator reconstruction regenerated all 431,300 interpolation entries and compared all 231,639 nonzero terms with the complete stored archive. Both rational fibre checks, both grounded-density checks and the convergence check on all 19,979 scalar orbits passed. This confirms the full numerator only; the documented complete-kernel reduction remains timed out.
