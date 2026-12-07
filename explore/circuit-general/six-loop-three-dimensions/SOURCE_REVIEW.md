# Internal review of the complete source polynomial

This is an internal AI mathematical and executable review of
`source_weights.py` and `source_evaluator.py`, performed separately from their
implementation. It is not external peer review.

## Mathematical checks

The selected original edges are six unsplit parent chains. Multiplying the
full parent density by their resistance product and dividing by the original
Kirchhoff polynomial raises precisely these six scalar powers and raises the
denominator level from eight to nine. It introduces no omitted chain-fraction
moment. The calibrated original cycle minor is minus one; that sign is
included in each source-independent moment column.

The new weights are rational coefficients of the full parent source
determinant. The checked monomial functional includes all 683,834 grid
monomials in each of the three channels, including the zero complement of
the 518,124 homogeneous terms. The independent weighted-vertex-signature
lookup agrees with the two-half scalar index on the 67 recorded inputs.
The exact division by the common greatest common divisor leaves both the
weights and their denominators unchanged as rational numbers.

For a cleared numerator denominator `D`, period denominator `d`, and bound
`B` on every coefficient of `D*Q`, the integer `D*d*K` is bounded by
`B*sum(abs(d*M_beta))`. The evaluator uses that bound, excludes primes
dividing its denominators, and continues until the modulus is strictly
larger than twice every channel bound. It then recovers the unique signed
integers. The arbitrary product of inserted charges is multiplied only
after this certified reconstruction, as an exact rational number.

The evaluator validates all fourteen original triples and all three source
conservation equations. The inserted six vectors are required to lie in
the added coordinate direction. The old third components are retained in
the input and their independence follows from the full exterior-product
argument, which was separately checked against the original grounded
Laplacian. Vanishing inserted charges and dependent old source frames are
included by polynomiality.

## Complete fixture comparison

The stored nodal calculation in `source_evaluation.json` uses nine distinct
primes. Its three rational channel coefficients agree exactly with the
complete 459,743-term coefficient contraction in `fixture.json`. Every
original source vector also agrees between the two records. The common
result is

$$
-\frac{46031372235801569}{2897001676800000}
-\frac{21786931041551623}{482833612800000}\zeta(3)
+\frac{907083616589}{13412044800}\zeta(5).
$$

Default read-only execution of `fixture.py` and `geometric_checks.py`
passed after correcting a tuple-versus-list serialization comparison. This
correction changed no mathematical data. The original-graph check covers
24 complete density cases, 513 omitted-edge cofactors, 912 original current
component comparisons, and every induced-subgraph admissibility bound.

## Scope and assessment

The result is an explicitly integrated nonzero six-loop kernel in three
holomorphic dimensions. Its source-independent finite determinant formula
covers all eight old three-component sources and six collinear inserted
sources, subject to conservation. The unrestricted fourteen-vector
polynomial and the complete integrated first-current tensor remain open.

Under the unchanged audited rubric, this supplies new explicit evidence
for A3. A conservative increase from 4.25 to 4.375 is supported. It does
not close A3, restore the pre-audit score, or change any full-mark condition.
