# Level 36 descent and explicit coefficient archives

The [eighteen-flavour construction](coherent-lift.md) gives all ten
columns for the original 633-term primary at rank two. Its factored
coefficients, endpoint checks and normalized Berezin integral are
reproducible from this directory.
[Independent endpoint and vacuum review](../../../../../notes/reviews/2026-12-13-colour-gram.md)
· [Character check](../../../../../notes/reviews/2026-12-13-characters.md)

## Smaller auxiliary flavour numbers

The earlier three-flavour calculation below supplies the first endpoint
column and part of the [second column](second-column.md). At nine
flavours the [uniform theorem](uniform-lift.md) establishes formal
closure with at most six inverse entries.
[Earlier review](../../../../../notes/reviews/2026-12-13-level36.md)

A [termwise determinant bound](two-inverse-bound.md) gives one-sided
representatives through the third column with at most two inverse entries
per term. All forty second-column blocks pass the signed determinant
test. Fifteen of them have explicit expanded representatives.
The [cubic connecting map](fourth-column.md) has nonzero coefficients
at three and four auxiliary flavours. At four flavours, all four linear
maps also contribute, giving a polynomial construction through column
four. The smaller-flavour coefficient files below use three flavours.

## Complete first column at three flavours

`first-endpoint-polarized.json.gz` stores all 174,084 nonzero rational
coefficients. The format is the existing decorated-word format of
`../descent.py`: a physical-letter sequence, its trace permutation, the
endpoint marks, and the coefficient. All physical letters here have exactly
the centred meaning already used by `../primary.py`.

The archive is the positive endpoint primitive. Its negative is the first
column, so that the complete equations are

\[
\Delta C_1=-Q C_0,
\qquad
\#C_1=174084,
\qquad
\#(Q C_0)_{\text{centred words}}=1584,
\qquad
\#(Q C_0)_{\text{original words}}=7222.
\]

Here `C0`, `C1`, `Q`, and `Delta` are the columns and differentials of the
existing stable-lift construction. The original seed has 633 trace terms;
the exactly equivalent centred presentation has 105 terms. Every first-column
term has ten physical letters, one `h` mark, and at most two `y` marks.

The 28 complete physical-letter multiplicity blocks are reconstructed from
eight flavour orbits. The archive contains all 28 blocks, not only their
representatives. Their complete first-column term counts are:

| Orbit index | Blocks | Terms in each block | Total terms |
|---|---:|---:|---:|
| 0 | 6 | 74 | 444 |
| 6 | 3 | 444 | 1,332 |
| 9 | 3 | 551 | 1,653 |
| 12 | 3 | 3,038 | 9,114 |
| 15 | 3 | 2,315 | 6,945 |
| 18 | 6 | 11,355 | 68,130 |
| 24 | 3 | 9,243 | 27,729 |
| 27 | 1 | 58,737 | 58,737 |
| **Complete inventory** | **28** | | **174,084** |

`factor_first.py` checks all six flavour permutations, including the signs
from reordering the physical exterior indices. It reconstructs every archived
coefficient from those eight orbits and compares the complete dictionaries.
It then applies the endpoint operator to every one of the 174,084 terms.
The unreduced image has 22,880 terms; every term beyond the 1,584-term target
contains the literally zero trace of a centred single letter.

## Exact construction

`../polarized.py:minor_primitive(3, 2)` gives the complete three-row primitive
of the rank-two fundamental trace identity. In the existing `alternating`
notation, its coefficients are

\[
\frac13\,\operatorname{alternating}(\mathtt{hxx})
-\frac16\,\operatorname{alternating}(\mathtt{yhx})
+\frac1{30}\,\operatorname{alternating}(\mathtt{yyh}),
\]

and its endpoint differential is
`alternating("xxx")`. Each alternating expression contains all six
permutations. `factor_first.py:relation` embeds all three rows into the
original ten-row trace permutation. The other seven rows retain their
original letters and connections. Exact rational elimination expresses every
complete residual block as a sum of these identities; replacing each identity
by its primitive produces the archived coefficients. The complete endpoint
replay verifies the result independently of the elimination transcript.

## Centring is the original seed's exact algebra

Each existing physical letter is replaced by that matrix minus one half of
its original trace times the identity matrix. For example,

\[
\gamma_i\longmapsto\gamma_i-\frac12\operatorname{Tr}(\gamma_i)\mathbf1_2,
\qquad
\beta_{ij}\longmapsto\beta_{ij}-\frac12\operatorname{Tr}(\beta_{ij})\mathbf1_2,
\qquad
f\longmapsto f-\frac12\operatorname{Tr}(f)\mathbf1_2.
\]

This is the exact substitution defining `centered_level_36()` in
`../primary.py`. `original_words.py:center_word` and `center_by_type`
implement every term of this substitution, including all trace subtractions.
When an odd trace is extracted, its sign is the parity of all preceding odd
letters and auxiliary insertions that it crosses. The empty physical trace
is exactly 2. Consequently the trace of any one centred letter is identically
zero. No nonempty meson word is set to zero.

The original endpoint operator differentiates only the auxiliary endpoint
fields. Neither an original physical matrix nor its trace depends on those
fields. The centring substitution therefore commutes with the endpoint
operator on each monomial, with the same graded signs as the original
differential. It also commutes with the classical operator: the seven
physical-letter trace differentials are identically zero; the nonzero
letter differentials are commutators, so subtracting central traces leaves
those commutators unchanged. These statements apply to the whole polynomial,
not to a chosen part of its tensor content.

It follows that the complete 174,084-term first column in the defined centred
basis is also an explicit original-algebra polynomial via the finite
substitution above. The fully collected affine expansion of that first
column is **not** archived. Its complete endpoint image *is* expanded:
`factor_first.py` recovers every one of the 7,222 original residual
coefficients and compares the whole result with the classical differential
of the original 633-term seed.

## Formal mesons, empty paths, and regularity

The ambient algebra for inverse empty-meson expressions is the localized
formal meson algebra. Its empty meson `m` is an independent generator. This
construction does not invert a bilinear of odd variables inside a finite
Grassmann algebra.

The auxiliary markers encode the same contractions as the existing
polarized endpoint construction. Reading the cut paths of a trace gives
formal meson words. Two adjacent `y` connections have the independent empty
meson between their inverse factors, which cancels one inverse. An `h`
connection followed by `y` similarly contracts an empty meson with its
inverse. A closed empty `y` path is the negative flavour trace, hence exactly
`-3`; its minus sign comes from the two odd endpoint fields. These rules
concern only empty paths. Every nonempty meson retains its complete word,
endpoints, and coefficient.

The determinant vacuum is `det(m)^2`. Every archived first-column term has
at most two inverse entries. Replacing each inverse entry by its signed
cofactor divided by `det(m)` leaves a nonnegative determinant power in each
term separately. The resulting expression is a regular polynomial in the
original formal mesons, without relying on cancellations between terms.

`conversion_checks.py` performs the cofactor substitutions explicitly and
uses the original `BGk.Delta` and `BGk.Q` implementations. It preserves empty
and nonempty meson generators throughout those native comparisons. Thus the
native endpoint equality is checked before any relative quotient could be
considered. Its complete finite controls include every parity assignment,
every permutation of three rows, and every position of one `h` and at most
one `y`; the full degree-three primitive additionally checks the boundary
with two inverse entries. The recorded receipt is
`conversion-checks.json`.

## Subsequent column and resource status

`next_classical.py` has computed the complete classical differential of the
negative archived first column: **2,773,396 nonzero rational coefficients in
40 complete physical-letter multiplicity blocks**. Its complete coefficients
are retained in the numbered `next-classical-*.json.gz` records, ordered by
`next-classical-manifest.json`; the complete block inventory is in
`next-classical-checks.json`. Every chunk is below 4 MiB, ends at a complete
coefficient record, and has its own byte hash, ordered-record hash, and exact
count. The ordered record hash of all chunks is also retained. This is a
residual, not a second endpoint primitive. The full original affine expansion
has not been performed.

The earlier direct stable homotopy remains in `canonical_homotopy.py` and
`expand.py` as an exact implementation with explicit resource limits. Its
first level-36 attempt reached a 609,924-term divided-polynomial intermediate
and stopped at its declared 150,000-term limit. The later monolithic affine
expansion stopped at 2,000,002 terms during the field-6 substitution, against
a 2,000,000-term limit. Neither stopped attempt returned a completed column.
The complete first-column result above was obtained by the independent
degree-three trace-identity construction.

## Reproduction

From the repository root:

```bash
python explore/twisted-holography-N4/finiteN_k2/stable-lift/level36-explicit/factor_first.py
python explore/twisted-holography-N4/finiteN_k2/stable-lift/level36-explicit/conversion_checks.py
python explore/twisted-holography-N4/finiteN_k2/stable-lift/level36-explicit/coefficient_archive.py
python explore/twisted-holography-N4/finiteN_k2/stable-lift/level36-explicit/next_classical.py
```

`factor_first.py --rebuild --write-checks` regenerates the complete rational
primitive and its receipt. The default command replays the existing complete
archive. The remaining full B1 gate still requires every subsequent column,
terminal closure, and the full normalized physical representative.
