# Arbitrary-flavour theorem: bounded manuscript review

## Decision and scope

**The complete arbitrary-flavour manuscript revision is accepted within
the scope below. The final 41-page main text and 39-page supplement have
passed the actual build, link and hash-matched visual checks. A bounded
D3 increment of `1/8` is supported. No ledger is changed by this file.**
This is an independent internal manuscript review, not external referee
approval and not a second award for the B6 theorem.

The reviewed proof source is
[recovered_comparison.md](../../explore/twisted-holography-N4/finiteN_k2/determinant-sector/general-flavour-endpoint/recovered_comparison.md).
Its SHA-256 is
`f8f6668fff5be98568a375e1f9be7c42dc5c5a17a3f61bdf7e5136e1900c6511`,
identical to the previously accepted original-operator reconstruction.
The manuscript includes the whole argument in
[general_flavour_supplement.tex](../../papers/III_holography/sections/general_flavour_supplement.tex),
with the theorem and physical scope in
[general_flavour_cohomology.tex](../../papers/III_holography/sections/general_flavour_cohomology.tex).

The fresh review compares those documents with the complete proof and its
earlier primary-source review. It checks the mathematical argument, exact
transcription, parameter boundaries, actual-map claims, source roles, and
certificate links. It does not relabel the earlier full original-operator
replays as new runs or claim to have reopened the external papers in this
transcription pass.

## Complete transcription and exact arithmetic

An independent extraction, using neither the generator's transformations
nor its receipt as premises, finds:

- All twelve mathematical proof sections are present.
- All 31 numbered equations are present, in their original order.
- All 77 display-math blocks agree exactly after removing equation labels
  and tags, restoring local reference numbers, and normalizing whitespace.
- All 287 original inline formulas occur in their original order. The
  additional inline formulas only typeset literals already present in the
  source prose.
- The primary bibliography entries and repository certificate targets are
  present and resolve to the original files.

The replay is
[verify_20261212_general_flavour_transcription.py](verify_20261212_general_flavour_transcription.py),
with its exact source hashes and counts in
[2026-12-12-general-flavour-transcription.json](2026-12-12-general-flavour-transcription.json).
This is a fidelity check, not a proof inferred from a text checklist.

The rank-two table was calculated independently by the integer hook product:

| Auxiliary flavours | First letters | Ghost degree | Specht dimension | Complete multilinear kernel dimension |
|---:|---:|---:|---:|---:|
| 1 | 8 | −3 | 14 | 196 |
| 2 | 15 | −8 | 6,006 | 36,072,036 |
| 3 | 24 | −15 | 140,229,804 | 19,664,397,929,878,416 |

Thus the physical conclusions use the strict inequalities `12 < 15` and
`18 < 24`. They establish existence and the bounded clean range; they do
not substitute for a complete expanded level-36 representative.

## Mathematical assessment

**Original quotient and arrows.** The complete even character equations
and original odd images are retained. The positive dual is the actual
joint kernel of the adjoint odd operators. The endpoint Laplacian is the
stated scalar on this space, so positivity identifies the zero-scalar
cohomology with the actual multiplicity space. The main proof retains the
literal induced Koszul terms. The induced arrow decreases empty degree,
precomposition on Hom increases it, and the latter is the adjoint endpoint
arrow. This distinction was a material correction in the original review
and is preserved in the manuscript.

**Endpoint list and width comparison.** The two shifted multisets and
their unique matching shuffle give the original empty degree `N(k−s)` and
ghost degree `−s²−|alpha|−|beta|`, with all stated row, column and finite
external-dimension restrictions. The width isomorphism uses the actual
restriction at zero right-antifield degree, its positive adjoint inclusion,
and equality of the complete endpoint multiplicities. The Jucys--Murphy
inverse is polynomial with numerical rational denominators because every
allowed branching content is at most `k−1`. The argument does not infer a
map solely from matching characters.

**Linear and nonlinear maps.** The original odd multiplication and its
minus-sign symmetry contraction give the full superalgebra action before
the published module is identified. The physical coefficient in the
differential has a plus sign and is the positive adjoint of multiplication;
the manuscript keeps these operators distinct. The factor
`(−1)^(i s²+i(i+1)/2)` has consecutive ratio `(−1)^(s²+i)`, as required by
the duality convention. At positive rank, the comparison coefficient has
degree `N(s−t)` and a differential coefficient has degree `1+N(s−t)`.
The sole possible increasing-strand constant differential is excluded by
minimality. The minimum-rectangle cone argument forces every retained
diagonal scalar to be nonzero, and the decreasing-strand part has a finite
polynomial inverse. The claim is therefore an isomorphism of the model
obtained after finite polynomial elimination. It includes the nonlinear
maps up to that stated invertible polynomial change of basis; it does not
assign numerical physical-graph coefficients from characters.

**Boundary cases and physical scope.** Zero rank has its own exterior
Koszul argument: all endpoint cohomology is at empty degree zero, and a
higher elimination term cannot return to that degree. The stated positive
Gram factors retain the actual differential. At external dimension at most
`N+k`, no strand is omitted; at dimension `N+k+1`, the quotient is the
single undecorated free rectangle, giving the displayed entire negative
module. The auxiliary first kernel is distinct from possible survival under
the physical differential. The latter comparison uses a bounded charge
sector whose maximum letter number is strictly below the auxiliary onset.
No survival assertion at or beyond onset is made.

**Original stabilization.** The map is multiplication by the new diagonal
empty meson to power `N` in the equivalent full coinvariant presentation.
The raw polynomial commutes with the original differential. Its normalized
vacuum scalar is exactly `N! k!/(N+k)!`, and the positive-rank triangular
argument and the separate zero-rank pairing establish endpoint
nonvanishing. This does not imply injectivity on all negative full
cohomology, where an added strand can make an old class a boundary.

## Primary-source roles and corrected references

The source roles remain those established by the
[original proof review](2026-12-09-general-flavour-recovery-review.md):

- Cheng--Kwon--Lam supplies the literal induced terms, the split Casimir
  block of those same terms, finite truncation, and the one-sided
  positive-odd calculation. The manuscript does not apply a non-exact Hom
  functor to an arbitrary replacement resolution.
- Akin--Weyman supplies the simple module after the original odd action is
  constructed, its exterior-Schur convention, duality signs, and linear
  complex. It does not supply the original operators by character alone.
- Raicu--Weyman supplies the minimal resolution in the minor case and the
  scalar endomorphism property of each entire linear strand. The original
  width comparison and minimum-rectangle argument then establish the
  nonzero original nonlinear comparison.

The review requested correction of the nonexistent label
`recovered_verify.py`, the misplaced `determinant-sector` segment in the
nonlinear replay target, and the two literal inline expressions `T=0` and
`−2NL`. The original replay commands remain

```bash
python explore/twisted-holography-N4/finiteN_k2/determinant-sector/general-flavour-endpoint/verify.py
python explore/twisted-holography-N4/finiteN_k2/near-rank-comparison/verify.py
```

The preserved coefficient `−36` belongs to the original **adjoint**
nonlinear certificate. No unsupported equality of forward polynomials in
the dual-kernel representatives is claimed.

## Manuscript gate and nonduplication

The original D3 gate includes completion and review of the holography
manuscript. Incorporating the complete arbitrary-flavour proof, its exact
parameter boundaries, original-map arguments, primary-source pinpoints,
and corrected theorem/open-problem statements is a distinct manuscript
deliverable. Its scientific content was already credited under B6.

With the actual new PDFs built and the final visual review passed, a bounded
D3 change from `4` to `33/8`, an increment of `1/8`, is supported. This follows
the ledger's existing bounded manuscript-completion treatment; it is not a
new full-mark condition or a scientific credit for the same theorem. The
remaining D3 gap is `7/8`; its original full-mark conditions are unchanged.

The following remain open: the complete later level-36 columns and terminal
normalization, the retained physical calculations beyond this manuscript
scope, author decisions, external referee review and hosted Reader
publication. The new first level-36 column and next residual are complete
bounded research artifacts, but do not close the B1 representative gate.
This internal review does not close any external-review gate.

## Final build and visual acceptance

The final [build receipt](../../papers/III_holography/verification/build.json)
records 41 main-text pages and 39 supplement pages, with zero errors,
overfull boxes, undefined references, multiply defined labels, unresolved
companion references or unknown repository keys. Four inherited underfull
boxes remain in each document; the visual review found no damaged layout.

The integration session inspected all 80 pages in six contact sheets and
the main text's page 21 and supplement's pages 20 and 23 at full resolution.
The [visual receipt](../../papers/III_holography/verification/render-check.json)
contains every page-image hash. This independent review matched the actual
PDF bytes and page counts against that receipt; it does not relabel the
integration session's visual inspection as a second visual inspection.

| PDF | Pages | SHA-256 |
|---|---:|---|
| Main | 41 | `548414f94447320446317e849f47bf494d6d5656086d93e6cd994184d73102d8` |
| Supplement | 39 | `50c015f9bedeb69f91a57f6231fe764cda71047f9e37cb62cee82fce5e974abb` |

The [link receipt](../../papers/III_holography/verification/link-rebuild.json)
records all 75 actual scientific targets in the pinned published commit
`ba61f025473508c58ea62c32408cdbfb8a766ecf`, with these same PDF hashes.
The final abstract now identifies the model only after finite polynomial
elimination; the introductory conjecture is marked historical; the complete
proof is included among the stated calculations. The first level-36 column,
its complete next residual, and the still-uncomputed later columns and
terminal normalization are stated separately.

The independent transcription command also passed again in read-only mode
after the source freeze. The mathematical, source-link and completed-PDF
receipts jointly support the bounded manuscript acceptance above.
