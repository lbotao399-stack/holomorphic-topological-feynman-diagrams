# Bounded manuscript review — December 9, 2026

## Decision and reviewer scope

**D3: accept the substantive Paper II and Paper III revisions, with a combined
increment of 1/2, from 3.5 to 4 under the unchanged rubric.** This is manuscript
credit for complete proof presentation, physical scope, source applicability
and reviewable artifacts. It does not award the sign theorem, 63 kernels or
Wilson integrals a second scientific increment.

I did not edit either companion manuscript. I read their new mathematical
sections, front claims, conclusions, source receipts and build/render records.
The source and mathematical checks below are bounded to these revisions; this
is not a new complete external referee report on every inherited result.

**D1: recommend a bounded increment of 1/8, from 4.5 to 4.625.** I developed
the D1 source/proof revision, so this recommendation is not an additional
independent proof review. Its independent acceptance is supplied by the root
reviewer's primary-source checks and the separate
[local-contact proof review](2026-12-09-five-dimensional-local-contact-review.md).
The reasons and remaining gates are stated below. No score file was changed
by this review.

## Paper II

The manuscript presents the eight-dimensional result for the cubic theory
on `C^{4|1}` with its full normalization. The marked determinant calculation,
heat-slot sign, Gaussian multiplier, classical half-factor and rooted graph
symmetry are written out. It correctly distinguishes the sign
`(-1)^{n(n-1)/2}` from the complete heat multiplier, whose geometric-sequence
law is the statement needed for composition. The cited analytic boundary
theorem and local face argument remain explicit inputs to the all-order
Ward identity. Finite heat-mark and graph checks are not used to infer the
identity at arbitrary order.

The fourth-order theorem covers the 63 graphs in the specified cubic rooted
sector, arbitrary balanced sources and every finite word of original
holomorphic currents. Its proof reconstructs the original currents, checks
conservation and cycle voltage, keeps determinant orientation through the
block changes, and derives the complete finite factorial formula and its
convergence bound. The archive controls and independently expanded original
Jacobian have a separate
[63-graph review](2026-12-08-eight-dimensional-order-four-review.md). The
manuscript's two new proofs also received the separate
[eight-dimensional proof review](2026-12-09-paper-ii-eight-dimensional-review.md).

The abstract and conclusion consistently distinguish these geometric
integrals from the remaining direct physical-color compositions. The
five-dimensional classification retains its equivariant holomorphic local
sector and formal trace-cohomology hypotheses. The ten-dimensional result
remains a curvature calculation in the bare open theory, with its class and
coupled-theory cancellation left open.

The revised locality paragraph separates Wang–Williams distributional
continuity, the total-face local differential operator and proper-face
factorization. The obstruction paragraph uses Costello's local-germ and
open-set results, rather than silently importing a global compact-manifold
statement. The source-version and pinpoint record is
[source-pinpoints.md](../../papers/II_supercharges/verification/source-pinpoints.md).
The supplied LLC author metadata are preserved in full. These source checks
repair the identified uses without claiming a new audit of every bibliography
entry.

## Paper III

The main text and supplement present each of the six exchange orderings,
both interacting bulk orderings, their full color operators and the
original-measure derivations. The interacting chambers retain the endpoint
order indicators before the Gaussian integrations. Their normalization,
symmetry cancellation and perpendicular control are explicit. The remaining
topologies are exhausted with the complete differential-form propagator;
the triangle cancellation includes both ghost orientations, and the
four-vertex exterior-degree zero is applied before integration.

I independently replayed the two individual-bulk verification scripts and
read the angular calculation. The separate reviews of the
[original angular measure](2026-12-08-angular-exchanges-review.md) and
[complete ordinary cubic crossing](2026-12-09-cubic-bare-crossing-review.md)
document the scientific acceptance. The manuscript does not replace those
original integrals by determinant fusion.

The ordinary matrix and the quantum matrix are now consistently separated
in the definition, result, determinant-fusion remark, supplement and
conclusion. Their complete difference is

\[
z^3[\hbar^3](R-R_{\mathrm{bare}})
=\left(\frac{N^2}{36}+\frac{N^2}{12\pi^2}+\frac16\right)
\left(P-\frac IN\right).
\]

The full trace does not detect this tensor. The derived order-four
Yang–Baxter defect follows from the actual ordinary matrix. Unknown
fourth-order terms of the scalar ratio first enter its quadratic
Yang–Baxter relation at order five, so the stated defect does not assume an
uncomputed coefficient.

I reopened [Costello–Witten–Yamazaki I](https://arxiv.org/pdf/1709.09993),
Sections 8.1 and 8.2.1, equations (8.1)–(8.2) and (8.9)–(8.11). These
support the possible quantum correction to line couplings and the local
counterterm criterion. They do not compute this manuscript's proposed
matching coefficient. The manuscript correctly calls that value a necessary
matching constraint and keeps the original quantum-line gauge-variation
calculation open. Determinant fusion remains conditional on the quantum
line and its intertwiner.

The recorded N.4 notation issue has a concrete bounded repair: a sector/type
scope paragraph and an inventory of every principal reused symbol. This
does not claim globally unique notation or a new numerical writing score.
Production criteria are outside the manuscript body, and the long
reproduction table is in the supplement.

## Build and artifact checks

The final build records report zero TeX errors, overfull boxes, undefined
citations/references and multiply defined labels. The manuscripts have 42
and 35 pages, respectively, within the fifty-page main-text limit; their
supplements have 10 and 16 pages. Paper III retains four underfull-box
warnings per PDF, disclosed in its README.

I recomputed all four PDF hashes and confirmed the values in the final render
receipts. I independently inspected Paper II main pages 34–37, and Paper III
main pages 27–30 and supplement page 11 at full-page resolution. These cover
the sign proof, complete current formula, graph figure, all six exchange rows,
two bulk chambers, full bare matrix, residual, Yang–Baxter tensor and original
ordered covariance formulas. No clipping, overlapping displays or illegible
table rows were observed. The separate author render receipts cover every
page; this independent check does not relabel those author inspections as
its own.

| Artifact | Pages | SHA-256 |
|---|---:|---|
| Paper II main | 42 | `e0dc06a3bfcbc094e66f65a454d8441876b4909e52c3a5f0c88cda8c41ab9a8c` |
| Paper II supplement | 10 | `1fb645ced6fe5527e31e8056006b54fd73e13b67a12aafa4100d8cfeea9d0bce` |
| Paper III main | 35 | `510263c66378b96d4d4fd76befbfb2c59474de9890821877af7367b1626eaf69` |
| Paper III supplement | 16 | `ad801abc747d774ffadada222fe6b1df3a1f68b85600e1832b327c5ffe23d8f8` |

The retained build/source/render receipts are in
[Paper II verification](../../papers/II_supercharges/verification/) and
[Paper III verification](../../papers/III_holography/verification/).

## Bounded D1 recommendation

The old D1 audit explicitly left part of the R1 local-cochain argument at
the level of an assertion. The revised Lemma `lem:full-wedge-contacts` now
proves it for all exterior degrees and finite holomorphic decorations:

\[
2|E|=3|V|-4,\qquad
3|E|-(|E|-1)=3(|V|-1).
\]

All spatial edge forms are relative one-forms. Their product saturates the
whole relative exterior space. For each external factor its relative part
then wedges to zero and its full diagonal pullback survives. The covariance
equations exclude transverse field derivatives at the cochain level. At
fixed formal order, the bounds `n <= w`, `|V| <= 2w+2` and `|E| <= 3w+1`,
together with the prescribed finite derivative degree, justify the finite
sum used before the next induction step.

The analytic argument now fixes compact test support, a finite upper heat
scale and finite decorations before taking limits. Exact primary-source
pinpoints identify continuity, local face structure, proper-face
factorization, odd-loop reflection and the first unsolved local obstruction.
The single-superfield action is distinguished from the cotangent BF twist.
The noncommutative coefficient domain is correctly stated as the subring of
`C((e))[[delta]]` with its order-zero coefficient in `C[[e]]`; the allowed
term `delta/e` exhibits why evaluation at `e=0` with the loop parameter
retained is unavailable.

These changes are substantive proof completion and source-scope work in the
original manuscript, beyond title, bibliography or build cosmetics. A
credit of 1/8 accounts for that bounded repair while leaving 3/8 of the D1
maximum unawarded. It does not award the previously known type-A result,
the two-loop sign or the physical-origin identification again under B2.

The final D1 PDF has 27 pages and SHA-256
`329192b371be9ab085d9fac08e2fe618278e53a700ca6c164d82e9853c7b4274`.
Its clean build, all-page render review and unchanged exact heat-contact
certificate replay are recorded in
[the D1 verification directory](../5d-cs-all-orders/verification/).
The separate proof reviewer accepted the full-exterior and finite-order
argument after reopening its analytic primary sources.

## Gates retained

No historical automated writing score is treated as publication acceptance.
No author approval, independent external referee review or hosted Reader
publication is claimed. The D1 author field remains unassigned. The bounded
source audits do not certify every inherited citation or replace the stated
analytic inputs. The uncomputed quantum-line couplings, direct higher-order
physical-color compositions and coupled anomaly questions remain open.
Consequently neither D1 nor D3 receives full marks.

## Post-review repository-link correction

After the review above, the integrator changed Paper III's repository hyperlink base from `main` to the published source commit `7f0118cf6d4a30dffc396972bbde41ba34cf0b69`. The mathematical source and all displayed content are unchanged. The original review-time hashes remain recorded above.

The [link rebuild receipt](../../papers/III_holography/verification/link-rebuild.json) records exact equality of extracted text and rendered RGB pixels on all 35 main and 16 supplement pages, and verifies all 67 repository link targets against that published commit. The updated build retains the same page counts and diagnostics. This is an integrator verification of a hyperlink-only correction, not a new independent mathematical review or score award.

The current PDF hashes are:

- Main: `679afa1f028c37f0e616b3b32e16995b0aee656de2f3b95abd020148380b2168`.
- Supplement: `55f828e47a11657c531310a59ecf647f7fed62605238ad19c62e4548eaceb90a`.
