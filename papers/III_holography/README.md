# Paper III: twisted holography, branes and line defects

*Exact Feynman diagrams of twisted supersymmetric theories, III: Twisted holography, branes and line defects.*

Paper III of the series in [`../SPLIT_PLAN.md`](../SPLIT_PLAN.md). The current manuscript is **35 pages** and its supplement is **16 pages**. The long reproduction table and extended original-integral calculations are in the supplement.

## Current revision

Section 11 now contains the complete order-three crossing of two ordinary straight Wilson lines at every transverse angle:

- All six ordered exchange integrals and all six color operators.
- Both ordered interacting two-vertex integrals, including their original Schwinger integrals, full Gaussian covariance calculation, graph symmetry factors and untraced color contractions.
- Every remaining cubic topology, including the coefficientwise cancellation between the gauge triangle and its two ghost orientations.
- The complete ordinary cubic matrix and its nonzero order-four Yang–Baxter defect.

The independently computed ordinary matrix differs from determinant fusion by

$$
z^3[\hbar^3](R-R_{\rm bare})=
\left(\frac{N^2}{36}+\frac{N^2}{12\pi^2}+\frac16\right)
\left(P-\frac IN\right).
$$

Here $P$ exchanges the two defining representations and $I$ is the identity. The difference has zero full trace. Every fusion statement is therefore conditional on the quantum line and determinant intertwiner; it is not used to infer an ordinary graph integral. The original gauge-variation calculation of the quantum line's higher holomorphic-derivative couplings remains open. The coefficient that would match the residual is explicitly identified as a necessary constraint rather than an independently computed correction.

The earlier brane, ribbon-genus and supergravity results retain their previous status. The manuscript's tags are [P] proved here; [P+C] proved with exact finite replays; [C] exact computation; [D] conditional; [S] imported; [O] open.

## Files

| File | Contents |
|---|---|
| [main.pdf](main.pdf), [main.tex](main.tex) | Thirteen sections, a short certificate appendix and bibliography; 35 pages. |
| [supplement.pdf](supplement.pdf), [supplement.tex](supplement.tex) | Eleven sections, including the angular and ordered bulk derivations and the long reproduction table; 16 pages. |
| [sections/ordered_crossing.tex](sections/ordered_crossing.tex) | Six exchange chambers, two interacting chambers, remaining-topology cancellations and the full ordinary matrix. |
| [sections/quantum_line_gate.tex](sections/quantum_line_gate.tex) | Ordinary/quantum distinction, exact residual and full Yang–Baxter defect. |
| [sections/angular_chambers_supplement.tex](sections/angular_chambers_supplement.tex) | Original angular measure, exact moments, differential equations and rational series controls. |
| [sections/ordered_bulk_supplement.tex](sections/ordered_bulk_supplement.tex) | Original ordered Schwinger integral, all Gaussian contractions, summation and independent controls. |
| [sections/certificates_supplement.tex](sections/certificates_supplement.tex) | Reproduction commands and inherited inputs. |
| [references.bib](references.bib) | Bibliography, including precise CWY source pointers. |
| [build.sh](build.sh), [story.json](story.json) | Portable serial build and statement inventory. |

The main source inputs are `notes/twisted-holography-paper/`, `explore/twisted-holography-N4/`, `notes/twisted-sugra-bulk-tests/`, `explore/sugra-11d-qme/curvature-coupling/`, and `explore/line-defects/{4d-cs-crossing,wilson-cubic}/`. Companion citations come from `../companions.bib`; cross-references use the generated supplement labels.

## Build and verification

Run from this directory:

```sh
bash build.sh
```

The script requires `pdflatex`, `bibtex`, `pdfinfo` and Python 3. It builds the manuscript and supplement serially, regenerates their cross-references and records [verification/build.json](verification/build.json). The current build has zero errors, zero overfull boxes, zero undefined citations or references, zero multiply defined labels and no unresolved repository or supplement pointers. Each PDF has four underfull-box warnings. The main text remains below the fifty-page limit.

Scientific replay commands, exit codes and source/log SHA-256 receipts are in [verification/scientific_replays.json](verification/scientific_replays.json). These replay the arbitrary-angle exchange calculation and both individual-bulk scripts. Primary source receipts are in [verification/primary_sources.json](verification/primary_sources.json). Rendered-page checks are recorded in [verification/render-check.json](verification/render-check.json). The receipt records PDF hashes, page inventory and inspection observations; the generated page images are reproducible scratch artifacts.

## Review status

The historical `research-writing` review used profile `article --with visuals --with render` and recorded editorial 1000/1000, strict reader 95/100, task 100/100, decision REVISE. Those historical numbers have not been recalculated or relabelled.

That review's N.4 item concerned the inherited reuse of $P,F,D,H$. The current revision adds an explicit scope-of-notation paragraph in Section 2 and retains a mathematical-type definition at each sector's first use. The exact inventory and changed locations are recorded in [verification/2026-12-08-revision-review.md](verification/2026-12-08-revision-review.md). The scalar Schwinger denominators in the supplement are locally defined, and no new symbol alias is needed to distinguish them from the bulk differential. This is a concrete editorial repair; any new writing-score decision requires the independent review.

Independent scientific reviews are [the original-measure angular review](../../notes/reviews/2026-12-08-angular-exchanges-review.md) and [the complete ordinary cubic review](../../notes/reviews/2026-12-09-cubic-bare-crossing-review.md). The present revision does not claim that the open quantum-line coupling calculation or the other bulk/brane audit gates have been closed.

## Published evidence links

Repository links in both PDFs are pinned to source commit `7f0118cf6d4a30dffc396972bbde41ba34cf0b69`, which contains all new calculations. The [link rebuild receipt](verification/link-rebuild.json) verifies all 67 repository targets and exact text and rendered-pixel equality on all 51 pages with the reviewed PDF pair. The current hashes are in `verification/render-check.json`. This hyperlink correction changes no mathematical claim or score.
