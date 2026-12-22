# Review of the 24-section core manuscript

| Check | Starting manuscript | Revised manuscript |
|---|---:|---:|
| General writing rubric | 665.5/1000 | [1000/1000](score.txt) |
| Strict reader audit | 36.2/100 | [100/100](strict.txt) |
| Strict findings | 280 | 0 |

The starting scores refer to the working core manuscript after the first Part A revision. The [final run](score.json) uses the general profile, the [20 paper-specific claims](../story.json) and the entire input tree. It has no file exclusions, vocabulary exemptions or ignored forward references. The same installed scoring scripts evaluated the starting manuscript and the revision. A separate build from the published source tree reproduced both final score reports.

## Editorial record

The source and supplied PDFs contained no pending author directives or annotations. The review preserved the five parts and the sequence of sections. The [blue copy](../deliverables/00_HT_Feynman_Core_Improved_Blue.pdf) compares typeset words with the earlier draft before the Part A changes. Moving a passage or changing line-end hyphenation can affect the colour comparison. The [comparison log](blue-comparison.txt) checks text, glyph positions and link counts against the clean edition.

| Location | Change checked against the calculation |
|---|---|
| Abstract and Introduction | Shortened the opening and stated the bulk kinematic restriction and the one-loop branch for the gravity application. |
| §§1–3 and Appendix A | Defined the currents at first use, followed a derivative around an oriented triangle and obtained the two branches of the parallel-line constraint in (3.9). |
| §§4–10 | Distinguished local operations from regulated amplitudes. Corrected orientation and spanning-tree order. Restricted the degree equalities in (8.2) to nonzero numerators. |
| §11 | Distinguished graph loop number from total order in (11.3)–(11.8), including formal interaction vertices. |
| §§12–17 | Checked the line and ray geometry, the three-loop count, the membrane interaction (15.20), the D8 trace sectors (17.15) and (17.20), and the open–closed test (17.24). |
| §18 | Separated the evaluation on one cycle from the local cohomology argument in (18.16)–(18.17). The result assumes the fixed lower vertices and vanishing one-loop correction. The unrestricted fourth-order curvature equation at zero field strength remains open. |
| §§19–22 | Checked the Berezin degree, momentum routing, the orientation of the single exchange in (22.3), and the conditions for the quantum crossing in (22.16). |
| §§23–24 | Matched evidence labels and hypotheses to the body. Distinguished the ordinary crossing problem from the defining quantum line. |

## Scope of independent review

Independent readers checked the methods, gauge theories, gravity and defects. A final reading identified corrections to (8.2), the perturbative order in §11, the two-tangent sign in §22 and the evidence labels in §23. The revised text incorporates those corrections.

The numerical writing score covers the automated checks. The manual review can be followed through the equations above and the grouped notation index. It does not certify global uniqueness of every local symbol or independently reproduce all cited computations. In particular the two rank bounds in (18.17) use the linked integer minors. The dimension calculation gives 1055 − 355 − 699 = 1. The nonzero pairing supplies the lower bound.

## File checks

The 150-page master and 11 chapter PDFs compile with zero undefined references, multiply defined labels or overfull boxes. A fresh build gave the same extracted text for each. All 260 distinct statement numbers cited from the companion volume agree with its labels. The [PDF checks](pdf-checks.txt) give page, link, external PDF link and private-use glyph counts for both editions. All chapter destinations and 24 distinct repository targets were checked in the checkout.

[Run the checks](../../../../writing_score/README.md) · [Strict audit data](strict.json) · [TeX audit](tex-audit.txt)
