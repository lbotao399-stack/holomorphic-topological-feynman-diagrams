# Paper II: quantum supercharges, anomalies and all-order quantization

*Exact Feynman diagrams of twisted supersymmetric theories, II: Quantum supercharges, anomalies and all-order quantization*.

Paper II of the series in [SPLIT_PLAN.md](../SPLIT_PLAN.md). It assembles rooted-graph supercharges with their original heat normalizations, field signs and color contractions. The three-dimensional calculation gives the two-loop differential and spin-five cohomology of the GL(2) theory with one fundamental multiplet. For two abelian chirals, the direct spin-six graph at charges (1,2) gives 31/225 in rational units. Lifting through two loops contributes −10249/900, so the fourth differential gives −45/4. The proof determines the charge dependence, the complete neutral level comparison through spin eight and a nonzero family at every higher integer spin for unequal real charge magnitudes. The oriented heat form and an independent Ward coefficient give the same normalization at every even loop order.

The new [operator theorem](sec3_cycle.tex) and [cycle proof](supp_cycle.tex) compute the full abelian direct operator on finite jets at every even order. Two simplex laws sum the labelled attachments and keep track of the first path current. For unequal nonzero real charge magnitudes the [neutral proof](supp_neutral.tex) gives the comparison at every spin through degree two. At spins nine and ten the dimensions in degrees one through four are (3,33,46,0) and (3,36,82,1), with zero in the other degrees.
At spin eleven the relative neutral dimensions first differ. They are
$(3,42,127,2)$ at quantum zero level and $(3,42,128,3)$ at classical
nonzero level. See the [raw rank calculation](../../notes/reviews/2026-12-13-level-eleven.md)
and the [exceptional charges](../../notes/reviews/2026-12-13-level-eleven-roots.md).

The five-dimensional calculation gives the bare anomaly, the type-A quantization criterion in the stated equivariant holomorphic sector, all-order existence and counterterms through order four.

The higher-dimensional chapters include the all-order marked-form signs on C^{3|2} and C^{4|1}, all 63 fourth-order rooted kernels on C^{4|1}, bare third-order curvature on C^5, and the anomaly-insertion identity on C^3. The eight-dimensional integration is a finite factorial formula for arbitrary balanced sources and every finite word of original holomorphic currents. Its geometric completeness does not claim that all remaining direct physical-color compositions have been computed.

## Files

| Files | Content | Main-PDF pages |
|---|---|---|
| `sec0_abstract.tex`, `sec1_intro.tex` | Abstract, argument map, conventions for proved and computed claims | 1–3 |
| `sec2_setup.tex` | Rooted graphs, Kirchhoff kernels, theta integrals, heat normalizations | 3–6 |
| `sec3_three.tex` and six included proofs | Two-loop differential, spin-five cohomology, four-loop Ward identity, neutral comparison and all abelian jets | 7–19 |
| `sec4_five_setting.tex` through `sec8_central.tex` | Local cohomology, anomaly, classification, counterterms, central-field cancellation | 20–34 |
| `sec9_higher.tex` and its included files | Six-, eight- and ten-dimensional operators and the C^3 insertion identity | 34–45 |
| `sec9e_eight_sign.tex` | Complete eight-dimensional heat-mark sign, normalization, symmetry and composition proof | 40–42 |
| `sec9f_eight_four.tex` | Complete fourth-order integration, original-current reconstruction, polynomial charts and factorial moments | 43–44 |
| `sec10_open.tex`, `sec11_conclusion.tex` | Remaining physical calculations and a conclusion separating explicit results from analytic inputs | 45–46 |
| `appendix_certificates.tex`, `refs.bib` | Claim-to-certificate table and references | 47–49 |
| `supplement.tex`, `supp_*.tex` | Chern–Simons forms, local cohomology, marked theta integrals, brackets, invariant dimensions, even-order Ward coefficients and the three-ghost, cycle and neutral proofs | 27 supplement pages |
| `repo_links.tex`, `story.json`, `build.sh`, `verification/` | Evidence links, claim map, portable build, source and render receipts | |

## Build

```sh
bash build.sh
```

The main text has **49 pages** including references and appendices. The supplement has **27 pages**. Both build with zero errors, overfull boxes, undefined or multiply defined references, unresolved supplement pointers, unknown repository keys and missing characters. See [build.json](verification/build.json) and [render-check.json](verification/render-check.json).

## December 13 checks

The [charge and normalization review](../../notes/reviews/2026-12-13-paper2-charge.md) checks the direct graph, lower-order lift, exceptional rows and the two sign calculations. The [derivative review](../../notes/reviews/2026-12-13-paper2-derivatives.md) checks the rank certificate and the arbitrary-spin argument. The [cycle audit](../../notes/reviews/2026-12-13-paper2-cycle.md) checks 2,856 covariance pairings. The [neutral audit](../../notes/reviews/2026-12-13-paper2-neutral.md) checks the two-pole argument, seven detector terms and an independent full level-one calculation. The complete neutral comparison in higher degrees above spin ten is open.

For the normalization in Section S.9, the displayed $W_1$ represents twice the linear generator $vt_1-ut_2$. The triangular detector therefore uses $A_1/2$. In the count-two paragraph $b=b_1/u$, so its repeated primitive is also divided by $u$.

The [render replay](verification/check_render.py) reads both PDFs with PyMuPDF. It renders every page, checks text boxes and resolves 530 internal links and 72 destinations in the other PDF. Of 85 distinct repository targets, 83 point to files at [the pinned revision](https://github.com/lbotao399-stack/holomorphic-topological-feynman-diagrams/tree/0700db4b800cb6e9a1613e00f5eab7662e706784). Two bibliography entries point to companion directories. The logs show three underfull lines in the main text and one in the supplement. The bounding-box check found no text outside a page. To compare the checked PDFs with the recorded hashes and layout, run

~~~sh
python3 -B verification/check_render.py | cmp - verification/render-check.json
~~~

## Evidence and scope

The all-order sign proof derives the marked exterior determinant, the heat-slot Koszul sign, the Gaussian constant, the classical slot factor and the rooted automorphism weight. The quadratic consequence uses Wang's analytic Schwinger-boundary theorem with its stated hypotheses; finite sign checks are recorded separately. The fourth-order theorem proves the finite factorial formula and absolute convergence on polynomial charts. Independent expanded original Jacobians check nonzero values and inserted currents.

The five-dimensional all-order statement uses local-germ obstruction theory. Its locality, derivative bound and proper-face inputs have separate primary-source pinpoints. The four-loop numerical periods have direct evaluations, while the general master reduction remains identified as an external input. The nonzero ten-dimensional square is a result for the bare open theory; its cohomology class and cancellation in a coupled theory remain open.

Sources copied from `notes/flagship/`, `notes/3d-supercharge/`, `notes/5d-cs-all-orders/` and the calculation directories retain their independent scope and provenance. Companion citations use `../companions.bib`; supplement pointers use the `S:` prefix.

## Review

The [2026-12-09 revision receipt](verification/2026-12-09-revision-review.md) records the bounded claim, source and render review. The [independent mathematical review](../../notes/reviews/2026-12-09-paper-ii-eight-dimensional-review.md) accepts the new sign and fourth-order proofs. It does not replace the separate original-calculation replays or an external referee report.

The previous editorial 977.5/1000, strict-reader 90/100 and task 100/100 values are historical, not new scores. This revision adds the previously missing conclusion and resolves the documented source pinpoints within its stated scope; it does not claim a complete independent rereading of every cited paper. Author approval, external review and hosted Academic Narrated Reader synchronization remain pending. The Reader runtime and deployment configuration are unavailable in this environment; no hosted-reader publication is claimed.
