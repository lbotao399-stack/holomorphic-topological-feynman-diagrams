# Paper I: sourced circuits and finite period spaces

Title (proposed): *Exact Feynman diagrams of twisted supersymmetric theories, I: Sourced circuits and finite period spaces*.

Paper I of the series in [`../SPLIT_PLAN.md`](../SPLIT_PLAN.md). Source (read only): `notes/methods-paper/`. Results: source-preserving elimination with all original currents on every product forest; convergent rational cube series with explicit rational tail; finite rational period span and stabilization at a fixed Kirchhoff core for all positive integer pole orders; wheel span $\mathbb Q+\sum_{j=2}^{n-1}\mathbb Q\,\zeta(2j-1)$ for $n\ge3$, $q\ge3$; bare kernel and all eleven first-current spinors of a five-loop quartic forest as complete polynomials in three free sources; complete independent three-dimensional physical assembly, from the original Gaussian edge forms through every Wick contraction and the absolute loop normalization.

For a charge-one chiral field in abelian three-dimensional gauge theory with zero Chern–Simons level and zero superpotential, the last calculation gives the exact perturbative local image

\[
Q\left(-\frac12B^2\partial c+B\partial\phi\,\psi\right)
=\frac{\hbar^2}{32\pi^2}\partial c\,\partial^2c.
\]

The numerical coefficient was previously known in the source three-dimensional calculation. The new deliverable is its full independent derivation inside this methods paper, including the derivative-current integrals, signs, symmetry and coupling factors. The five-loop two-holomorphic-dimensional forest above remains a separate geometric calculation; its physical theory assembly is not claimed here.

Companions: [Paper II](../II_supercharges/README.md) (`\cite{PaperII}`), [Paper III](../III_holography/README.md); entries in `../companions.bib`.

## Effective reduction and first levels

The [13 December revision](main.pdf) includes a direct proof of a sufficient stabilization level for rational powers with bounded denominator. Theorem 3.9 bounds the dimension per residue by normalized cotree volume. Corollary 3.10 finds the first stable level exactly for series and parallel extensions of a cycle. Its seven-edge example starts at level four with period $1/24$. The [independent proof](../../notes/reviews/2026-12-13-first-level.md) uses integer allocations on a tree and an explicit formula in terms of cuts.

The [exhaustive test](verification/first-level.py) builds series and parallel networks from two closing edges, keeps one per isomorphism class of cotree sets and tests every rational residue modulo two and three through five edges, and modulo two through six edges. The numerator of each pole runs from one to the denominator times the edge count. Every proper nonempty edge set is checked by the strict cycle-rank inequality, with no recursive integration in that test. The predicted and observed supports agree in 2,792 residue cases with 300,276 convergent labelled power vectors across the retained graphs. [Full counts](verification/first-level.json)

From this directory run the following commands. The render check uses PyMuPDF on the committed PDFs.

~~~sh
python3 -B verification/first-level.py | cmp - verification/first-level.json
python3 -B verification/render.py | cmp - verification/render-check.json
~~~

## Files

| file | content | pages (main.pdf) |
|---|---|---|
| `main.tex`, `preamble.tex` | title, abstract, input list; packages and macros (shared with the supplement) | 1 |
| `sections/introduction.tex` | §1 questions, prior work, results with scopes, normalization | 2–4 |
| `sections/networks.tex` | §2 current-area identity, sourced elimination, transfer differentials, series chains, cube atlas, rational series, controls | 5–14 |
| `sections/periods.tex` and `sections/effective.tex` | §3 Hepp sectors, relative boundary complex, finite span and stabilization, wheel span, classical $q=2$ periods | 14–33 |
| `sections/currents.tex` | §4 five-loop source-current family | 33–37 |
| `sections/assembly.tex` | §5 original forms, six graph kernels, six derivative integrals, all thirty contractions and the exact physical image | 37–40 |
| `sections/implementation.tex` | §6 target certificates, scalar controls, census scope, reproducibility | 40–43 |
| `sections/discussion.tex` | §7 rational differential with period-valued solutions, open problems | 43–45 |
| `sections/certificates.tex` | App. A $K_4$ base range, boundary primitives, evidence packages | 46–47 |
| `references.bib`, `main.bbl` | bibliography, with primary-source pinpoints documented separately | 48–50 |
| `generated/*.tex` | tables from `notes/methods-paper/generated/` | |
| `supplement.tex` | all 484 source-monomial rows of the five-loop family (13 pp) | |
| `story.json` | claim roles, labels and dependencies, including the physical assembly | |
| `verification/` | build results, source pinpoints and scoped revision review | |

## Build

```sh
bash build.sh
```

Main 50 pp, supplement 13 pp; 0 errors, 0 Overfull boxes, 0 undefined or multiply defined references. The script discovers standard TeX tools on `PATH` and enforces the main-text page limit. Exact build counts are in [`verification/build.json`](verification/build.json).

From the repository root, replay the independent physical assembly with

```sh
python3 explore/circuit-general/physical-assembly/verify.py --symbolic --compare
```

This checks all 30 marked Gaussian forms symbolically, compares 126 full source polynomials after their independent calculation, retains all 30 physical contractions, and verifies the literal tree differential and Ward identities on 169 declared finite inputs. Existing methods data replay remains `python3 notes/methods-paper/run_checks.py`.

## Review

The earlier `research-writing`, profile `article`, review recorded editorial 772.5/790, strict reader 72.5/100, task checks 100/100, decision REVISE. Those historical scores are not recomputed or relabelled here.

The 8 December 2026 revision adds the complete physical assembly, expands the §2.4 factor-count proof, separates the earlier and independent results, and removes the conflicting use of $P$ for a period. See [`verification/2026-12-08-revision-review.md`](verification/2026-12-08-revision-review.md) and [`verification/source-pinpoints.md`](verification/source-pinpoints.md). The independent scientific reviewer accepted the assembly and its normalization in [the review record](../../notes/reviews/2026-12-09-physical-assembly-review.md). This is an internal review; external review and author approval remain distinct. The author block is unchanged. Hosted Reader synchronization has not been performed in this environment.

For the 13 December revision all 63 pages were rendered and inspected in contact sheets. The new proof was also checked at page scale. All 387 internal links resolve. The [render record](verification/render-check.json) identifies both files by hash. The supplementary bookmarks now retain edge orientations. The generated coefficient tables are unchanged.
