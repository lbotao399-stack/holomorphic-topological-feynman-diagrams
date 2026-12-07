# Paper I: sourced circuits and finite period spaces

Title (proposed): *Exact Feynman diagrams of twisted supersymmetric theories, I: Sourced circuits and finite period spaces*.

Paper I of the series in [`../SPLIT_PLAN.md`](../SPLIT_PLAN.md). Source (read only): `notes/methods-paper/`. Results: source-preserving elimination with all original currents on every product forest; convergent rational cube series with explicit rational tail; finite rational period span and stabilization at a fixed Kirchhoff core for all positive integer pole orders; wheel span $\mathbb Q+\sum_{j=2}^{n-1}\mathbb Q\,\zeta(2j-1)$ for $n\ge3$, $q\ge\max(3,n-1)$; bare kernel and all eleven first-current spinors of a five-loop quartic forest as complete polynomials in three free sources.

Companions: [Paper II](../II_supercharges/README.md) (`\cite{PaperII}`), [Paper III](../III_holography/README.md); entries in `../companions.bib`.

## Files

| file | content | pages (main.pdf) |
|---|---|---|
| `main.tex`, `preamble.tex` | title, abstract, input list; packages and macros (shared with the supplement) | 1 |
| `sections/introduction.tex` | §1 questions, prior work, results with scopes, normalization | 2–4 |
| `sections/networks.tex` | §2 current-area identity, sourced elimination, transfer differentials, series chains, cube atlas, rational series, controls | 4–13 |
| `sections/periods.tex` | §3 Hepp sectors, relative boundary complex, finite span and stabilization, wheel span, classical $q=2$ periods | 13–25 |
| `sections/currents.tex` | §4 five-loop source-current family | 25–29 |
| `sections/implementation.tex` | §5 target certificates, scalar controls, census scope, reproducibility | 29–32 |
| `sections/discussion.tex` | §6 rational differential with period-valued solutions, open problems | 32–34 |
| `sections/certificates.tex` | App. A $K_4$ base range, boundary primitives, evidence packages | 34–37 |
| `generated/*.tex` | tables from `notes/methods-paper/generated/` | |
| `supplement.tex` | all 484 source-monomial rows of the five-loop family (13 pp) | |
| `story.json` | 20 story elements with role, label, dependencies | |

## Build

```sh
zsh build.sh
```

main 38 pp, supplement 13 pp; 0 errors, 0 Overfull, 0 undefined. Data replay: `python3 notes/methods-paper/run_checks.py`.

## Review

`research-writing`, profile `article`: editorial 772.5/790, strict reader 72.5/100, task checks 100/100, decision REVISE. Open: B6.2 (§2.4 factor-count step terse), C1.3/L.3 (provenance sentences), L.1, L.2, N.4 ($P$ for numerator and period), J.4.
