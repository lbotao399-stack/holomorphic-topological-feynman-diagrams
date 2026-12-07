# Three companion papers I, II, III (2026-12-07)

Model: `lbotao399-stack/holomorphic-twist-quantization`, `papers/{I_dr,II_costello,III_twist}` and its `SPLIT_PLAN.md`.

Series title: *Exact Feynman diagrams of twisted supersymmetric theories*.

| paper | folder | title | sources (read only) | main text |
|---|---|---|---|---|
| I | `papers/I_circuits` | I: Sourced circuits and finite period spaces | `notes/methods-paper/` (paper + supplement) | ≤ 50 pp |
| II | `papers/II_supercharges` | II: Quantum supercharges, anomalies and all-order quantization | `notes/5d-cs-all-orders/`, `notes/flagship/`, `notes/3d-supercharge/`, `explore/six-d-Q3/`, `explore/taxonomy/{8d-order-three,10d-order-three,higher-order-completion}/`, `explore/physics/anomalies/q2-insertion/` | ≤ 50 pp |
| III | `papers/III_holography` | III: Twisted holography, branes and line defects | `notes/twisted-holography-paper/`, `explore/twisted-holography-N4/` (incl. `six-over-N2/`, `finiteN_k2/`), `notes/twisted-sugra-bulk-tests/`, `explore/sugra-11d-qme/curvature-coupling/`, `explore/line-defects/{4d-cs-crossing,wilson-cubic}/` | ≤ 50 pp |

Not in the series: `notes/lecture-monograph/`, `notes/5d-cs-lecture-monograph/` (handbooks), `notes/interpretation/`.

## Rules

- Sources under `notes/` and `explore/` are never edited. Each paper folder copies what it needs.
- Main text ≤ 50 pages including references and appendices. Long tables and complete coefficient lists go to `supplement.tex` (Supplementary Section S.x) or to a repository link `\ghlink{<path>}{…}` → `https://github.com/lbotao399-stack/holomorphic-topological-feynman-diagrams/blob/main/<path>`.
- About three core calculations per paper in full; other diagrams: figure or table entry, value, repository link.
- Every printed value is copied from a [chk] source or derived in the paper. [drv] and [open] keep their status in the text (conjecture, remark, open problem).
- Companion pointers: `\cite{PaperI}`, `\cite{PaperII}`, `\cite{PaperIII}` from `papers/companions.bib`; section/theorem pointers through `xr-hyper` with prefixes `I:`, `II:`, `III:`. Each paper reads standalone.
- Author block as in the source papers. Titles proposed; the author decides.
- Build: 0 errors, 0 undefined references (companion pointers excepted before the cross-build), 0 Overfull boxes.
- Writing review: `research-writing` skill (`lbotao399-stack/research-writing-skills`, `skills/research-writing`), profile `article`; worksheet outside the manuscript.
- Reader: each `main.tex` converted to an Academic Narrated Reader (`papers/reader_build/`), registered in the local Reader Library and synchronized to the hosted Reader Library.
