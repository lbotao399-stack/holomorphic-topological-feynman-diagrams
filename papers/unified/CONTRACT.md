# Contract: unified paper `papers/unified/`

Title: *Exact Feynman diagrams of twisted supersymmetric theories* (one paper: Papers I, II, III, `papers/evaluation`, `subject/foundations/text`).
Repo root: `/Users/libotao/claude_work/holomorphic-topological-feynman-diagrams` (written `$R` below).

## Style (axiomatic-formula-paper skill, `~/.claude/skills/axiomatic-formula-paper/SKILL.md`; read it first)

- Blocks only: `axiom` (data assumed, imported theorems with citation), `definition`, `calculation`, `proposition`/`theorem`/`lemma`/`corollary`, `proof`. Proofs are equation chains citing blocks by `\ref`; end with `\qedhere` or the qed mark.
- Feynman-diagram calculations: `\step{1}{Graph}` `\step{2}{Rules}` `\step{3}{Integral}` `\step{4}{Value}`; a family ends in one sum equation.
- Prose: at most **two rendered lines** per text run (between displays, block boundaries, captions, list items). Turn content into equations, table rows or figure labels. Do not split one sentence into several runs to dodge the limit.
- Every section starts `\section{Title}\label{sec:KEY}` then `\storyline{question}{answer: \eqref{...}}`.
- Red frames (`\rbox{...}` inside an equation, or `resultbox` around several lines) for the results a reader would quote; never for intermediate steps.
- After every proposition, theorem, corollary and final calculation: `\origin{...}` naming the mechanism by name **and** symbol. Kernel mechanisms: word factor $\Wm$ (`\Wm`), Kirchhoff factor $\Uhol$ (`\Uhol`), Pfaffian factor $\Tzero$/$\Ttop$ (`\Tzero`, `\Ttop`), current factor $\Jl$ (`\Jl`). Results whose mechanism lies outside the kernel name their source object (e.g. "colour factor of the $Q_n$ fan", "Weingarten inverse of the polarized differential", "Koszul complex of the further-twist symbol").
- Checks: `\replay{... \Repo{path} ...}`. Every `\Repo` path must be tracked: `git -C $R ls-files --error-unmatch path` succeeds. Untracked paths are not cited.
- Status tags (Axiom `ax:status`, Section 1): `\status{P}` proved here, `\status{P+C}` proved with replayed certificates, `\status{C}` exact finite computation (replayed), `\status{D}` derived, conditional on stated conventions or inherited inputs (the source's [drv], "remark"), `\status{S}` imported from the cited source, `\status{O}` open. Put `\status{..}` at the end of the block title of every block that is not `P`: `\begin{proposition}[Title; \status{D}]`. Keep every source status: never upgrade [drv]/[open], keep imported axioms imported, keep "normalization not fixed" statements (e.g. $N_2^{(1)}$) as stated.
- No `\sim`, `\approx`, `\propto`, no unspecified coefficients. Scope (loop order, gauge algebra, range) inside each statement.
- Honesty: every stated result is proved, computed (Calculation with `\replay`), or imported (Axiom with `\cite`). BPS lifting (N=4 SU(2) $\mathcal O_0$, level-24 census) is the author's prior work: cite `\cite{LiQL}`, never claim it.
- CLAUDE.md iron rule: add no unrequested content. Drop introductions, outlooks, conclusions, motivation, history paragraphs. Keep results, definitions, proofs, calculations, tables, figures.
- Affirmative wording; avoid "only" and "does not" in authored text.
- Figures (tikz, styles `vx rt fx ed oe oeq box ar lab` from `preamble.tex`): about one per two blocks where a graph, routing or complex is involved; caption ≤ 2 lines. Existing tikz figures of the sources can be reused.
- Repetition: one full derivation per mechanism; further instances become table rows or one sum equation with a `\Repo` link.

## Notation

- Shared symbols: `ref/ev_notation.tsv` (323 rows: regex, symbol, defining label, meaning). Never give one of these symbols a second meaning; rename in your section instead (e.g. eval's $O_n$ is the $n$-loop obstruction of Definition `def:Q`; the threshold class is $\mathcal O_0$, its completion terms $\tilde{\mathcal O}_m$; quantum supercharge $\mathbf Q=Q_0+\sum_n\hbar^nQ_n$, `\mathbf Q`).
- Your file `notation/sNN.tsv` (and `aNN.tsv` for an appendix): one row per symbol your section defines: `regex<TAB>symbol (LaTeX, no $)<TAB>defining label<TAB>meaning`. The regex matches the LaTeX source of the symbol alone (guard short names with `(?<![A-Za-z\\])` and `(?![A-Za-z])`). No symbol column duplicates `ref/ev_notation.tsv` or another section. The first-use check (`first_use.py`) flags any listed symbol used before its defining label.
- Macros: `preamble.tex` defines `\Q \R \C \Z \N \F \ii \g \fsl \fgl \fso \fsp \Pf \tr \Tr \ad \Ber \sgn \Res \Sym \rank \Aut \dbar \dd \Wm \Uhol \Ttop \Tzero \Jl \Repo \replay \status`, and the sty defines `\rbox resultbox \step \storyline \origin`. New macros: `macros/sNN.tex`, `\newcommand` only, names not already defined (grep `preamble.tex` and `macros/`).

## Labels and references

- Existing labels of `papers/evaluation` (`ref/ev_labels.txt`) are kept with the same name wherever the block lands; cite them freely.
- Foundations labels (`ref/fd_labels.txt`): `ref/fd_to_ev.tsv` says for each one whether it duplicates an evaluation label (cite the evaluation label) or is NEW (imported by the writer of its section, label kept).
- New labels: `kind:KEY-name`, `eq:KEY-name`, `fig:KEY-name`, `tab:KEY-name` with your section KEY (table below). Labels from Papers I–III are renamed into this form (they collide otherwise).
- Cross-section references: only to labels in `ref/ev_labels.txt`, NEW foundations labels, and the section labels `sec:KEY` below. A reference to a block of another new section is `Section~\ref{sec:KEY}`.
- Citations: unified keys of `bibliography.tex` (`BIBKEYS.tsv` maps source keys). `\cite{PaperI}`, `\cite{PaperII}`, `\cite{PaperIII}`, `\cite{Foundations}` do not exist: write `Section~\ref{sec:KEY}` instead. A missing reference: add `\bibitem{Key} ...` lines to `bib/sNN.tex` (yours only).

## Sections (file, label, writer)

| file | label | title | writer | sources |
|---|---|---|---|---|
| s01_axioms | sec:axioms | Axioms and conventions | lead | eval s01 |
| s02_kernel | sec:kernel | Kernel, BV data and theories | lead | eval s02, eval def:Q, theory table |
| s03_counting | sec:counting | Degree, scaling and admissible graphs | lead | eval s03 |
| s04_representation | sec:representation | Unified Schwinger representation | W-A | eval s04 + fd def:mixed, thm:unified, cor:T2limit |
| s05_vanishing | sec:vanishing (subsection sec:locality) | Vanishing and locality | W-A | eval s05, s06 + fd def:classes, thm:unifvanish, prop:bdryclass |
| s06_moves | sec:moves (subsection sec:per-nf) | Reduction moves and reach | W-A | eval s07, eval s09 §Normal form (sec:per-nf, def:per-moves … calc:per-nfatlas), fd s07 NEW blocks (Y0 reach at every source set, SPQR, identities, cost) |
| s07_series | sec:series | Sourced circuits and rational series | W-I | eval s08 + Paper I §2, §4, §5, §6.1, App. A, supplement |
| s08_periods | sec:periods | Periods and the period ring | W-P | eval s09 without §Normal form + Paper I §3 + fd prop:nspcost, calc:nspcost, ax:linred, lem:ring-*, thm:ring, calc:ring-cores |
| s09_values | sec:values | Evaluated kernels | lead | eval s10 |
| s10_evaluator | sec:evaluator | Evaluator, atlas, fast route and benchmarks | lead | eval s12, eval calc:phy-bench, calc:phy-disagree |
| s11_quantization | sec:quantization (subsections sec:phy-Q, sec:phy-anomaly, sec:phy-bdry) | Quantization | W-Q | eval s11 §§phy-Q, phy-anomaly, phy-bdry (general blocks) without def:Q + fd s09 NEW blocks (two-loop anomaly at T=0 and T=1, calc:bv, cor:A8int) |
| s12_low | sec:low | One and two dimensions | lead | (0,1), (1,0), (0,2) |
| s13_three | sec:three | Three dimensions | W-3 | (0,3): fd prop:bdry03, calc:bdry03, calc:bdry03rows; (1,1): Paper II §3 + supp S.1, eval ax:phy-3d, calc:phy-assembly, calc:phy-bdry, calc:phy-tadpole |
| s14_four | sec:four | Four dimensions | lead | (2,0) N=1, N=2, N=4, Operatope; (1,2) 4d CS |
| s15_five | sec:five | Five dimensions | W-5 | Paper II §2 (rooted graphs, theta kernels; dedup against sec:quantization), §§4–8 + supp S.2–S.5 |
| s16_six | sec:six | Six dimensions | W-H | Paper II §9.1, §9.4 = eval calc:phy-hcs; eval calc:phy-6d, calc:phy-celestial + fd def:celope, prop:celgraphs |
| s17_higher | sec:higher (subsections sec:eight, sec:nine, sec:ten) | Eight, nine and ten dimensions | W-H | Paper II §9.2, §9.3, sec9e, sec9f |
| s18_eleven | sec:eleven | Eleven dimensions | W-11 | Paper III §9.1, §10 + supp S.4, S.5, stationary, metric transfer, cycle supplements |
| s19_holography | sec:holography | Twisted holography | W-D | Paper III §§2–7 + supp S.1–S.3 |
| s20_branes | sec:branes | Brane complexes | W-B | Paper III coherent_lift, one_flavour_cohomology, general_flavour_cohomology, quantum_brane + their supplements |
| s21_bulk | sec:bulk | Bulk side and type IIB tests | W-D | Paper III §8, §§9.2–9.4 |
| s22_lines | sec:lines | Line defects in four-dimensional Chern–Simons theory | W-L | Paper III §11, ordered_crossing, quantum_line_gate + supp S.6, S.7, S.8, angular chambers, ordered bulk, quantum line; eval calc:phy-wilson; fd calc:bdrycs stays with lead |
| s23_results | sec:results | Results | lead | |
| s24_open | sec:open | Open problems | lead | open/*.tsv |
| aNN_KEY | sec:app-KEY | appendices (one per writer, optional) | writer | supplements, certificates |

Parts: A Framework (s01–s03), B Methods (s04–s11), C Theories by dimension (s12–s18), D Holography, branes and line defects (s19–s22), E Results and open problems (s23–s24), then notation index, bibliography, appendices.

## Deliverables per writer

1. `sections/sNN_KEY.tex` (and optionally `sections/aNN_KEY.tex`, starting `\section{...}\label{sec:app-KEY}`; long tables, certificates, supplement derivations).
2. `notation/sNN.tsv` (and `aNN.tsv`).
3. `macros/sNN.tex` (optional), `bib/sNN.tex` (optional).
4. `results/sNN.tsv`: one row per red-boxed result: `label<TAB>name<TAB>formula (LaTeX, ≤ 70 chars)<TAB>scope<TAB>origin (factor or source object)<TAB>status`.
5. `open/sNN.tsv`: one row per open problem or [open] statement of your sources: `name<TAB>statement (LaTeX, ≤ 120 chars)<TAB>source file:line<TAB>pointer label`.
6. `zsh build_one.sh sections/sNN_KEY.tex [sections/aNN_KEY.tex]` reports `errors: 0  overfull: 0  undefined citations: 0` and `prose check passed`. Undefined references to labels of other sections are expected.

## Rules

- Write only your own files (table above and deliverables). Read anything. Never edit `papers/evaluation`, `subject/`, `papers/I_*`, `papers/II_*`, `papers/III_*`, `notes/`, `explore/`.
- No git commands that change state (no add, commit, stash, checkout, reset, pull). `git ls-files`, `git log`, `git show` are fine.
- No pip installs, no downloads. Heavy jobs only via `python3 $R/subject/atlas/guard.py --rss 2000 --wall 1200 -- cmd`. Kill only processes you started.
- Do not run `build.sh` (the lead runs the full build).
