# Contract: core paper `papers/core/` (about 100 pages)

User request: "rewrite the paper: with ~100 pages. mainly focus on our core contribution and the physical result. and put the github link in the paper for other computational middle steps not physically relevant".

Source: the unified paper `papers/unified/` (314 pp, commit 15e6af69), the complete reference; it stays unchanged.
`papers/core/sections/sNN_*.tex` start as copies of the unified sections; each writer cuts its files down in place.

## Rules (unchanged from `papers/unified/CONTRACT.md`; read it and `~/.claude/skills/axiomatic-formula-paper/SKILL.md`)

- Blocks, red boxes, `\storyline` (answer must cite a display that stays), `\origin` after every kept proposition/theorem/corollary/final calculation.
- Prose at most two rendered lines per run. Iron rule: add no unrequested content (no introductions, summaries, motivation).
- Status tags exactly as in the unified paper; never upgrade, never drop a tag.
- The 4d N=4 SU(2) threshold class and the level-24 census are the user's prior work: keep `\cite{LiQL}`, never claim them.
- Keep labels of kept blocks unchanged (other files cite them). Do not rename symbols.

## How to compress

1. Keep in full, with proof: every block in your must-keep list, and the blocks their proofs need, unless a needed block is a computation that is not physically relevant.
2. A computational intermediate step (a long Calculation, a certificate, a graph-by-graph value, a census, a table of coefficients, a benchmark) is replaced by its result plus links, one line:
   `\Uref{label}; \replay{\Repo{path}}` where `\Uref{label}` prints `[U, Calc. 8.43]` linked to the unified PDF on GitHub, and `\Repo{path}` is the block's existing repository path (a GitHub link).
3. A proof that is a long computation keeps its first and last equation and cites the rest: `\begin{proof} ... \Uref{calc:X}, \Repo{path}. \end{proof}`.
4. A dropped block that a kept statement still needs: keep its statement only, proof `\begin{proof}\Uref{label}.\end{proof}`; or cite `\Uref{label}` in place of `\ref{label}`.
5. Families of results become one table with a `\Uref` column; drop figures that served dropped blocks.
6. References to blocks of other sections: keep `\ref{label}`/`\eqref{label}` as they are; the lead converts references to dropped blocks into `\Uref` after all writers finish. References to blocks of your own files that you drop: write `\Uref{label}` yourself (drop the type word before it: `Theorem~\ref{X}` becomes `\Uref{X}`).
7. Appendices are dropped; a reference to an appendix block becomes `\Uref{label}`.

## Notation

Your `notation/sNN.tsv` (copied from unified): delete rows whose symbol no longer occurs in your files; a row whose first label is a block you dropped gets as first label the kept block or display that now defines the symbol (define it on the spot if needed). No new symbols.

## Do not touch

`sections/s00_*`, `s23_results.tex`, `s24_open.tex`, `main.tex`, `preamble.tex`, `build*.sh`, `make_*.py`, `results/`, `open/`, `ref/`, files of other writers, anything outside `papers/core/`. No git commands, no `build.sh` (the lead builds), no pip/downloads.

## Check

`zsh papers/core/build_one.sh sections/sNN_x.tex [...]`: 0 errors, 0 overfull, `unknown-U: 0`, prose check passed, page count within budget (undefined references to other sections are expected).

## Writers and budgets (pages of `build_one.sh` output)

| writer | files | budget | must keep (full statement and proof) |
|---|---|---|---|
| W1 | s01, s02, s03, s04, s04n | 13 | all axioms and definitions of Part A; eq:kernel, eq:Q, eq:theories; thm:fixed, thm:bdry, the loop-current and UV statements of §4; calc:nl-homotopy, prop:nl-nodict |
| W2 | s05, s06 | 12 | cor:vanishing, cor:fixedvanish, thm:unifvanish, the locality theorem(s) of §5; prop:bdry-related vanishing used by §13; the moves of §6, thm:reach-w |
| W3 | s07, s08, s09, s10 | 7 | statements only (proof: `\Uref` + `\Repo`): prop:series-ear, thm:ser-series, thm:per-expansion, cor:spkernel, thm:wheels, cor:lowloop, thm:ring, the main value tables as one table each; evaluator: one definition and one table |
| W4 | s11 | 7 | thm:phy-Qall, lem:weight, calc:phy-anomaly, thm:theta, thm:thetaT1, thm:omega2, thm:omega2T1, cor:anomall, calc:quant-N2 |
| W5 | s12, s13, s14 | 7 | cor:low-weight; prop:bdry03, thm:three-low, calc:phy-bdry ($k_\partial=k_{\rm CS}-h^\vee$); prop:phy-bps (with LiQL) |
| W6 | s15, s16 | 8 | thm:five-bare, cor:five-semisimple and the theorems they rest on; thm:six-all, calc:six-hcsalg |
| W7 | s17, s17n, s18 | 8 | thm:high-eightall, calc:high-ten; thm:nine-omega9, thm:nine-consistency, calc:nine-sign, calc:nine-o2 and the 9d statuses; thm:eleven-physical, prop:eleven-cancel |
| W8 | s19, s20, s21, s22 | 12 | thm:holo-fanclosed, thm:holo-det, cor:holo-allk; thm:branes-qmap, thm:branes-one; the K_166 orientation statement of §21; cor:lines-ybe, thm:lines-quantum |
