# Subject score (full score 100), defined 2026-12-14

Replaces [SCORE.md](../SCORE.md) (computation score, 99.07 on 2026-12-14) as the working score. Target: holomorphic–topological Feynman diagrams as a subject: general theorems, structure, infrastructure, canon, dissemination.

Credit rules:
- [chk] full; [drv] half; [open] zero.
- A universal statement (all graphs, all $n$, all $(H,T)$) earns its credit only with a proof valid at arbitrary size. Finite checks of a universal statement count as [drv].
- A result scattered over several reports counts once it is stated in one place (canon) with its proof or a pointer to its proof and its replay command.
- A reworded "needed for full marks" condition does not count as meeting the original one.

| id | item | max | score | evidence (2026-12-14) | needed for full marks |
|---|---|---|---|---|---|
| F1 | representation theorem: one statement for all $(H,T)$, all admissible graphs, sources $\lambda_v$, current words, topological momenta $\kappa_v$, defect and boundary vertices; convergence domain | 8 | 5 | [bulk Fourier](../explore/circuit-general/bulk-fourier/README.md) (sources, current words, $\kappa_v$, absolute convergence); [line defects](../explore/line-defects/README.md) (fixed vertices, grounded Laplacian); LLC §2; Paper II §2 | one theorem covering bulk, defect and boundary vertices together, with proof, in the canon; direct-integration control for each $(H,T)$ with $D\le6$, $T\le2$ |
| F2 | reduction calculus: moves with uniform proofs, reach theorem, termination and cost | 8 | 5.5 | SP, single/paired/sourced Y–Δ, ears, forests, Schur locality [chk]; [terminating original-graph reduction](../papers/I_circuits/README.md); census of reach through six loops at $D=2$ | reach theorem: the class of graphs reducible to a given core set, for all $(H,T)$ and $n$, with proof; cost bound in $|V|$ |
| F3 | number theory of kernels: value field per $(H,T,n)$ | 8 | 5 | [foundations text](foundations/text/main.pdf) §8: dimension shift (proof), finite span, wheels, half-integer, four-loop cores, value-ring table $R_{H,T,n}$; fixed-core finite span; sharp wheel span $\mathbb Q+\sum_j\mathbb Q\zeta(2j-1)$; $K_5$: $1,\zeta_3,\zeta_5$; [rational-pole closure](../explore/circuit-general/rational-pole-closure/README.md); four-loop $H=2$ span $1,\zeta_3,\zeta_5$ | theorem on the period ring of all admissible kernels at given $(H,T)$ and loop order $n$ (weight bound and ring), or a counterexample to the MZV statement |
| F4 | vanishing and selection theorems | 6 | 5.75 | [foundations text](foundations/text/main.pdf) §5: Theorem 5.2, Corollary 5.3; edge-dipole Theorem 5.5 (all $H$, new proof); [square of the Gaussian form](../explore/circuit-general/period-theorem-audit/README.md): $T\ge2$, all $n\ge1$; $T=1$, odd $n$; dipole vanishing; Laman counts | single statement including sources, current words, $\kappa_v$ and defect vertices, with proof, in the canon |
| S1 | universal BV structure: $\mathbf Q=\sum\hbar^nQ_n$, $\star$, QME, Leibniz, origin formula for every $(H,T)$ theory with polynomial interaction | 8 | 4.5 | [foundations text](foundations/text/main.pdf) §9: $\mathbf Q$, QME, nilpotency (imported $L_\infty$ axiom), selection corollary, status table by theory; LLC (4d $\mathcal N=1$); Paper II (3d, 5d, 6d, 8d, 10d); [taxonomy](../explore/taxonomy/TAXONOMY.md) one loop for 14 twists | theorem uniform in $(H,T)$ and interaction, with proof; anomaly classification as a corollary |
| S2 | agreement with independent physics | 6 | 3.5 | one-loop anomalies $=-I^{\rm phys}_{d+2}$ for 14 twists; Konishi anomaly; Fernández $\mathcal M_{0000}$; Bittleston (C.15); GKW eq. 109 | six independent physical quantities from distinct theories matched, each with a replay |
| S3 | breadth: theories with $Q_n$ to the first nontrivial order | 6 | 5.5 | PLAN §10 rows $(1,0)$–$(5,1)$, defects | every row of PLAN §10, including defect and boundary theories |
| C1 | universal evaluator: any admissible graph, any $n$, sources, current words, $\kappa_v$, defect vertices; exact value or certified bound | 8 | 4 | [evaluate_bulk](../code/htk/bulk_kernels.py): bulk, $n\le5$, $\kappa=0$; one test file | all $n$ with stated cost; $\kappa_v$ and defects; documented API; test suite; independent review |
| C2 | canonical atlas: graph IDs, all admissible graphs per $(H,T,n)$ to stated bounds, values with provenance, machine-readable, validator | 7 | 2 | [graph counts](../results/graph_counts.txt); values in ~100 report folders, mixed formats | one database with canonical IDs, provenance and a validation script that recomputes a sample |
| E1 | textbook: axioms to frontier, worked examples, exercises with solutions, one notation | 10 | 6 | §9 quantization, §11 notation table; §8 periods; [foundations text](foundations/text/main.pdf) (9 pp: axioms, counting, representation, vanishing, locality, moves, duality, 4 exercises with solutions); [handbook](../notes/lecture-monograph/README.md) (63 pp), [5d CS monograph](../notes/5d-cs-lecture-monograph/README.md), Papers I–III, LLC axiomatic edition | foundations text stating every theorem of F1–F4, S1 with proof; worked calculations; exercises with solutions; notation table |
| E2 | problem list: numbered problems, precise statements, evidence, status | 5 | 4 | [PROBLEMS.md](PROBLEMS.md): 21 problems A1–D2, each with formula, evidence, status | one list, every problem a formula, with evidence and status, kept current |
| E3 | literature map and benchmark reproduction | 5 | 3 | Fernández, Bittleston, GKW eq. 109, Broadhurst/Schnetz, operatope | every quantitative statement of the parent papers reproduced or marked inapplicable, with replay |
| E4 | independent verification of the main theorems | 5 | 2 | internal AI reviews in `notes/reviews/` | each theorem of the canon re-derived by an independent method; one external human referee report |
| D | dissemination (author's actions) | 10 | 2 | LLC on arXiv (2611.24160) | Papers I–III and the foundations text on arXiv; journal acceptance; external use |
| | **total** | **100** | **57.75** | | |

## Log
- 2026-12-14: rubric defined; 51.5.
- 2026-12-14: PROBLEMS.md (E2 +2.5); foundations text §§1–7 and exercises (E1 +1, F4 +0.5); 55.5.
- 2026-12-14: edge-dipole vanishing proved for all $H$ at $T=1$ (Lemma 5.4, Theorem 5.5; F4 +0.25); 55.75.
- 2026-12-14: structure extract (16 entries, replays pass); periods section §8 with value-ring table (F3 +0.5, E1 +0.5); 56.75.
- 2026-12-14: quantization section §9 and notation table (S1 +0.5, E1 +0.5); 57.75.
