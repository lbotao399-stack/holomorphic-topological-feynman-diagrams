# Second review of `evaluate()` and `subject/fast` (2026-12-14)

Object: [evaluate.py](evaluate.py) (md5 `328452470b0df5e53cb8ab2dd26fa8ad`, git `775940a7`; copy: [review2/evaluate_snapshot_at_review.py](review2/evaluate_snapshot_at_review.py), line numbers below refer to it; during the review the concurrent `cost_estimate` edit inserted 33 lines after line 1171 (current md5 `55d7c452debda9b0f9d82b94d6c541ad`): lines ≤ 1171 unchanged, findings 2–4 and 6 re-run on the current file with identical output), [../fast/fast.py](../fast/fast.py) (md5 `685a22aeb03d018296ceeb388464dd2d`), [../fast/t1mod.py](../fast/t1mod.py) (md5 `88411a7a6b363eede3983231a6a67216`). Nothing outside `review2/` and this file was changed. REVIEW.md findings 1–9 not repeated.

Every run: `PATH=/Users/libotao/MinerU/.venv/bin:$PATH PYTHONPATH=$HOME/Library/Python/3.13/lib/python/site-packages:REPO/code PYTHONDONTWRITEBYTECODE=1 python3 REPO/subject/atlas/guard.py --rss 2000 --wall 1200 -- python3 -u <script>`, from `review2/`.

## 1. Findings (reproduced)

| # | file:line | scenario: input → output | reproducer → log | severity | confidence |
|---|---|---|---|---|---|
| 1 | fast.py:686–690, t1mod.py:199–200 (also fast.py:400) | series-parallel graph, $T=1$, $n=6$: periods-first branch (FAST.md 1.8) catches `ArithmeticError` only, `t1mod.batch` raises `ValueError` for $n\notin\{2,4\}$. `evaluate_fast([(0,1)]*7, 0, 1, None)` → `ValueError: Gaussian pairing implemented for n = 2, 4`; expected $\pi^3$ (= `evaluate`, = `evaluate_fast(..., route="sp")`) | [bug01.py](review2/bug01.py) → [bug01.log](review2/bug01.log) | crash | high |
| 2 | evaluate.py:986–990 (`_sparsity_zero` before any `source_vectors`) | non-admissible graph, $\kappa=0$: `lam` not validated; `evaluate(dbl, 3, 0, lam)` with `lam=None`, float rows, 2 rows ($nv-1=5$), 6 unbalanced rows → exact `{}` (`sparsity-zero`); same `lam` on $C_3$ → `ValueError`/`TypeError` (README §1, §5) | [bug02.py](review2/bug02.py) → [bug02.log](review2/bug02.log) | docs mismatch (value for invalid input) | high |
| 3 | evaluate.py:387, 389 | word slots cast with `int()`: `word=[(0.7,0)]` → value of `[(0,0)]`; `[(1,1.9)]` → `[(1,1)]`; `{(0.5,0):1}` → `[(0,0)]`; no `ValueError` | [bug03.py](review2/bug03.py) → [bug03.log](review2/bug03.log) | docs mismatch (silent truncation) | high |
| 4 | evaluate.py:814 | boundary route tests the raw argument (`if word:`): `word={(0,0): 0}` (power 0, accepted by the bulk route, README §1) → `UnsupportedCase('boundary with a current word')` | [bug04.py](review2/bug04.py) → [bug04.log](review2/bug04.log) | docs mismatch | high |
| 5 | fast.py:638–654 (`_lam_rows`) | (a) dict with unbalanced root row: root dropped, value returned (htk/evaluate: `ValueError`); (b) float `0.1` → `Fraction(0.1)` = binary expansion, value $-23418718062326579/18014398509481984$ (exact $1/10$: $-13/10$; evaluate: `TypeError`); (c) `lam` at $H=0$ ignored (evaluate: `ValueError`) | [bug05.py](review2/bug05.py) → [bug05.log](review2/bug05.log) | docs mismatch | high |
| 6 | evaluate.py:1211, 1214, 1224 (snapshot) = 1244, 1247, 1257 (current) (`cost_estimate`: `n == 0` and `cutoffs` branches before `_check_tight`/connectivity; no `method`, `kappa`-at-$T=0$ check) | route predicted for inputs `evaluate` rejects: $n=0$ tested before tightness/connectivity (2-edge tree, disconnected graph with loops $=0$ → `single-edge`; evaluate: `ValueError`); `cutoffs` + `method="oracle"` → `fourier-boundary`; `kappa` at $T=0$ → `series-parallel`; `method="bogus"` → `series-parallel` | [bug06.py](review2/bug06.py) → [bug06.log](review2/bug06.log), current file: [bug06_current.log](review2/bug06_current.log) | docs mismatch (README §6.1 "route evaluate() takes") | high |
| 7 | t1mod.py:105–106, 231–232; fast.py:698–700 (no `try`) | $T=1$, non-SP, degenerate sources: all zero, one zero component, sources on one vertex or one vertex pair; $K=0$ (evaluate `{}`: `zero-polynomial`/`saved-source-polynomial`) → `ArithmeticError: A_0 not of full rank` / `calibration failed`. D2n4-1, -5, -12 $(1,1)$, D3n4-2 $(2,1)$; SP graphs fall back to `sp` (correct) | [bug07.py](review2/bug07.py) → [bug07.log](review2/bug07.log); sweep I: 11 cases | crash | high |
| 8 | t1mod.py:443 (`int((M // 2) ** 0.5)`), 629–630 (60-prime cap); fast.py:698–708 | $T=1$ modular route, non-SP, large rational sources: CRT modulus $>2^{1024}$ (≈41 primes of 25 bits) → `OverflowError` (float conversion); beyond 60 primes `ArithmeticError`; no fallback to the symbolic route 1.5, which is exact on the same input. Prism D2n4-1 $(1,1)$, $|a_v|\sim10^{40}$, $q_v$ distinct primes $\sim10^{12}$: `evaluate` and `route="symbolic"` agree, default → `OverflowError` after 17.5 s. Control: D3n4-2 $(2,1)$ with numerators $\le10^3$, denominators $\le10^3$: no failure ([bug08_with_control.log](review2/bug08_with_control.log)) | [bug08.py](review2/bug08.py) → [bug08.log](review2/bug08.log) | crash | high |
| 9 | fast.py:137–208 (`_laplace`/`_layers`/`_det`), called from 267 (`linear_minor`), 356, 389 (pair minors) | performance: cost of the Z[t] determinant depends on the vertex/edge labelling by $>10^2\times$, with no fallback before the guard. $T=1$ polarization (1.5): C0329 (D3n4-183, $(2,1)$, stored sources) atlas labelling 11.1 s / 302 MB (FAST.md 10.51 s), relabelling seed 2: 4.8 s, seed 5: killed at 150 s (stack: `_layers` in a pair minor, fast.py:389). $T=0$ periods: D3n4-67 $(3,0)$, same sources, graphs.json labelling 149.9 s / 1488 MB, relabelled 0.9 s / 263 MB, equal values (factor $+1$). Random D3n4 $(2,1)$ graph of sweep D: $>1.8$ GB in 16 s ([probe8.log](review2/probe8.log), stack `_layers` ← `linear_minor`) | [bug09.py](review2/bug09.py) (+ [bug09_case.py](review2/bug09_case.py), [bug09_case_t0.py](review2/bug09_case_t0.py)) → [bug09.log](review2/bug09.log) | performance | high (cost), medium (cause: matrix/row order from the labelling vs `_row_order`, `LAPLACE_MAX_MASKS`) |

## 2. Suspicions not reproduced as failures

| file:line | suspicion | status |
|---|---|---|
| t1mod.py:351–371, 513–514 | `_Lattice` enumerates the whole lower set as Python tuples before `len(lat) > max_support`; for $T=1$, $n=4$, $H\ge3$ ($N\ge17$) and $k\le1$ the set has $\sim10^6$ points | D3n4 lattice 177302: built and rejected in 0.2 s, 172 MB; no $H\ge3$ input run |
| t1mod.py:372 | `base = (b+1)**arange(m)` int64 overflows for $(b+1)^{m}>2^{63}$ ($b=4$, $m\ge28$: $T=1$, $n=4$, $H\ge6$) → key collisions | not reachable at tested sizes |
| fast.py:686–688 | `route="symbolic"` on an SP graph recurses with `route="periods"` (t1mod used) | undocumented parameter; sweep D compares t1mod with itself on SP graphs (sp and evaluate independent) |
| evaluate.py:918 | $T=1$, even $n\ge6$, non-SP, no exact value → `local-fourier-circuit` although README §3 states proof scope $n\le5$ | not run (cost) |

## 3. Checks that passed

[review2/sweep.py](review2/sweep.py), seed 20261215; logs below; combined [review2/sweep.log](review2/sweep.log). Total 591 PASS, 26 FAIL (all = findings 2–7).

| section | content | passed / run | log |
|---|---|---|---|
| A | random admissible graphs $D=2..4$, $n=1..4$, $T\in\{0,1\}$, rational sources $|p|\le9$, $q\le5$: `evaluate_fast` = `evaluate` (52); `evaluate_fast` covariance under random vertex relabelling, edge reversal set $R$, edge permutation: $K'=\mathrm{sgn}(\pi)^D\mathrm{sgn}(\sigma)^{D+1}(-1)^{D|R|}K$ (52) | 104/104 | sweep_A.log |
| B | sparsity zero: 3 random non-admissible multigraphs per $(D,n)$, $D=2..6$, $n=1..3$, $T=0..\min(D,2)$, words $\le2$: route `sparsity (Cor. 9.5)`, value 0, fast 0 (no word), brute-force sparsity false, `brute.density`$=0$ at rational $t$ (78 densities, $N\le13$); 3 admissible $D=5$ controls: pebble tight in evaluate and fast, density $\ne0$ | 138/138 | sweep_B.log |
| C | dipole source on edge $e_0$, words on $e_0$ or in its component (htk `_dipole_word` shortcut): `auto` = `series-parallel` = `periods` (SP), `auto` = `periods` (non-SP), $D=2..4$, $n\le4$ | 28/28 | sweep_C.log |
| D | $T=1$, $n\in\{2,4\}$, $D=2..4$, sources up to $10^6/10^3$: t1mod = symbolic (non-SP) = `sp` = `evaluate` (17 with evaluate, 11 large sources); D3n4 $(2,1)$ excluded after the first run (guard kill, finding 9, [sweep_D.log](review2/sweep_D.log)) | 19/19 | sweep_DJ.log |
| E | validation; controls (rejections that work) | 2/12 (10 failures: findings 2 (4), 3 (2), 4 (1), 5 (2), and `evaluate_fast(word={(0,0):0})` → `NotImplementedError` (fast.py:666, same class as 4)) | sweep_EFG.log |
| F | boundary, one edge, vertex 1 fixed at height $h$, vertex 0 on $[0,\infty)$, $\eta=\pm1$, $\kappa_0\in\mathbb Q$, both orientations: form value = $\cos(2\kappa h)e^{-\kappa^2t}$, $i\sin(2\kappa h)e^{-\kappa^2t}$ (signs per orientation), $|{\rm diff}|<10^{-160}$ | 23/23 | sweep_EFG.log |
| G | `cost_estimate` vs `evaluate` on 7 inputs (2 agree; 5 = finding 6) | 2/7 | sweep_EFG.log |
| H | atlas non-SP graphs, random sources ($|p|\le6$, $q\le3$), random vertex permutation, reversal set, edge permutation: fast covariance (33) and fast = `evaluate` (33); D2n3 $(2,0)$ 9, D2n4 $(2,0)$ 6 and $(1,1)$ 6, D3n3 $(3,0)$ 6, D3n4 $(3,0)$ 1, D4n3 $(4,0)$ 3, D5n3 $(5,0)$ 2; D3n4 $(2,1)$ excluded (finding 9); D3n4-85 $(3,0)$ skipped (`evaluate`: series only, 'complete polynomial exceeds max_terms') | 66/66 | sweep_H.log (earlier runs [1](review2/sweep_H_run1_guardkill.log), [2](review2/sweep_H_run2_guardkill.log): 62/62 each, then guard kill in fast) |
| I | degenerate sources (zero, one vertex, one pair, zero component, collinear components) on 17 atlas graphs (11 non-SP), $T\in\{0,1\}$: fast = `evaluate` | 113/124 (11 = finding 7) | sweep_I.log |
| J | Kirchhoff conservation $\sum_eB_{ev}K[w,(e,i)]=\lambda^i_vK[w]$, $|w|\le1$, 7 atlas graphs (`scalar-periods`, `saved-source-polynomial`, `zero-polynomial`, `series-parallel`) | 7/7 | sweep_DJ.log |
| K | db.json exact entries, $\kappa=0$: 48 with words ($D\le5$, $T\le1$) `evaluate` = stored; 41 without word, `evaluate` = `evaluate_fast` = stored (incl. D2n5) | 89/89 | sweep_K.log |
| probes | banana $(0,1)^N$, $H=0$, $T=1$, $N=3,5,7$: `evaluate` = fast `sp` = $\pi^{(N-1)/2}$, fast default equal for $N=3,5$ (finding 1 at $N=7$); C0329 atlas labelling and relabelling seed 2: fast = transformed stored value (2); D3n4-67 $(3,0)$ atlas = relabelled (1) | 11/11 | [probe5.log](review2/probe5.log), bug09.log |

Read (no finding beyond section 1; no separate check claimed): evaluate.py, fast.py, t1mod.py, foundations/checks/pebble.py, htk bulk_kernels.py, topological_polynomial.py, brute.py, parallel_paths.py, FAST.md, README.md, BOUNDARY.md.

Peak RSS: 2034 MB (guard kills of fast inside sweep H runs 1 and 2: D3n4-67 $(2,1)$, finding 9; D3n4-85 $(3,0)$, where `evaluate` itself returns only a series, 'complete polynomial exceeds max_terms', FAST.md §5 dense-block limit); 2003 MB (guard kill, first sweep D run, D3n4 $(2,1)$, finding 9); all other jobs $\le$ 1596 MB (sweep H, final run).

## 4. Replay

```
cd REPO/subject/evaluator/review2
export PATH=/Users/libotao/MinerU/.venv/bin:$PATH PYTHONPATH=$HOME/Library/Python/3.13/lib/python/site-packages:REPO/code PYTHONDONTWRITEBYTECODE=1
g() { python3 ../../atlas/guard.py --rss 2000 --wall 1200 -- python3 -u "$@"; }
for b in bug01 bug02 bug03 bug04 bug05 bug06 bug07 bug08; do g $b.py > $b.log 2>&1; done
python3 -u bug09.py > bug09.log 2>&1          # guards each case itself (1800 MB; 150 s / 400 s)
for s in A B C; do g sweep.py $s > sweep_$s.log 2>&1; done
g sweep.py D J > sweep_DJ.log 2>&1;  g sweep.py E F G > sweep_EFG.log 2>&1;  g sweep.py H > sweep_H.log 2>&1
g sweep.py I > sweep_I.log 2>&1;  g sweep.py K > sweep_K.log 2>&1;  g probe5.py > probe5.log 2>&1
cat sweep_A.log sweep_B.log sweep_C.log sweep_DJ.log sweep_EFG.log sweep_H.log sweep_I.log sweep_K.log > sweep.log
```

## 5. Fixes (2026-12-14)

Files: evaluate.py (md5 `b6bc237049cf0bd243c42706e55cf946`; before `55d7c452…`), ../fast/fast.py (`76dd7f70d40bad8539de99da754f2c1b`; before `685a22ae…`), ../fast/t1mod.py (`14b24be08a9f129e7b5f325feda22997`; before `88411a7a…`), tests.py (group `review2`, 15 tests). Logs: [tests_review2.log](tests_review2.log), review2/bugNN_after.log, [review2/bug09_table_after.log](review2/bug09_table_after.log), review2/sweep_*_after.log, [../fast/bench_fast_review2.log](../fast/bench_fast_review2.log), [../fast/bench_n5_review2.log](../fast/bench_n5_review2.log).

| # | change | file:line | test (`tests.py --groups review2`) | after |
|---|---|---|---|---|
| 1 | SP periods-first catches `(ArithmeticError, NotImplementedError, DeterminantBudget)` → `sp`; `t1mod` $n\notin\{2,4\}$: `NotImplementedError`; non-SP $T=1$, $n\notin$ `T1_LOOPS` $=(2,4)$: `NotImplementedError` | fast.py:47, 888–893, 901–902; t1mod.py:200 | `#1 fast SP graph T=1 n=6`; `#1 fast non-SP T=1 n=6` | bug01_after: $\pi^3$ $=$ `sp` $=$ evaluate |
| 2 | `check_bulk_inputs` (htk `source_vectors`, word) in `_bulk_checks`, before `_check_tight`, `_sparsity_zero` | evaluate.py:423–432, 991–1011, 1042–1050 | `#2 invalid sources on a non-admissible graph` | bug02_after: class $=$ $C_3$ control (4) |
| 3 | `_slot_index`: index integral (`Fraction(x).denominator == 1`, not `bool`), else `ValueError` | evaluate.py:378–386, 389–410 | `#3 non-integer word slots` | bug03_after: `ValueError` (3) |
| 4 | boundary route tests `_word_slots(word)` (power-0 entries dropped); fast: word through `check_bulk_inputs` | evaluate.py:858; fast.py:870–872 | `#4 word {(0,0): 0}` | bug04_after: value $=$ value without word |
| 5 | `fast._lam_rows` $=$ `check_bulk_inputs(G, H, 0, lam)[0]` | fast.py:851–853 | `#5 fast source validation` | bug05_after: class $=$ evaluate (3); $1/10$: $-13/10$ |
| 6 | `cost_estimate`: `_common_args`, `_boundary_spec`, `_defect_spec`, `_bulk_checks`, `_check_tight`, `_sparsity_zero`, `_check_bulk` before the $n=0$ route; oracle at $T\ge2$, $\kappa\ne0$: `UnsupportedCase` | evaluate.py:535, 851, 978–1011, 1284–1345 | `#6 cost_estimate vs evaluate` (13 rejected, 2 routes) | bug06_after: `ValueError` $=$ evaluate (5) |
| 7 | t1mod `ArithmeticError` → polarization 1.5 (`LAST["t1mod_error"]`); re-raised in SP periods-first (→ `sp`) | fast.py:903–914 | `#7 T=1 non-SP degenerate sources` | bug07_after: `{}` $=$ evaluate (7) |
| 8 | `_ratrec` bound `isqrt(M // 2)`; beyond 60 primes `ArithmeticError` → 1.5 (fix 7) | t1mod.py:20, 443; fast.py:908 | `#8 T=1 large rational sources`; `#8 t1mod._ratrec exact Wang bound` | bug08_after: fast $=$ evaluate $=$ symbolic, 29 s |
| 9 | basis $(\text{tree},\text{cycle order})$ of $\mathfrak L$: est $=$ COST.md 1(iv) on the support pattern ($\sum_{\rm blocks}\sum_jw_j\,|\mathrm{supp\,row}_{j+1}|\,\mathfrak M_j$; Bareiss bound if $w_j>3000$); default basis if est $\le10^6$, else argmin over default $+24$ random (Kruskal tree, cycle order, row 0 negated if ${\rm sgn}=-1$); $P/{\rm den}$ basis-independent. Budgets: Laplace $>1.6\cdot10^7$ terms in two layers, Bareiss RSS $>1500$ MB after $\ge300$ MB growth → other route; both, or block product $\min(\prod\#,\mathfrak M_j)>1.6\cdot10^7$ → `DeterminantBudget`. U-division, polarization: exact `/` (FLINT `DomainError`) | fast.py:144–160, 166–191, 222–261, 279–311, 394–509, 530–571, 583–587, 618–623 | `#9 D3n4-67 (3,0)` (6 labellings); `#9 C0329` (4); `#9 linear minor P/den independent of the cycle basis`; `#9 determinant budget`; `#9 D2n6-335 (2,0) n=6` | table below |

Choices where README/FAST.md and the reviewer differ: (3) integral rationals (`Fraction(1)`, `1.0`) accepted as indices, as for powers (README §1); (2), (5) float data → `TypeError` (README §5; sweep E expectation `ValueError` widened to `(ValueError, TypeError)` = its $C_3$ control); (1) $T=1$, $n\ge6$ non-SP: `NotImplementedError` (FAST.md §5 "not implemented"); (6) `cost_estimate` validates `lam` (README §6.1: arguments of `evaluate`).

Finding 9, each case one guarded process (1800 MB, 150 s), [bug09_after.py](review2/bug09_after.py) → [bug09_table_after.log](review2/bug09_table_after.log); est: default basis (= basis before the fix) / chosen; value $=\varepsilon\,\times$ reference (C0329: values_computed.json; D3n4-67: bug09.log $=$ evaluate, sweep_H.log):

| case | labelling | before (bug09.log) | est default / chosen | time | peak RSS | value |
|---|---|---|---|---|---|---|
| C0329 $(2,1)$ | atlas | 11.1 s, 302 MB | $4.3\cdot10^7$ / $4.9\cdot10^5$ | 4.0 s | 326 MB | equal |
| | seed 1 | — | $8.5\cdot10^9$ / $6.7\cdot10^6$ | 5.2 s | 313 MB | equal |
| | seed 2 | 4.8 s, 305 MB | $1.7\cdot10^8$ / $3.7\cdot10^6$ | 4.5 s | 325 MB | equal |
| | seed 3 | — | $9.6\cdot10^{13}$ / $8.0\cdot10^6$ | 4.7 s | 329 MB | equal |
| | seed 4 | — | $3.2\cdot10^{10}$ / $4.2\cdot10^6$ | 4.7 s | 299 MB | equal |
| | seed 5 | killed, 150 s | $2.8\cdot10^9$ / $3.6\cdot10^6$ | 4.4 s | 328 MB | equal |
| | seed 6 | — | $8.0\cdot10^8$ / $6.9\cdot10^6$ | 4.8 s | 323 MB | equal |
| | seed 7 | — | $1.4\cdot10^9$ / $4.3\cdot10^6$ | 4.8 s | 340 MB | equal |
| D3n4-67 $(3,0)$ | graphs.json | 149.9 s, 1488 MB | $1.4\cdot10^{13}$ / $8.6\cdot10^4$ | 0.3 s | 173 MB | equal |
| | reviewer's (R) | 0.9 s, 263 MB | $2.6\cdot10^7$ / $8.6\cdot10^4$ | 0.3 s | 171 MB | equal |
| | seeds 1–7 | — | $1.1\cdot10^7$–$1.4\cdot10^{13}$ / $8.2\cdot10^4$–$1.5\cdot10^7$ | 0.3–0.4 s | 171–175 MB | equal (7) |

Seeds: random vertex permutation, reversal set, edge permutation (`random.Random(seed)`); bug09.py seeds 2, 5 are C0329 seeds of bug09_case.py (vertex and edge permutation only): 4.5 s / 304 MB, 4.3 s / 329 MB ([bug09_after.log](review2/bug09_after.log)).

Values of valid inputs: bench_fast.py 1039/1039 equal, route per entry identical, $\Sigma$ fast 201.3 s (before 564.6 s), peak 1097 MB; n = 5 stored 99/99, route per entry identical, periods $\Sigma$ 111.0 s (before 170.4 s).

Tests ([tests_review2.log](tests_review2.log), 5 sequential guarded jobs, 2000 MB / 1200 s): closed, atlas, t1 92/92 (1357 MB); kappa, t2, defects, series, errors 60/60 (1399 MB); review, c1 189/189 (1159 MB); cost 15/15 (869 MB); review2 15/15 (772 MB); 371/371. Closed, atlas, t1 with the pre-fix evaluate.py (scratch copy, same day): 92/92, 1337 MB; rerun after the fixes: 1204 MB.

Sweep after (review2/sweep_*_after.log): A 104, B 138, C 28, D 19, J 7, E 11, F 23, G 7, H 66, I 124, K 89: 616 PASS, 0 FAIL (before 591 PASS, 26 FAIL; E check 'word (0.7, 0) silently evaluated' is emitted only on failure: 12 → 11 E lines). Excluded finding-9 cases, sweep.py sections added: D9 $=$ D $(3,4,\text{small})$: 2/2 (non-SP 2.7 s); H9 $=$ H with $T=1$ for D3n4 (configuration of runs 1, 2): 68/68, D3n4-67 $(2,1)$ fast 2.8 s $=$ evaluate, peak 1104 MB.

Replay (from `review2/`, environment of §4):
```
for b in bug01 bug02 bug03 bug04 bug05 bug06 bug07 bug08; do g $b.py > ${b}_after.log 2>&1; done
python3 -u bug09.py > bug09_after.log 2>&1;  python3 -u bug09_after.py > bug09_table_after.log 2>&1
for s in A B C "D J" "E F G" H I K D9 H9; do g sweep.py ${=s} > sweep_${s// /}_after.log 2>&1; done      # zsh
cd ..; for G in closed,atlas,t1 kappa,t2,defects,series,errors review,c1 cost review2; do g tests.py --groups $G; done
cd ../fast; python3 ../atlas/guard.py --rss 1800 --wall 1500 -- python3 -u bench_fast.py --log bench_fast_review2.log
```
