# Review of `evaluate()` (2026-12-14)

Object: [evaluate.py](evaluate.py), [README.md](README.md), [tests.py](tests.py), [tests.log](tests.log) at git `8e7677d`. Changes: this directory only (`code/htk` unchanged). Every run: `python3 ../atlas/guard.py --rss 2000 --wall 1200 -- python3 ...`.

Evidence: [tests_review.log](tests_review.log) (full suite, 3 jobs), [review_scan.py](review_scan.py) → [review_scan.log](review_scan.log) ([review_scan_before.jsonl](review_scan_before.jsonl): pre-review evaluator; [review_scan.jsonl](review_scan.jsonl): this evaluator).

## 1. Findings

| # | bug | input | fix | test (`tests.py`) |
|---|---|---|---|---|
| 1 | `auto` returns no exact value (`holomorphic-cube-series`, reason `complete polynomial exceeds max_terms`) where `values_computed.json` holds one | 215 of 1039 entries with $n\le4$ (after: 0, §3): D3n4 $(3,0)$ 23, D3n4 $(2,1)$ 7, D4n3 $(4,0)$ 1, D5n3 $(5,0)$ 56, D6n3 $(6,0)$ 128; e.g. C0174 D3n4-2, C0432 D5n3-11 | `LaplaceBulkPolynomial` (determinants of size $\le8$ by Laplace expansion, the recipe with which `values_computed.json` was built) in attempt 1; escalation attempts 2–3 with `ESCALATION_OPTIONS` $=(10^7,4\cdot10^7,10^6)$, Bareiss then Laplace (README §3) | `review values_computed C0174`, `C0432`, `C0697`; `review Laplace determinant wrapper = htk Bareiss polynomial` |
| 2 | memory: default `auto` above 1.5 GB at $n\le4$ | D6n3-44, -69, -80 $(6,0)$: Bareiss `BulkPolynomial` 1.8–1.9 GB before the budget failure; D6n3-240, -242 $(6,0)$: `sp_reduce` 1.7–1.8 GB (atlas: 2957 MB); D6n3-155, -161, -218: `sp_reduce` 1.3–1.46 GB; `oracle` $n=3$: 1.7 GB (bench) | Laplace attempt (D6n3-44: 371 MB); every exact attempt, `series-parallel` and `oracle` in a forked child killed above `rss_limit` (default 1500 MB) / `wall_limit`; killed `auto` on a series-parallel graph → `route="periods"` (C0895 D6n3-242: 274 MB); no attempt left: series (`auto`) or `UnsupportedCase` (`exact`, `periods`, `series-parallel`, `oracle`) naming the limit | `review values_computed C0895`; `review clean refusal` |
| 3 | $n=0$ normalization: `evaluate` returned $\prod y$ ($\Omega_{\rm tree}=1$, as `brute.density`, `evaluate_bulk`); README §2 reversal and relabelling rules fail at odd $D$: $K((1,0))=K((0,1))$ at empty word | `evaluate([(1,0)], 1, 0, [[2]])` $=1$, rule: $-1$ | $K_{\rm tree}=\chi^{H+T}\prod y$, $\chi=\operatorname{sgn}\det B^{\mathsf T}$ (§2), every `method` | `review tree n=0` (8), `review covariance single edge` (5) |
| 4 | word powers not validated: negative and zero powers dropped, fractional powers truncated | `word={(0,0): -1}` → bare kernel; `word={(0,0): 1.5}` → power 1 | `ValueError` unless power $\in\mathbb Z_{\ge0}$ | `review reject negative/fractional word power`, `review word power 0` |
| 5 | `cutoffs` silently override `method` | `cutoffs=(2,14), method="oracle"` or `"series-parallel"` → `fourier-boundary` | `ValueError` unless `method` $\in\{$`auto`,`boundary`$\}$ | `review reject cutoffs with method=...` (2) |
| 6 | `polynomial_budget` truncated | `polynomial_budget=1.5` → 1 | `ValueError` | `review reject polynomial_budget 1.5` |
| 7 | `method="oracle"` on a single edge: `UnsupportedCase` from a numpy `einsum` error | `evaluate([(0,1)], 1, 0, [[2]], method="oracle")` | $n=0$ handled before every method | `review tree n=0` |
| 8 | README §2 sign table: reversal omits the word sign | word slot on a reversed edge: $y_e\to-y_e$ | table: $(-1)^{Dk}$ and $(-1)$ per word slot on a reversed edge (CONVENTIONS §2.2, $z_e\to-z_e$) | `review covariance` (16 cases, random $\pi$, $\sigma$, $R$, words) |
| 9 | `tests.py` `report` stores non-bool `ok` (a value dict); summary `sum` fails | any test returning `value and ...` | `bool(ok)` | whole suite |

Test changes forced by finding 1: atlas V0444 (D3n5-220, `NO_EXACT`) and `method='exact'` on V0603 run with `escalate=False` (with escalation: V0444 attempts 2, 3 stopped at `rss_limit`, 204 s; V0603 3 attempts, 311 s; README §5).

## 2. $n=0$ convention

$$
K_\Gamma=\sigma_T^{\,H+T}K_\Gamma[C_T]\ \ (\text{CONVENTIONS §2.1}),\qquad \sigma_T=\varepsilon_T\det B_T ,
$$

$$
n=0:\ T=I,\ \varepsilon_T=1,\ C_T=\varnothing,\ \Omega_\Gamma[C_T]=1\ \Rightarrow\ K_{\rm tree}[w]=(\det B)^{H+T}\prod_{(e,i)\in w}y^i_e,\qquad \det B=\det\tbinom{B^{\mathsf T}}{C}\Big|_{C=\varnothing}=:\chi .
$$

Single edge, $nv=2$, root $1$: $\chi=B_{e0}=\delta_{0,e(0)}-\delta_{0,e(1)}$, $\chi((0,1))=1$, $\chi((1,0))=-1$; $y_{(1,0)}=-\lambda_0=-y_{(0,1)}$.

$$
K((1,0))[w]=(-1)^{D}(-1)^{|w|}\prod y_{(0,1)}=(-1)^{D\cdot1}(-1)^{\#w\ \text{on}\ R}K((0,1))[w]\quad(\text{reversal rule}),
$$

$$
\pi=(0\,1):\ (0,1)\mapsto(1,0),\ \lambda'_0=\lambda_1=-\lambda_0,\ y'=y\ \Rightarrow\ K'=(-1)^DK=\operatorname{sgn}(\pi)^DK\quad(\text{relabelling rule}).
$$

$\Omega_{\rm tree}=1$ gives $K'=K$ in both: violates both rules for odd $D$. $\chi^D$ = `htk.kernel_exact` reduced route; s02 Definition `def:cycles` ($\det\binom{B^{\mathsf T}}{C}>0$) has no admissible $C$ when $\chi=-1$, its extension by the cycle-basis rule is $\chi^D$; with it the factor $(\chi_A\chi_{G/A})^D$ leaves $s_A$ of BV Theorem A ([BV.md](../foundations/bv/BV.md) §3 item 6). Implementation: `tree_sign(G, D)`, `evidence["tree_sign"]`. `htk.brute.density`, `evaluate_bulk`, the `kernel_exact` self-check (`density mismatch 1 vs -1`) are unchanged (htk not edited).

## 3. Scan of `values_computed.json`, $n\le4$

`review_scan.py`, default arguments, one forked process per entry, entry killed above 1700 MB (before) / 1900 MB (after). Classes with every entry exact $=$ stored before and after omitted (17 classes, 474 entries).

| $D$ | $n$ | $T$ | entries | before: exact $=$ / series / killed | after: exact $=$ / exact $\ne$ / series / killed |
|---|---|---|---|---|---|
| 3 | 4 | 0 | 90 | 67 / 23 / 0 | 90 / 0 / 0 / 0 |
| 3 | 4 | 1 | 75 | 68 / 7 / 0 | 75 / 0 / 0 / 0 |
| 4 | 3 | 0 | 42 | 41 / 1 / 0 | 42 / 0 / 0 / 0 |
| 5 | 3 | 0 | 116 | 60 / 56 / 0 | 116 / 0 / 0 / 0 |
| 6 | 3 | 0 | 242 | 109 / 128 / 5 | 242 / 0 / 0 / 0 |

$$
\text{before: }819+215+5=1039,\qquad \text{after: }1039\ \text{exact}=\text{stored},\ 0\ \text{exact}\ne\text{stored}.
$$

After, attempt reached: zero route 421; attempt 1 588 (C0893, C0895 after `sp_reduce` stopped at `rss_limit`: `route="periods"`); attempt 2 30. Wall sum 1520 s → 3964 s; max 362 s (C0266 D3n4-26, attempt 2); peak $>1000$ MB: D6n3-240, -242, -218, -155, -161, D3n4-12 (1562–1214 MB, entry tree). Per-class cost: README §6. The scan of the 1039 entries ran before the last change to `_run_guarded` (result file unlinked at creation; RSS sampled every 0.05 s above `rss_limit`/2); `tests_review.log` and V0598 ran with the final code.

## 4. Residual issues

| # | issue | input |
|---|---|---|
| 1 | `code/htk` unchanged: $\Omega_{\rm tree}=1$ in `brute.density`, `evaluate_bulk`; `kernel_exact` self-check `density mismatch 1 vs -1` | edge $(1,0)$, odd $D$ |
| 2 | no exact value with default arguments: budget exceeded in attempts 1–3 | V0603 D3n4-50, V0659 D2n6-380, V0451 D3n5-5633 |
| 3 | no exact value with default arguments: attempts 2, 3 stopped at `rss_limit` 1500 MB (exact value may exist above) | V0444 D3n5-220, V0319 D3n5-4892, V0598 D3n4-215 |
| 4 | missing period in htk tables: `Z5 at q=7 not tabulated` | V0212 D2n5-13, V0101 D2n5-6 |
| 5 | failed escalation costs time before the series: up to 390 s (V0659; V0598 383 s); `escalate=False`: attempt 1 only | rows 2, 3 |
| 6 | `rss_limit` counts the child tree only: evaluating process adds 100–300 MB; sampled overshoot: 14–63 MB at 2.5 GB/s allocation (synthetic, limits 600–1000 MB), 119 MB on V0598 attempt 2 (1619 MB; 268 MB with the former 0.2 s period) | — |
| 7 | in process (not guarded): series fallback (`HolomorphicCubes`, `ExactLocalFourierKernel`, enclosures), `_is_sp`, zero routes, `method="series"`, `"boundary"` | — |
| 8 | POSIX only: `os.fork`, `os.killpg`, `ps` | — |
| 9 | [bench.log](bench.log), README §6 first table, [tests.log](tests.log): pre-review evaluator | — |
