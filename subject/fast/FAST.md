# FAST — exact K_Γ(λ;0), word = ∅

`evaluate_fast(edges, H, T, lam, word=None) -> {canonical label: Fraction}` (fast.py); labels = subject/evaluator canonical_label.

## 1. Routes

### 1.1 zero
T ≥ 2 ⇒ K = 0;  T = 1, n odd ⇒ K = 0;
D = H+T ≥ 2, (D−1)Γ not (D, D+1)-tight (pebble game) ⇒ K = 0   (Cor. 9.5).

### 1.2 sp  (Γ series-parallel, T = 0, H < 6)
K = htk.spred tight plan (products of Beta functions, Thm 8.6, Cor. 8.8), `integrate(check=0)`.

### 1.3 numerator, T = 0
b_e = (C_e, y_e)  (y = integer tree flow of scale·λ),   A = [C_e ⊗ b_e]_e,   Z(t) = [e_r ⊗ X(t)_{:,s}]_{(r,s)≠(n−1,n−1)},  X(t) = Σ_e t_e b_e C_eᵀ
A = [A_P | A_R] (rref pivots P),   L(t) = Z_R(t) − Z_P(t) A_P⁻¹ A_R ∈ Z[t]^{(n²−1)×(n²−1)} (linear forms, integer after row scaling den)
P⁽⁰⁾(t) = σ det(A_P) det L(t) / (den · scale^{Hn}),   q₀ = n + H
det L = sgn(π) Π_blocks det L_B   (perfect matching + strongly connected components)
det L_B = M_m(full),   M_k(S) = Σ_{j∈S} (−1)^{#{i∈S: i>j}} L_{r_k j} M_{k−1}(S∖j),   M_0(∅) = 1
  rows r_1, r_2, … greedy: r_k = argmin |∪_{i≤k} supp L_{r_i}|;   widest layer > 3000 masks ⇒ fraction-free Bareiss (exact divisions)
k = max{k : U^k | P⁽⁰⁾},   P = P⁽⁰⁾/U^k,   q = q₀ − k.
basis (spanning tree, cycle order; P⁽⁰⁾ independent of it): default (G.spanning_tree, G.cycle_matrix) if est ≤ BASIS_CHEAP = 10⁶, else argmin est over default + 24 random bases (Kruskal tree of a random edge order, random cycle order, row 0 negated if sgn = −1; seed 20261214); LAST["basis"]
est (fast._det_estimate) = COST.md 1(iv) on the support pattern of L: Σ_blocks Σ_j w_j |supp row_{j+1}| 𝔐_j (w_j = live column masks after j rows), Bareiss bound if w_j > 3000
budgets: Laplace layers > DET_MAX_TERMS = 1.6·10⁷ terms, or Bareiss RSS > 1500 MB after ≥ 300 MB growth ⇒ other route; both ⇒ DeterminantBudget; product of block determinants with min(Π #terms, 𝔐_j) > DET_MAX_TERMS ⇒ DeterminantBudget

### 1.4 numerator, T = 1, modular (t1mod.py)
H' = H+1, extra component ξ_e ~ N(0, 1/(2t_e)):
det[A(ξ); Z(t;ξ)] = det(A_P) det[L0(t) | Σ_e ξ_e Y_e(t)]
E_ξ det[L0 | y_1..y_n] = vol(L0 ∧ Σ_pairings ± ω^{ab} ∧ ω^{cd}),   ω^{ab} = Σ_e Y_ea ∧ Y_eb /(2t_e)   (polynomial: t-free parts of Y_ea, Y_eb parallel)
vol(L0 ∧ V) = det(G)⁻¹ det(K V),   G L0 = [I; 0],   K = last n rows of G
P⁽⁰⁾ = (−1)^{Hn²} σ det(A_P) E_ξ det[…] / scale^{Hn},   σ = ±1 fixed at one exact point (Fraction det)
k: largest power of U(a+zb) dividing P⁽⁰⁾(a+zb) on a random line (mod p)
P = P⁽⁰⁾/U^k on the lattice {a : a_e ≤ n−k per chain, |a| = nq − N} (dehomogenized at an edge of a shortest chain), tensor Newton, mod p ≈ 2^25
exactness: coefficients outside the lattice support vanish; 3 random points; CRT + rational reconstruction until two consecutive reconstructions agree, then verified on one further prime; k decreased if inconsistent
support > 5·10⁴ ⇒ 1.5;   ArithmeticError (A_0 rank, calibration, CRT beyond 60 primes) ⇒ 1.5 (LAST["t1mod_error"]).

### 1.5 numerator, T = 1, symbolic polarization
P_v = linear-minor numerator with extra source column v (incidence rows B_e):
n = 2:  P⁽⁰⁾ = Σ_e P_{B_e}/(2t_e)
n = 4:  P⁽⁰⁾ = Σ_e 3P_{B_e}/(4t_e²) + Σ_{e<f} (P_{B_e+B_f} + P_{B_e−B_f} − 2P_{B_e} − 2P_{B_f})/(8 t_e t_f)
× (−1)^{Hn²},   q₀ = n + H + 1/2,   then maximal U-division as 1.3;   basis of 1.3 scored on P_{B_e}, first min(N, 3) edges.

### 1.6 chain collapse
chains c (maximal series paths),  core = Γ/{chains},  s_c = Σ_{e∈c} t_e
∫_{Δ_c} Π_{e∈c} t_e^{a_e} = Π a_e! /(α_c − 1)! · s_c^{α_c−1},   α_c = Σ_{e∈c} (a_e + 1)
c_α = Σ_{a ↦ α} coeff_a Π_e a_e! / Π_c (α_c − 1)!.

### 1.7 periods
K = Σ_α c_α I_core(α; q)
I_core: read-only tables of code/htk/_bulk_period_worker.py `evaluate`, executed in process (no subprocess), memo per (core, q, α)
convergence test of the worker  Σ_{e∈S} α_e > q h(S) ∀ S ≠ ∅, proper;  Σ α_e = q h(Γ)  ⇔  den(q)·(M_S α) > num(q)·h  (one integer matrix product M_S α).

### 1.8 dispatch
zero → (SP and T = 0 and H < 6 ⇒ 1.2) → (T = 1 ⇒ 1.4, else 1.5) or (T = 0 ⇒ 1.3) → 1.6 → 1.7;
SP with T = 1 or H ≥ 6 ⇒ 1.3/1.4/1.5 first, 1.2 on ArithmeticError (period missing, t1mod), NotImplementedError (T = 1, n ∉ {2, 4}), DeterminantBudget;
non-SP, T = 1, n ∉ {2, 4} ⇒ NotImplementedError;   inputs (lam, word) ⇒ subject/evaluator check_bulk_inputs (exceptions of evaluate), power-0 word entries dropped.
RSS > 1100 MB before an entry ⇒ period caches released.

## 2. Exactness
| step | arithmetic | check |
|---|---|---|
| det L (1.3, 1.5) | FLINT fmpz_mpoly over Z[t]; Laplace: no division; Bareiss: `/` (raises unless exact) | — |
| polarization (1.5) | exact division `/` by t_e, t_e t_f | DomainError ⇒ ArithmeticError |
| U-division | exact division `/` by U | stop at first DomainError (U ∤ P) |
| t1mod (1.4) | Z/p, p < 2^25, int64; rational reconstruction bound isqrt(M/2) | 1.4 exactness line |
| collapse, periods | Fraction; tables exact | worker convergence test, integer form |
| sp (1.2) | spred exact plan, check=0 (old: check=2 self-check) | equality on all SP entries of §3 |
| memory release (1.8) | cache drop only | — |

## 3. Results n ≤ 4 (1039 C-entries of subject/atlas/values_computed.json with a review_scan row)
measurement: `python3 subject/atlas/guard.py --rss 1800 --wall 1200 -- python3 -u subject/fast/bench_fast.py`, one process, entries in vid order;
fast = time.perf_counter around each evaluate_fast call; setup = perf_counter from process start to after `fast._worker()`;
old = 'wall' of subject/evaluator/review_scan.jsonl (old evaluator, one guarded child process per entry); equality = canonical labels, exact Fractions (bench_fast.log).

| quantity | value |
|---|---|
| equal | 1039/1039 |
| Σ old wall | 3789.24 s |
| Σ fast (per entry) | 564.57 s |
| setup | 0.26 s |
| process total | 564.95 s |
| old/fast without setup | 6.7 |
| old/fast with setup | 6.7 |
| peak RSS (guard) | 1493 MB |
| target 1000× ⇔ total ≤ 3.79 s | not reached |

(earlier run, LAPLACE_MAX_MASKS = 1200, otherwise same code: Σ fast 555.40 s, 1039/1039.)

replay (lead, same command, log [bench_fast_replay.log](bench_fast_replay.log)): equal 1039/1039, route per entry identical, Σ fast 573.33 s, setup 0.48 s, process total 573.93 s, old/fast 6.6, peak RSS 1334 MB.

after the REVIEW2.md fixes (basis choice 1.3, exact `/`; same command, log [bench_fast_review2.log](bench_fast_review2.log)): equal 1039/1039, route per entry identical, Σ fast 201.34 s, setup 0.30 s, process total 201.76 s, old/fast 18.8, peak RSS 1097 MB; per entry ≤ +0.12 s (C0010), C0330 32.03 → 3.24 s.

by route of fast.LAST:

| route | entries | old s | fast s | old/fast |
|---|---|---|---|---|
| periods (Z[t] determinant) | 362 | 2860.37 | 505.97 | 5.7 |
| periods-t1mod | 86 | 898.77 | 48.20 | 18.6 |
| sp | 170 | 29.67 | 10.36 | 2.9 |
| zero | 421 | 0.43 | 0.04 | 11.9 |

by class (old-method = review_scan 'method', core = series/parallel-reduced core):

| T n H old-method core | entries | equal | old s | fast s | old/fast |
|---|---|---|---|---|---|
| 1 4 2 scalar-periods K4 | 8 | 8 | 1705.98 | 69.939 | 24.4 |
| 0 3 6 scalar-periods K4 | 131 | 131 | 714.68 | 279.015 | 2.6 |
| 0 4 3 scalar-periods K4 | 21 | 21 | 466.73 | 51.293 | 9.1 |
| 1 4 2 series-parallel SP | 66 | 66 | 274.04 | 34.315 | 8.0 |
| 0 4 3 scalar-periods prism | 3 | 3 | 176.49 | 8.254 | 21.4 |
| 0 3 6 series-parallel SP | 109 | 109 | 140.82 | 55.534 | 2.5 |
| 0 3 6 scalar-periods SP | 2 | 2 | 95.17 | 1.890 | 50.4 |
| 0 3 5 scalar-periods K4 | 56 | 56 | 93.79 | 28.653 | 3.3 |
| 1 4 2 scalar-periods prism | 1 | 1 | 31.82 | 7.797 | 4.1 |
| 0 4 2 scalar-periods K33 | 1 | 1 | 27.13 | 1.468 | 18.5 |
| 0 3 5 series-parallel SP | 60 | 60 | 15.13 | 4.882 | 3.1 |
| 0 4 3 series-parallel SP | 66 | 66 | 10.94 | 4.656 | 2.3 |
| 0 3 4 scalar-periods K4 | 20 | 20 | 8.49 | 2.602 | 3.3 |
| 1 4 1 scalar-periods K4 | 4 | 4 | 5.71 | 4.432 | 1.3 |
| 1 4 1 scalar-periods W4 | 2 | 2 | 4.94 | 3.030 | 1.6 |
| 0 4 2 scalar-periods W4 | 2 | 2 | 4.82 | 0.456 | 10.6 |
| 0 4 2 scalar-periods K4 | 4 | 4 | 3.50 | 0.439 | 8.0 |
| 0 3 4 series-parallel SP | 22 | 22 | 2.59 | 0.736 | 3.5 |
| 0 4 2 scalar-periods prism | 1 | 1 | 1.85 | 0.904 | 2.0 |
| 1 4 1 series-parallel SP | 5 | 5 | 1.53 | 0.357 | 4.3 |
| 0 3 3 scalar-periods K4 | 6 | 6 | 1.36 | 0.128 | 10.6 |
| 0 3 3 series-parallel SP | 10 | 10 | 0.55 | 0.050 | 11.0 |
| 0 4 2 series-parallel SP | 5 | 5 | 0.23 | 0.019 | 11.8 |
| 1 3 4 local-vanishing SP | 60 | 60 | 0.15 | 0.004 | 37.0 |
| 0 3 2 scalar-periods K4 | 1 | 1 | 0.13 | 0.009 | 15.3 |
| 1 3 5 local-vanishing SP | 111 | 111 | 0.10 | 0.010 | 9.6 |
| 1 2 2 series-parallel SP | 2 | 2 | 0.09 | 0.006 | 14.7 |
| 0 2 3 series-parallel SP | 2 | 2 | 0.08 | 0.004 | 19.5 |
| 1 3 4 local-vanishing K4 | 56 | 56 | 0.07 | 0.004 | 18.3 |
| 0 3 2 series-parallel SP | 2 | 2 | 0.06 | 0.004 | 16.1 |
| 1 3 3 local-vanishing K4 | 20 | 20 | 0.05 | 0.001 | 57.8 |
| 0 2 2 series-parallel SP | 1 | 1 | 0.04 | 0.001 | 36.8 |
| 1 3 5 local-vanishing K4 | 131 | 131 | 0.04 | 0.013 | 3.2 |
| 1 2 1 series-parallel SP | 1 | 1 | 0.03 | 0.008 | 3.9 |
| 1 4 1 saved-source-polynomial K33 | 1 | 1 | 0.03 | 1.822 | 0.0 |
| 0 1 3 series-parallel SP | 1 | 1 | 0.03 | 0.001 | 27.1 |
| 0 1 2 series-parallel SP | 1 | 1 | 0.02 | 0.007 | 2.8 |
| 1 4 1 saved-source-polynomial prism | 1 | 1 | 0.01 | 1.821 | 0.0 |
| 1 3 2 local-vanishing K4 | 6 | 6 | 0.01 | 0.000 | 62.8 |
| 1 3 3 local-vanishing SP | 22 | 22 | 0.01 | 0.001 | 11.6 |
| 1 1 1 local-vanishing SP | 1 | 1 | 0.00 | 0.000 | 0.0 |
| 1 3 1 local-vanishing K4 | 1 | 1 | 0.00 | 0.000 | 0.0 |
| 1 3 1 local-vanishing SP | 2 | 2 | 0.00 | 0.000 | 0.0 |
| 1 1 2 local-vanishing SP | 1 | 1 | 0.00 | 0.000 | 0.0 |
| 1 3 2 local-vanishing SP | 10 | 10 | 0.00 | 0.000 | 0.0 |

T = 1, n = 4, H = 2, K4 (8 entries), per entry (bench_fast.log):

| vid | k | route | fast s | old s | old/fast |
|---|---|---|---|---|---|
| C0264 | 2 | t1mod | 0.59 | 157.03 | 266 |
| C0273 | 2 | t1mod | 0.62 | 116.29 | 186 |
| C0281 | 2 | t1mod | 0.58 | 157.26 | 270 |
| C0284 | 2 | t1mod | 0.62 | 181.81 | 295 |
| C0266 | 1 | polarization (lattice 165450 > 5·10⁴) | 10.21 | 362.04 | 35 |
| C0305 | 1 | polarization (lattice 143623) | 14.78 | 302.47 | 20 |
| C0329 | 1 | polarization (lattice 177302) | 10.51 | 159.63 | 15 |
| C0330 | 1 | polarization (lattice 166727) | 32.03 | 269.45 | 8.4 |

## 4. n = 5
measurement: `zsh subject/fast/run_n5.sh stored`, one guarded process per entry (`--rss 1800 --wall 300`), time.perf_counter around evaluate_fast; log bench_n5.log.

| set | entries | equal | route | fast s |
|---|---|---|---|---|
| stored D2n5, (H,T) = (2,0) | 12 | 12 | sp | Σ 0.22 (max 0.024) |
| stored D2n5, (H,T) = (2,0) | 17 | 17 | periods | Σ 170.40 (0.55 … 42.90) |
| stored D2n5, (H,T) = (1,1), all 70 graphs | 70 | 70 | zero (n odd) | 0 |

independent cross-checks of graphs without a stored value:

| graph | (H,T) | fast | second route | result |
|---|---|---|---|---|
| D2n5-21 | (2,0) | periods, 468.58 s, RSS 1612 MB | htk evaluate_bulk(route='periods'): ExactHolomorphicCubeSeries (no exact value), 9.25 s | no comparison |
| D3n5-6817, -3263, -4412, -3908 (SP; `run_n5.sh extra 60 20261214 1200`, stopped after 4 of 21) | (3,0) | sp alone: D3n5-6817 1.75 s / 174 MB, D3n5-3908 0.22 s / 168 MB | periods: RSS > 1800 MB at 3–7 s (6817: in the 16×16 block, 16 variables) | no comparison |

stored nontrivial n = 5 values reproduced: 29/29 (29 graphs); with T = 1 zeros: 99/99.  ≥ 50 cross-checked new graphs: not reached.
replay (lead, same loop, log [bench_n5_replay.log](bench_n5_replay.log)): 99/99, route per entry identical, periods Σ 172.11 s.
after the REVIEW2.md fixes (same loop, log [bench_n5_review2.log](bench_n5_review2.log)): 99/99, route per entry identical, periods Σ 110.99 s.

## 5. Limits
| class / case | bound (measured) |
|---|---|
| (0,3,6) K4, 131 entries, ×2.6 | cProfile C0879: Laplace det 1.91 s of 2.56 s (8×8, Z[t_1..t_19], ~10⁵ terms); collapse 0.36 s |
| (1,4,2) K4 k = 1 | lattice 1.4–1.8·10⁵ points (t1mod ≈ 24 s at 1.65·10⁵, 4 primes); polarization 169 dets of 15×15: 10–32 s |
| SP classes (spred), ×2.3–3.5 | old route = same spred plan; gain = check=2 → check=0 only |
| saved-source-polynomial C0023, C0024 | old reads a stored polynomial (0.01–0.03 s); fast recomputes: 1.82 s each |
| 1000× (Σ ≤ 3.8 s) | (0,3,6) K4 determinants alone ≈ 0.75 × 279 s ≈ 2·10² s |
| (0,3,6) K4 numerator size ([probe_numerator.log](probe_numerator.log)) | C0654, C0655, C0700, C0760, C0879: k = 0, deg P = 8, deg_{t_e} P ≤ 2, 6.8·10⁴–1.8·10⁵ terms in 19 variables; collapse 1.6 reads every term |
| dense 15×15 blocks (e.g. C0221, widest layer 2152) | periods route > 1800 MB (Laplace and Bareiss); spred used (SP); since the basis choice of 1.3: blocks of the chosen basis (REVIEW2.md Fixes, finding 9) |
| n = 6, D = 2, (2,0) | D2n6-335: product bound min(Π #terms, 𝔐_29) = 1.9·10⁸ > DET_MAX_TERMS ⇒ DeterminantBudget at 0.3 s; subject/atlas/validate_heavy.log: X32758 periods 20.5 s, 1568 MB, = db value; X00660, X32922 DeterminantBudget (bounds 1.9·10⁸, 8.5·10⁷) |
| n = 5, D = 3 | periods route > 1800 MB; spred only for SP graphs; after the basis choice (validate_heavy.log): X01986 periods 7.4 s, 1910 MB, = db value; X30295: V8_1 at q = 8 not tabulated |
| process RSS | allocator retention; ≈ 1.5 GB at end of bench; caches released above 1100 MB |
| word ≠ ∅, n = 0 | NotImplementedError |
| T = 1 polarization | n ∈ {2, 4} (odd n: zero route; n ≥ 6: NotImplementedError, SP: spred) |

## 6. Files (subject/fast/)
| file | content |
|---|---|
| fast.py | evaluate_fast; zero/sp/periods routes; determinant; collapse; in-process periods |
| t1mod.py | T = 1 modular numerator (1.4) |
| bench_fast.py, bench_fast.log | §3 benchmark, per-entry log and class table |
| bench_fast_replay.log | §3 replay by the lead |
| bench_fast_review2.log, bench_n5_review2.log | §3, §4 after the REVIEW2.md fixes |
| probe_numerator.py, probe_numerator.log | §5 numerator size |
| bench_n5.py, run_n5.sh, bench_n5.log, bench_n5_replay.log | §4 |
| profile_old.py, profile_old.log, profile_old.err | stage profile of the old pipeline (timings; its match column compares raw labels, not the §3 equality) |
