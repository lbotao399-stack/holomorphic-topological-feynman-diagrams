# COST — a priori cost of the exact non-SP routes

Text: s08 Proposition `prop:nspcost` "Cost of exact non-series--parallel evaluation", eqs. `nspcost`, `nspops`, Calculation `calc:nspcost`.
Code: [cost_bound.py](cost_bound.py) (`apriori`, measurement, summary) → [cost_bound.log](cost_bound.log); `evaluate.cost_estimate` route `exact-attempts` → `bound` (`_nonsp_bound`); tests `tests.py --groups cost` → `../evaluator/tests_cost.log`.

## 1. Statement

Γ ∈ G_{H,T}(n), n ≥ 2, T ≤ 1, N = |I| = Dn+1, word m; chains 𝖼 ∈ Ch (maximal series paths), Γˢ = Γ with each chain one edge; S ⊆ I:

```
r*(S)  = rank{C_e : e ∈ S}                      (cographic rank)
cc*(S) = #components of the vector matroid {C_e : e ∈ S}
Ω_Γ    = 𝔣 / U^{n+H+T/2} ι_E ∧dt,   U^{k_U} | 𝔣,   𝔭 = 𝔣 ∏_m (U y^i_e) / U^{k_U}
b = n − k_U + |m|,   𝔡 = n² − 1 − nT/2 + n(|m| − k_U),   q = n + H + T/2 + |m| − k_U
𝔅 = {β ∈ Z^Ch_{≥0} : |β| = 𝔡,  Σ_{𝖼⊆S} β_𝖼 ≤ b r*(S) − cc*(S)}
𝔐_j = [x^j] ∏_𝖼 Σ_{i=0}^{n−1} binom(i+|𝖼|−1, |𝖼|−1) x^i
```

(i) degrees
```
Ω_Γ ∏_m y^i_e = 𝔭 / U^q ι_E ∧dt,   𝔭 ∈ Q[λ][t] homogeneous of degree 𝔡
t^a ∈ 𝔭:  Σ_{e∈S} a_e ≤ b r*(S) − cc*(S)   (all S ⊆ I),     a_e ≤ ā_𝖼 := Σ_{e∈𝖼} a_e ≤ b − 1
```
(ii), (iii) exponent vectors after chain collapse = period-table entries, Beta factors
```
𝔭/U^q  ↦  Σ_α c_α ∏_𝖼 t_𝖼^{α_𝖼−1} / U_{Γˢ}^q,   c_α = Σ_{ā_𝖼+|𝖼|=α_𝖼} 𝔭_a ∏_e a_e! / ∏_𝖼 (α_𝖼−1)!
#{α : c_α ≠ 0} ≤ |𝔅| ≤ [x^𝔡](1 + x + … + x^{b−1})^{|Ch|} ≤ b^{|Ch|} ≤ b^{3n−3}
#supp 𝔭 ≤ Σ_{β∈𝔅} ∏_𝖼 binom(β_𝖼+|𝖼|−1, |𝖼|−1) ≤ binom(𝔡+N−1, N−1)
N − |Ch| Beta factors (factorial ratios) per monomial
k_U ↦ k_U + 1: |𝔅| and the monomial bound do not increase (k_U = 0 is the a priori worst case)
```
(iv) operations (coefficient products, schoolbook product and exact division); 𝔣 = c_𝔄 det 𝔏, 𝔏 ∈ Mat_{n²−1}(Q[t]_1)
```
#supp(j-minor of 𝔏) ≤ 𝔐_j
Laplace (row by row)   ≤ Σ_{j=0}^{n²−2} binom(n²−1, j) (n²−1−j) N 𝔐_j
  fast.py (≤ 3000 column sets per layer)  ≤ Σ_j min(binom(n²−1, j), 3000) (n²−1−j) N 𝔐_j
Bareiss                ≤ Σ_{j=1}^{n²−2} (n²−1−j)² (2 𝔐_j² + 𝔐_{j+1} 𝔐_{j−1})
#det 𝔏 = 1 (T=0),  N (T=1, n=2),  N + 2 binom(N,2) = N² (T=1, n=4)   (Gaussian polarization)
collapse ≤ (N + |Ch|) #supp 𝔭
T=1 interpolation (t1mod): 𝔖 = {a ∈ Z^{I∖e0}_{≥0} : ā_𝖼 ≤ b−1, |a| ≤ 𝔡} ⊇ supp 𝔭|_{t_e0=1}
  #𝔖 = Σ_{j≤𝔡} [x^j] ∏_{𝖼} Σ_{i<b} binom(i+|𝖼∖e0|−1, |𝖼∖e0|−1) x^i ;   code cap b (not b−1): lattice ⊋ 𝔖
  per point and prime: O(n²N² + n⁶) operations mod p (Schur complement, Gauss–Jordan of size n²−1, pairing); ≤ 62 primes (code cap)
height (λ integral, λ_{v*} = −Σ λ_v):
  ‖𝔣‖₁ ≤ ((n−1)!!/2^{n/2})^T 𝔥^{2N} (N |C|_∞ 𝔥)^{n²−1},   𝔥 = n|C|_∞ + ½ Σ_{v∈V,i} |λ^i_v| + T
```
|Ch| ≤ 3n−3 makes |𝔅| ≤ (n+|m|)^{3n−3} independent of H; #supp 𝔭 ≤ binom(𝔡+N−1, N−1) is a polynomial in N of degree 𝔡 for fixed n.
Previous bounds (s07 `eq:reach-cost`, s08 `eq:spcost`): binom(q'h_C−1, |E_C|−1), binom(nq'−1, N−1), q' = H(n+1) + T(n+1)/2, growing with H.

## 2. Proof chain

Step 1 (linear minor, T=0). B^T y0 = λ, u_e = (C_e; y0_e) ∈ Q^{n+H}, 𝔛(t) = Σ_e t_e u_e C_eᵀ ∈ Mat_{(n+H)×n}; s07 Lemma reach-volume Ω_Γ = (−1)^{nH} ∏_i d^nℓ^i:
```
ℓ^i = −M⁻¹ C t y0^i  ⇒  𝔛 = (g; −ℓᵀ g),  g = M
∧d𝔛 = ± det(g)^H ∧dg ∧ ∧dℓ,   𝔛 e_ab = (g e_ab, 0) in coordinates (g, ℓ)
ϑ := ι_{𝔛e_nn} … ι_{𝔛e_11} ∧d𝔛 = ± det(g)^{n+H} ∧dℓ   ⇒   Ω_Γ = ± U^{−n−H} 𝔛*ϑ
𝔛_*E = 𝔛 = Σ_a 𝔛 e_aa  ⇒  ι_E 𝔛*ϑ = 0  ⇒  𝔛*ϑ = 𝔣 ι_E ∧dt;   𝔛_*∂_e = u_e C_eᵀ
t_1 𝔣 = 𝔛*ϑ(∂_2, …, ∂_N) = det[𝔛e_11, …, 𝔛e_nn, u_2C_2ᵀ, …, u_NC_Nᵀ],   𝔛 ≡ t_1 u_1 C_1ᵀ mod (u_eC_eᵀ)_{e≥2}
𝔣 = ± det[𝔄; 𝔷(t)],   𝔄 = (u_e C_eᵀ)_{e∈I},   𝔷 = (𝔛(t) e_ab)_{(a,b)≠(n,n)},   N + n² − 1 = n(n+H)
```
(= fast.py §1.3 `A`, `Z`, `L`; = htk `linear_minor`, explore/nonSP/verify/k4_periods/current_minor.py.)

Step 2 (T=1). ξ ∈ R^I Gaussian, E ξ_e ξ_f = δ_ef/(2t_e); source Bᵀξ with particular flow ξ; s08 Cor. spkernel Step 2; eq. forms, Omega; Wick:
```
y^ξ = (1 − Cᵀ M⁻¹ C t) ξ,   E y^ξ y^ξᵀ = ½ (t⁻¹ − Cᵀ M⁻¹ C),   E ψ^ξ_r ∧ ψ^ξ_r' = −½ (dM M⁻¹ ∧ dM)_rr' = A_rr'
Ω_Γ = U^{−H−½} E ∏_r ψ^ξ_r ∧ ∏_{i,r} ψ^i_r = ± U^{½} E Ω^{(H+1,0)}_Γ(λ, Bᵀξ) = ± E 𝔣^ξ / U^{n+H+½} ι_E ∧dt
u^ξ_e = (C_e; y0_e; ξ_e):  ξ_e only in row 𝔄_e and as t_e ξ_e in 𝔷  ⇒  [ξ^α] 𝔣^ξ ∈ ∏_{α_e>0} t_e^{α_e−1} Q[t]
E ξ^α = ∏_e (α_e−1)!! (2t_e)^{−α_e/2}  (α even)   ⇒   𝔣 := E 𝔣^ξ ∈ Q[λ][t]
```

Step 3 (support). Over Q(t, λ); t_e ↦ μ t_e (e ∈ S); components S = S_1 ⊔ … ⊔ S_cc, π_j ∈ gl_n with C_eᵀ π_j = [e ∈ S_j] C_eᵀ:
```
𝔷 = 𝔷_0 + μ 𝔷_S,   𝔷_S ⊂ V_S := 𝔛_S gl_n,   dim V_S ≤ n r*(S)
𝔛_S π_j = 𝔛_{S_j} ∈ V_S ∩ span 𝔄,  independent (row spaces in ⊕_j span{C_e}_{S_j})  ⇒  dim(V_S ∩ span 𝔄) ≥ cc*(S)
𝔷_S mod span 𝔄 (row operations with 𝔄):  deg_μ 𝔣 ≤ dim V_S − dim(V_S ∩ span 𝔄) ≤ n r*(S) − cc*(S)
  (T=1: each [ξ^α] 𝔣^ξ; E multiplies by ∏ t_e^{−α_e/2}, lowers Σ_{e∈S} a_e)
Kirchhoff: y = Σ_𝒯 t^{I∖𝒯} y^𝒯 / Σ_𝒯 t^{I∖𝒯},  U ∝ Σ_𝒯 t^{I∖𝒯}  ⇒  deg_μ U = r*(S),  deg_μ U y^i_e ≤ r*(S)
deg_μ 𝔭 = deg_μ 𝔣 + Σ_m deg_μ U y^i_e − k_U deg_μ U ≤ b r*(S) − cc*(S)     (deg_μ additive: Q[t] a domain)
Ω_Γ, y invariant under t ↦ st:  deg 𝔭 = nq − N = 𝔡;    C_e = ±C_𝖼 (e ∈ 𝖼):  r*(𝖼) = cc*(𝖼) = 1  ⇒  ā_𝖼 ≤ b − 1
```

Step 4 (counts). U_Γ = U_Γˢ(t_𝖼), t_𝖼 = Σ_{e∈𝖼} t_e; s08 Thm sp Step 1 (|𝖼|−1 times per chain); K a cotree, |K ∩ 𝖼| ≤ 1, |K ∩ S| ≤ r*(S):
```
c_α as in §1;   ā ∈ 𝔅;   #{a : ā = β} = ∏_𝖼 binom(β_𝖼+|𝖼|−1, |𝖼|−1);   Σ_𝖼 (|𝖼|−1) = N − |Ch|
deg_Γˢ ≥ 3,  |Ch| = |Vˢ| + n − 1 ≤ ⅔|Ch| + n − 1  ⇒  |Ch| ≤ 3n − 3
β ↦ β + (|K ∩ 𝖼|)_𝖼 :  𝔅(k_U) ↪ 𝔅(k_U − 1)   (|β| + n = 𝔡(k_U−1),  Σ_S ≤ (b+1) r*(S) − cc*(S));  binomial weights increase
```
The constraints over all S follow from the connected flats of the matroid {C_𝖼} (f(S) = b r* − cc* is additive over components and f(cl S) = f(S) for connected S); `matroid_count` enumerates 𝔅 by a dynamic programme over the chains with these constraints only (test `cost non-SP: constraint reduction to connected flats`).

Step 5 (operations). 𝔏 = rows of 𝔷 modulo span 𝔄 (Schur complement on the pivot block of 𝔄); Step 3 for a chain on any minor of 𝔏: chain sums ≤ n−1, degree j ⇒ 𝔐_j; Laplace: ≤ binom(n²−1, j) column sets after j rows, each step one product (≤ N terms)×(≤ 𝔐_j terms); Sylvester: Bareiss entries after step j are (j+1)-minors, (n²−1−j)² entries, two products of j-minors and one exact division by a (j−1)-minor; blocks (fast.py) are principal blocks of a block-triangular permutation, their minors are minors of 𝔏. Polarization: E of a form of degree n/2 in (ξ_e²). Height: ‖det(x_ij)‖₁ ≤ ∏_i Σ_j ‖x_ij‖₁; ‖𝔄_e‖₁ = ‖u_e‖₁‖C_e‖₁ ≤ 𝔥², ‖𝔷_ab‖₁ ≤ N|C|_∞𝔥; tree flow y0 = y^𝒯: |y0^i_e| ≤ ½ Σ_{v∈V} |λ^i_v|; ∏_e (α_e−1)!! ≤ (n−1)!!.

Proof status: Steps 1–5 are derivations (proved for all graphs in the hypotheses). Measured agreement in §3 is a check only.

## 3. Measured against the bound

`python3 cost_bound.py n4 K/3` (K = 0, 1, 2) and `n5 VID` (99 entries, one guarded process each): fast.evaluate_fast with instrumented collapse, Laplace and Bareiss (results unchanged, compared with the stored values), bound at the measured k_U and at k_U = 0. [cost_bound.log](cost_bound.log):

```
1138 entries (n ≤ 4: 1039, n = 5: 99), value = stored value 1138/1138
routes: periods 379, periods-t1mod 86, sp 182, zero 491;  numerator routes 465
checks: degree 465/465, edge_deg 465/465, chain_deg 465/465, terms 465/465, terms_k0 465/465,
        alphas 465/465, alphas_k0 465/465, slack (all chain unions) 465/465, edge_slack (64 random S ⊆ I) 465/465,
        steps 379/379, products 379/379, lattice 86/86, primes 86/86
attained: max a_e = ā_𝖼 = b−1 in 465/465;  some S with Σ_S = b r* − cc* in 465/465;  #α = |𝔅| and #supp = bound in 234/465
```

| (T,n) | H | entries | k_U | max #supp 𝔭 | max #supp/bound (=) | max #α | max #α/|𝔅| (=) |
|---|---|---|---|---|---|---|---|
| (0,3) | 2–6 | 325 | 0 | 203580 | 1 (221) | 66 | 1 (221) |
| (0,4) | 2,3 | 32 | 0 | 413964 | 1 (3) | 16480 | 1 (3) |
| (0,5) | 2 | 17 | 0 | 612479 | 0.973 (0) | 612479 | 0.979 (0) |
| (1,2) | 1,2 | 3 | 1 | 1 | 1 (3) | 1 | 1 (3) |
| (1,4) | 1,2 | 88 | 1,2 | 21435 | 1 (7) | 2496 | 1 (7) |

Minimum ratios: #supp/bound 0.640 (T=0), 0.333 (T=1); #α/|𝔅| 0.582 (T=0), 0.238 (T=1). Per (T,n,H,k_U,|Ch|) class: cost_bound.log tail.

A priori (k_U = 0, |m| = 0) against the previous bounds:

| entry, Γˢ, (H,T) | \|𝔅\| | [x^𝔡](…)^{\|Ch\|} | binom(q'h_C−1, \|E_C\|−1) | Σ_𝔅 ∏ binom | binom(𝔡+N−1, N−1) | binom(nq'−1, N−1) |
|---|---|---|---|---|---|---|
| C0004 K₄, \|𝖼\| = (2,1⁵), (2,0) | 66 | 90 | 33649 | 154 | 3003 | 100947 |
| C0010 prism, (2,0) | 12633 | 27876 | 6.2·10⁷ | 12633 | 490314 | 6.2·10⁷ |
| C0011 K₃,₃, (2,0) | 16491 | 27876 | 6.2·10⁷ | 16491 | 490314 | 6.2·10⁷ |
| C0036 n=5, \|Vˢ\|=7, \|Ch\|=11, (2,0) | 742754 | 3755070 | 6.3·10¹⁰ | 742754 | 1.3·10⁸ | 6.3·10¹⁰ |
| C0264 \|Vˢ\|=6, \|𝖼\| = (3²,1⁷), (2,1) | 13641 | 30276 | 4.5·10⁸ | 385383 | 5.2·10⁶ | 9.2·10¹⁰ |

Sharp: C0700 (SP, (6,0)) and C0879 (K₄ core, (6,0)): #supp 𝔭 = bound and #α = |𝔅| (test `cost non-SP sharpness`: 176608 = 176608, 66 = 66). Height bound (test `cost non-SP height`): ‖𝔣‖₁ 10^8.9–10^14.6 against 10^31.5–10^80.9 (not sharp).

Peak RSS (guard): n ≤ 4 shards 935, 1084, 1028 MB (234.6, 203.5, 229.9 s); n = 5: max 1477 MB, 387 s in all.

## 4. cost_estimate, tests

`evaluate.cost_estimate(...)["bound"]` for route `exact-attempts` (helper `_nonsp_bound`, graph data only, k_U = 0, |m| = |word|): `numerator_degree`, `edge_degree_max`, `chain_degree_max`, `core_edges` (≤ `core_edges_max` = 3n−3), `exponent_vectors` = `period_table_entries` (|𝔅|; chain count when the DP exceeds `NONSP_COUNT_BUDGET` = 200000 states per level), `exponent_vectors_chain`, `exponent_vectors_power`, `monomials`, `monomials_chain`, `beta_factors_per_monomial`, `collapse_operations`, `determinant` (method of the htk route: linear_minor / gaussian_minor with size n²−1, number of determinants, `minor_terms_max`, Laplace (size ≤ LAPLACE_MAX) or Bareiss products; pfaffian: topological minors binom(N−1, n), holomorphic minor size N−1−n), `previous_bound`. Wall and RSS remain guard + measured class.

Tests (`tests.py`, group `cost`, 15 tests): numerator degree, support (all chain unions), edge/chain degrees, monomials, exponent vectors of the htk route (LaplaceBulkPolynomial, word inserted, `_scalar_components`) against `apriori` at the measured k_U and against `cost_estimate` (10 cases, words 0–2, T = 0, 1); sharpness C0879; monotonicity in k_U; connected-flat reduction; height; n = 5 cost_estimate time.

Full suite (`tests_cost.log`, 4 guarded jobs `--rss 2000 --wall 1200`): 356 tests, 356 PASS, 0 FAIL (closed, atlas, T=1: 92, 119 s, 828 MB; κ, T≥2, defects, series, errors: 60, 383 s, 1399 MB; review, c1: 189, 148 s, 896 MB; cost: 15, 34 s, 720 MB).

## 5. Replay

```
export PATH=/Users/libotao/MinerU/.venv/bin:$PATH
export PYTHONPATH=$HOME/Library/Python/3.13/lib/python/site-packages:REPO/code
cd REPO
for K in 0 1 2; do python3 subject/atlas/guard.py --rss 2000 --wall 1200 -- python3 -u subject/fast/cost_bound.py n4 $K/3; done
for V in $(grep '^stored' subject/fast/bench_n5.log | awk '{print $2}'); do
  python3 subject/atlas/guard.py --rss 2000 --wall 1200 -- python3 -u subject/fast/cost_bound.py n5 $V; done   # cost_bound_n5.jsonl appended: delete it first
python3 subject/fast/cost_bound.py summary                                    # -> subject/fast/cost_bound.log
cd subject/evaluator
for g in closed,atlas,t1 kappa,t2,defects,series,errors review,c1 cost; do
  PYTHONDONTWRITEBYTECODE=1 python3 ../atlas/guard.py --rss 2000 --wall 1200 -- python3 tests.py --groups $g; done   # -> tests_cost.log
```

## 6. Findings

- t1mod interpolates on chain sums ≤ n − k_U; Step 3 gives ≤ n − 1 − k_U. Lattice sizes (code / proved cap), e.g. C0030 10819 / 2711, C0031 801 / 140, C0264 (k_U = 0 a priori) 2299535 / 814200; the smaller lattice would keep more T=1 entries under T1_MAX_SUPPORT = 50000 (symbolic polarization fallback otherwise). Not changed.
- k_U ≥ 1 in all 91 measured T=1 numerators (k_U = 0 in all 374 T=0); the a priori statement uses k_U = 0 (no proof of U | 𝔣 at T=1 here).
- s08 numbering after the insertion: Prop. 8.11 (`prop:nspcost`), Calc. 8.12 (`calc:nspcost`); `thm:three`, `cor:fourloop`, `calc:ring` move from 8.11–8.13 to 8.13–8.15. subject/SCORE.md (row F3) cites "Corollary 8.12", "Theorem 8.11" by number (not changed here). evaluator README §6.1 row `exact-attempts` still reads "no a priori bound" (not changed here).
