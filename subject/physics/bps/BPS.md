# SU(2) N=4 threshold class O_0: d_1, d_2 (and closed completion through ħ^4), exact over Q

Reproduction of the author's result: [quantum-lifts-results](https://github.com/lbotao399-stack/quantum-lifts-results) (README 2026-10-21; supplement §S8 "The SU(2) threshold class and its graviton hair").

Tags: [lit] = literature, [drv] = derivation here, [chk] = exact machine check here (log named).

## 0. Literature [lit]

- Chang–Lin arXiv:2209.06728: SU(2) one-loop (Q_0) non-graviton cohomology at E = 19/2.
- arXiv:2304.10155: explicit representative O_0 = ε^{p1p2p3}(φ^m·ψ_{p1})(φ^n·ψ_{p2})(ψ_m·ψ_n×ψ_{p3}).
- arXiv:2306.04693 (Budzik–Murali–Vieira), fn. 5: the first higher-loop correction of arXiv:2306.01039 preserves O_0. This is d_1 = 0. The task cites "BMV 2306.04673"; that number is Chang–Feng–Lin–Tao.
- arXiv:2606.27955: Q_1 O_0 ∈ im Q_0 by finite-field linear algebra (d_1 = 0). No d_2.
- [quantum-lifts-results](https://github.com/lbotao399-stack/quantum-lifts-results) (B. Li, README 2026-10-21; supplement §S8, eqs. eq-threshold-completion, b-00834, b-00838, b-00840): Q_2O_0 ≠ 0, Q_2O_0 + Q_1O_1 = −Q_0O_2, d_2 = 0, closed completion Σ_{r≤4}ħ^rO_r with explicit O_4 (O_1..O_3 in its archive), r ≥ 5 terminated by deg_θ = 12 − 3r, all orders [Q]; same census: P39, X40 all orders, O_1 lifted at one loop.
- LLC arXiv:2611.24160 and supplement (= the supplement above): Q_2 O_0 ≠ 0, Q_2O_0 + Q_1O_1 = −Q_0O_2 (d_2 = 0), closed completion through ħ^4. Census: at level 24 the only non-graviton block is (4,4,4;0,0)_7, with h = 1.

## 1. Conventions

**[lit] LLC eq-sum-N4, §9.**

Q = Σ_n ħ^n Q_n,  Q_n = (i/2)(−i/(32π²))^n Q̃_n,

C^A(θ) = Σ_J θ^J x^A_J,  x_∅ = igc,  x_I = γ^I,  x_{IJ} = −ε^{IJK} β_K,  x_123 = b/(ig).

**Q̃_0.**

Q̃_0 C^A = f^A_{BC} C^B C^C.

**Q̃_n (n ≥ 1).**

Q̃_n = ((n!)³(n+1))^{-1} ∫d³θ c_{A_0DR_1} g^{R_1R_1'} c_{A_1R_1'R_2} ⋯ c_{A_nR_n'E} (∂_1·∂_2)^n E_fan[Π_j (w^f_j∂_1 + w^l_j∂_2)^{α_j}] C^D C^E Π_j δ/δ(∂^{α_j}C^{A_j}).

Here E_fan = `htk.fan_moments.fan_endpoint_moment`, the metric is g = −2κ_std, and the spoke j ↦ letter carries a propagator g^{-1}.

**[drv] Rescaling.** Õ_n = (−i/(32π²))^{−n} O_n turns the physical equations into:

  Q̃_0Õ_1 = −Q̃_1O_0,  Q̃_0Õ_2 = −Q̃_1Õ_1 − Q̃_2O_0,  …,  Σ_{a=0}^{m} Q̃_aÕ_{m−a} = 0.

**[drv] Sectors (θ;n_+,n_−)_Y.**

Q̃_n : (λ)_Y → (λ − n d)_{Y+1−n},  d = (1,1,1;−1,−1),  2(E+J_L) = 2Θ + 3(n_++n_−) fixed.

  O_0 ∈ (4,4,4;0,0)_7 (E = 19/2, R_I = 3/2, J_L = 5/2, J_R = 0, level 24),
  Õ_1 ∈ S6 = (3,3,3;1,1)_6,  Õ_2 ∈ T5 = (2,2,2;2,2)_5,  Õ_3 ∈ V4 = (1,1,1;3,3)_4,  Õ_4 ∈ W3 = (0,0,0;4,4)_3,
  deg_θ Q̃_aÕ_b = 12 − 3(a+b), so every order m ≥ 5 vanishes identically.

**[drv] Spectral sequence.** E_1 = H(Q̃_0) on gauge-invariant words without undifferentiated c (relative complex), with

  d_1[z] = [Q̃_1 z],
  d_2[z] = [Q̃_2 z + Q̃_1Õ_1] ∈ H(Q̃_0)/d_1 H(Q̃_0),

so that

  d_2[z] = 0 ⇔ Q̃_2z + Q̃_1Õ_1 ∈ Q̃_0(T5) + Q̃_1(ker Q̃_0|S6).

**[drv] Loop dictionary.**

ħ^n ↔ g^{2n}, so Q_n ∝ g^{2n+1} in 4d normalization. Q_0 is the Chang–Lin one-loop supercharge. d_1 uses Q_1 ∝ g³, which enters D_4 through {Q_0,Q_1†}. d_2 uses Q_1 and Q_2 ∝ g⁵, which enter D_6 through {Q_1,Q_1†} and {Q_0,Q_2†}. "Two loops" in the task (ħ²) is d_2.

**[drv] Symmetry reduction.**

G = SU(2)_gauge × SU(3) × SU(2)_R and [Q̃_n, 𝔤] = 0 (checked below), so the G-singlet subspace is an equivariant direct summand. Solvability and exactness in singlets are therefore equivalent to the same statements in the full space.

## 2. Engine checks [chk]

| check | result | log |
|---|---|---|
| fan_current_moment = kernel_exact(fan(n)), n=1 (210 words), n=2 (252) | all equal | bps_kernels.log |
| LLC endpoint weights x_1, x_{n+1}: density ∫ = 1/((n!)³(n+1)); moments = fan_endpoint_moment, n=1 (70), n=2 (84) | all equal | bps_kernels.log |
| LLC eq-2-26 (Konishi anomaly), eq-2-27, eq-2-28 (Q̃_2, coefficient −1/24) | exact | bps_nilp.log |
| Konishi: Q̃_1(g_AB x^A_1 x^B_23) = 2 g_DE ∂x^D_0·∂x^E_0 ⇒ Q_1(γ^1·β_1) = (g²/32π²)(∂c^D)(∂c^D) | = NORMALIZATION.md, norm_konishi.log (e) | bps_nilp.log |
| Σ_{a+b=n} Q̃_aQ̃_b = 0, n = 0,1,2 (150 random words, jets, c kept) | 150/150 each | bps_nilp.log |
| same, n = 3, 4 (60 words, biased to b, x_ij) | 60/60 each | bps_nilp34.log |
| κ_n in κ_n(Q̃_0Q̃_n + Q̃_nQ̃_0) + Σ_{0<a<n} Q̃_aQ̃_{n−a} = 0 is forced to 1, n = 2,3,4 | {1} | bps_nilp.log, bps_nilp34.log |
| [Q̃_n, ∂_tot] = 0; [Q̃_n, gauge e,f; E_12,E_23,E_21,E_32; SU(2)_R ±] = 0, n ≤ 4 | 900/900, 3600/3600, 600/600 | bps_nilp*.log |

## 3. Sector sizes [chk] (bps_sizes.log; GBasis dimensions agree)

| sector | colour-wt0 monomials | SU(2) invariants | G-singlets |
|---|---|---|---|
| (4,4,4;0,0)_{6,7,8} | 536, 1626, 2998 | 53, 153, 232 | 4, 11, 9 |
| (3,3,3;1,1)_{5,6,7} | 8473, 30600, 52742 | 1000, 3213, 4533 | 55, 124, 116 |
| (2,2,2;2,2)_{5,6,7} | 54416, 90264, 71408 | 6340, 9530, 6318 | 223, 258, 123 |
| (1,1,1;3,3)_{4,5,6} | 12130, 20137, 14091 | 1907, 2542, 1600 | 77, 109, 61 |
| (0,0,0;4,4)_{3,4} | 175, 325 | 29, 51 | 3, 8 |

## 4. d_1, d_2 on O_0 [chk] (bps_d2.py, bps_d2.log, 116 s, 791 MB)

**O_0.**

O_0 = −ε^{IJK}(γ^L·β_I)(γ^M·β_J)(β_L·β_M×β_K): 117 monomials. G·O_0 = 0 and Q̃_0O_0 = 0, both with and without undifferentiated c.

**E_1 on G-singlets.**

  (4,4,4;0,0)_7: rk Q̃_0(_6→_7) = 4, rk(_7→_8) = 6, dim H = 11 − 6 − 4 = 1 = ⟨O_0⟩.
  S6: rk(S5→S6) = 42, rk(S6→S7) = 77, dim H = 124 − 77 − 42 = 5.
  T6: rk(T5→T6) = 147, rk(T6→T7) = 100, dim H = 258 − 100 − 147 = 11.

**d_1.**

  Q̃_1O_0 ∈ Q̃_0(S6) ⇒ d_1[O_0] = 0.

**d_2.**

  Q̃_2O_0 ≠ 0 (450 monomials), Q̃_2O_0 ∉ Q̃_0(T5) + Q̃_1(ker Q̃_0|S6),
  Q̃_1Õ_1 ∉ Q̃_0(T5),
  Q̃_2O_0 + Q̃_1Õ_1 ∈ Q̃_0(T5) ⇒ d_2[O_0] = 0.

**Explicit certificate.** Õ_1 has 6669 monomials (42 S6 coordinates, denominators | 4). Õ_2 has 29513 monomials (141 T5 coordinates, denominators | 96). Both hold as exact polynomial identities in the full word space:

  Q̃_0Õ_1 + Q̃_1O_0 = 0,  Q̃_0Õ_2 + Q̃_1Õ_1 + Q̃_2O_0 = 0.

**[drv]** The cancellation between Q̃_2O_0 and Q̃_1Õ_1 fixes the relative normalization of Q_2 against Q_1²: replacing Q̃_2 by κQ̃_2 leaves (κ−1)[Q̃_2O_0] ≠ 0 for κ ≠ 1. That normalization is the one forced by Q² = 0 (κ_2 = 1).

## 5. Closed completion through ħ^4 [chk] (bps_full.py, bps_full.log, 122 s, 681 MB)

Joint system Σ_{a=0}^{m−1} Q̃_aÕ_{m−a} = −Q̃_mO_0, m = 1..4, unknowns in S6 ⊕ T5 ⊕ V4 ⊕ W3 (124+223+77+3 = 427), equations in S7 ⊕ T6 ⊕ V5 ⊕ W4 (116+258+109+8 = 491):

  Q̃_3O_0 = Q̃_4O_0 = 0 (O_0 has no x_123 letter: at most 3 letters with disjoint nonempty θ-complements),
  rk Q̃_0: V4→V5 = 60, W3→W4 = 3,
  truncations m ≤ 1, 2, 3, 4 all solvable,
  solution: |Õ_1|, |Õ_2|, |Õ_3|, |Õ_4| = 23757, 23993, 850, 0 monomials,
  Σ_a Q̃_aÕ_{m−a} = 0 as polynomial identities, m = 0..8.

[drv] Orders m ≥ 5 vanish (deg_θ = 12 − 3m < 0). Q̃_n((λ+nd)_{Y−1+n}) → (λ)_Y has a source with n_± = −n < 0 for n ≥ 1, and O_0 ∉ Q̃_0((4,4,4;0,0)_6). Hence

  Q(O_0 + ħO_1 + … + ħ^4O_4) = 0 exactly, and [O_0] ≠ 0 on every page: d_r[O_0] = 0 for all r, and O_0 survives to E_∞.

Õ_1..Õ_4 are not unique (they shift by Q̃_0-closed and induced terms), so the coefficients are not compared with the O_4 of the LLC supplement.

## 6. Controls [chk] (bps_controls.log, bps_d2.log)

- **Konishi.** K = Σ_I γ^I·β_I. Q̃_0K = −6 c_ABC γ^{1A}γ^{2B}γ^{3C} ≠ 0 ⇒ K ∉ E_1, so it stays lifted at every order. Q̃_1K = 2 g_DE ∂x^D_0·∂x^E_0 (anomaly, coefficient as LLC eq-2-26).
- **Gravitons at level 24.** The census lists only O_0 as non-graviton. For the 5 G-singlet classes of H(S6):
  - d_1 = 0 (5/5), and rank d_1 : H(S6) → H(T6) = 0;
  - Q̃_2z ∉ Q̃_0(V4) (5/5), yet d_2 z = 0 (5/5), and rank d_2 : H(S6) → E_2(V5) = 0;
  - rank d_1 : H(T5) → H(V5) = 0.
- **Q² = 0 on the actual sector maps.** Q̃_0² = 0 on (4,4,4;0,0)_6→_8, S5→S7 and T5→T7. Q̃_1(ker Q̃_0|S6) is Q̃_0-closed. Q̃_2O_0 + Q̃_1Õ_1 is Q̃_0-closed.

## 7. Relation to the author's result

- **Prior result.** Every physical statement of §§4–5 is in [quantum-lifts-results](https://github.com/lbotao399-stack/quantum-lifts-results) §S8: d_1 = d_2 = 0, Q̃_2O_0 ≠ 0 and its cancellation against Q̃_1Õ_1, closed completion through ħ^4, termination at r ≥ 5, O_0 ∈ E_∞. The graviton classes at level 24 are in its census.
- **Agreement.** Supplement table b-00834 (letters 7,6,5,4,3; deg_θ 12,9,6,3,0; derivatives 0,2,4,6,8) = sectors (4,4,4;0,0)_7, S6, T5, V4, W3 here.
- **Here.** A second implementation (n4su2.py, htk fan moments) reproduces it exact over Q.
- **O_4.** Supplement O_4 ≠ 0 (three ∂^8c^3 terms); here Õ_4 = 0. Both are admissible (Õ_3 shifts by ker Q̃_0|V4); not compared term by term.
- **Literature correction.** "Budzik–Murali–Vieira 2306.04673" should be 2306.04693; 2306.04673 is Chang–Feng–Lin–Tao.

## 8. Limits

- The result is about the perturbative supercharge of LLC (Q = Σħ^nQ_n, (2,0) fan kernels). The sign and normalization conventions are fixed by LLC eq-2-26/27/28 and by Q² = 0 through ħ^4, checked on random words, not proved.
- Q² = 0 at orders 3, 4 is a random-word check (60 words), not a proof here. The LLC theorem covers all orders.
- E_1 dimensions are G-singlet dimensions only; non-singlet multiplet members are not counted.
- No statement about non-perturbative lifting.

## Files

- n4su2.py (engine)
- bps_kernels.py/.log
- bps_nilp.py/.log
- bps_nilp34.py/.log
- bps_sizes.py/.log
- bps_d2.py/.log
- bps_full.py/.log
- bps_controls.py/.log
- bps_block.tex

Run each script from this folder as `PATH=/Users/libotao/MinerU/.venv/bin:$PATH PYTHONPATH=$HOME/Library/Python/3.13/lib/python/site-packages:<REPO>/code python3 <REPO>/subject/atlas/guard.py --rss 1500 --wall 1200 -- python3 <script>` (python-flint, sympy). Arguments `seed nwords`: bps_nilp.py 1 150, bps_nilp34.py 3 60.
