# Literature map: holomorphic–topological Feynman diagrams

REPO 945b5c1 · replays on a copy of the working tree at 945b5c1, 2026-12-14 · `PYTHONPATH=$HOME/Library/Python/3.13/lib/python/site-packages` (sympy, python-flint) · ≤1100 s, ≤3000 MB RSS per process.

Normalizations: $I^{S1}=(-1)^{n(n+1)/2}K_{\rm htk}$; heat-edge sum $=(-8\pi^2)^{-n}I^{S1}$; $\alpha_\Gamma^{\rm GKW}=(-1)^n(4\pi)^{-n/2}\rho_n$; $I^{\rm GKW}=(-1)^r(4\pi)^{-r}K$ ($n=2r$); $\alpha^{\rm BG}=\pi^{\#E/2}\alpha^{\rm GKW}$ (fiber orientation sign $(-1)^{(\#V-1)L}$).

Path abbreviations: QH/ = explore/taxonomy/qn-holomorphic/, TH/ = explore/twisted-holography-N4/, SP/ = explore/circuit-general/current-chambers/spider/, FO/ = explore/circuit-general/current-chambers/forests/, FM/ = explore/circuit-general/forest-moments/, eq109/ = explore/taxonomy/higher-order-completion/gkw-eq109/, topo/ = explore/circuit-general/topological/, 3dN2/ = explore/physics/3dN2-supercharge/.

## Counts

| paper | statements | reproduced (qualified) | not reproduced | inapplicable | REPO disagrees |
|---|---|---|---|---|---|
| arXiv:2611.24160 (sources/LLC_main.tex) | 215 | 85 (31) | 123 | 7 | 0 |
| arXiv:2207.14321 Budzik–Gaiotto–Kulp–Williams–Wu–Yu (Operatope) | 73 | 28 (9) | 38 | 7 | 0 |
| arXiv:2401.08113v4 Wang | 31 | 7 (6) | 24 | 0 | 0 |
| arXiv:2403.13049 Gaiotto–Kulp–Wu | 60 | 22 (7) | 33 | 4 | 1 |
| arXiv:2408.03192v2 Balduf–Gaiotto | 45 | 13 (3) | 29 | 3 | 0 |
| arXiv:2407.08667v3 Wang–Williams | 26 | 13 (8) | 11 | 2 | 0 |
| arXiv:2302.14292 Fernández | 29 | 7 (3) | 17 | 5 | 0 |
| arXiv:2211.06417 Bittleston | 59 | 14 (3) | 30 | 15 | 0 |
| arXiv:2201.02595 Costello–Paquette | 50 | 5 (5) | 43 | 2 | 0 |
| arXiv:2204.05301 Costello–Paquette | 36 | 9 (9) | 26 | 1 | 0 |
| arXiv:2306.01039 Budzik–Gaiotto–Kulp–Williams–Wu–Yu (semi-chiral) | 45 | 3 (1) | 15 | 27 | 0 |
| total | 669 | 206 (85) | 389 | 73 | 1 |

## New reproductions (this directory)

| script | statement | result |
|---|---|---|
| repro_operatope_tritriangle.py | 2207.14321 (75), (96), (119) at $z=0$; (51) at $z=0$ on (78), (92), (97), (108), (114) | $I^{S1}_{\rm tri}=(\lambda_1\wedge\lambda_2)/2$, $I^{S1}_{\rm bi}=$(96); $I^{S1}_{\rm tritri}(\text{lex})=K_{\rm htk}=-$(119) (150 monomials); (51): $\sum_S\sigma I_{\Gamma[S]}I_{\Gamma(S)}=0$ with $I_3=+I^{S1}$, $\neq0$ with $I_3=$(119) |
| repro_bittleston_alpha.py | 2211.06417 (C.11), (C.14), (C.15) l.1–3, (5.18), (5.22), (5.24), (5.25), §5.3 | $\pi^2(w-z)\mathcal I$: $-(22w+13z)/35$, $-2(4w+3z)/35$, $-3/16$, $-1$, $-2/5$; $\alpha=2/(5\pi^2)$, $\beta^{2,2}_{5,5}=7/(5\pi^2)$, $\beta_{4,4}=3/(8\pi^2)$ |
| repro_bg_dunce.py | 2408.03192 Ex. 3, 13, 15, 18, 21 | $\alpha_{\rm cap}=\pi[a_4([13]+[23])-a_3([14]+[24])+(a_1+a_2)[34]]/(8\psi^{3/2})$ $=(\pi/4)\det(G)^{-1}{\rm Pf}/\sqrt U$; $\alpha\wedge\alpha=0$ |

## Replays

| id | command (REPO root) | result | wall s | peak MB | check |
|---|---|---|---|---|---|
| lit_bg | `python3 subject/literature/repro_bg_dunce.py` | PASS | 0.4 | 70 | RESULT line: MATCH/PASS |
| lit_bitt | `python3 subject/literature/repro_bittleston_alpha.py` | PASS | 0.3 | 66 | RESULT line: MATCH/PASS |
| lit_op | `python3 subject/literature/repro_operatope_tritriangle.py` | PASS | 0.9 | 97 | RESULT line: MATCH/PASS |
| assemble_cl | `cd explore/physics/anomalies && python3 assemble_classical.py` | PASS | 34.4 | 93 | rc 0; last line: T_3 [zeta3] = ['0', '0']  fit consistent: True |
| casimirs | `cd explore/taxonomy/one-loop && python3 casimirs.py` | PASS | 1.0 | 66 | rc 0; last line: (d) all explicit checks: True |
| charges | `python3 code/holography/tests/test_charges.py` | PASS | 0.5 | <0.5 s sample | rc 0; last line: ok test_kmmr_low_order |
| cs5_heat | `cd notes/5d-cs-all-orders && python3 checks/heat_contacts/verify.py` | PASS | 3.7 | 123 | rc 0; last line: Original grounded-Laplacian probe: tree and fourteen marked components agree. |
| cs5_lie | `cd notes/5d-cs-all-orders && python3 verify_lie_classification.py` | PASS | 4.7 | 78 | rc 0; last line: } |
| cs5_paper | `cd notes/5d-cs-all-orders && python3 checks/paper_coefficients.py` | PASS | 0.5 | <0.5 s sample | rc 0; last line: } |
| dirichlet | `python3 code/tests/test_dirichlet.py` | PASS | 1.6 | 95 | rc 0; last line: OK |
| engine_sel | `HTK_FAST=1 python3 code/tests/test_engine.py test_catalog_counts test_tree_independence test_exterior_algebra_vs_determinant` | PASS | 1.0 | 90 | rc 0; last line: passed 3, failed 0 |
| enum | `python3 code/enumerate_graphs.py` | PASS | 2.1 | 62 | rc 0; last line: skeleton \|V\|=3 \|E\|=5, chain lengths [2, 2, 2, 2, 2], degrees [4, 3, 3, 2, 2, 2, 2, 2] \| (d |
| fans_closed | `cd explore/fans-ht/code && python3 check_closed_forms.py` | PASS | 0.5 | <0.5 s sample | rc 0; last line: n=10: (1,1) 1/141455160000 * pi^5   (2,0) 1/525631984238592000000 |
| fans_taylor | `cd explore/fans-ht/code && python3 check_taylor.py` | PASS | 6.8 | 117 | rc 0; last line: all Taylor checks passed |
| fans_v2 | `cd explore/fans-ht/verify && python3 v2_density.py 2 4` | PASS | 0.5 | <0.5 s sample | rc 0; last line: n=4: 0.1 s |
| fans_v3_rho | `cd explore/fans-ht/verify && python3 v3_rho.py` | PASS | 1.1 | 67 | rc 0; last line: (0.0 s) |
| fans_v5 | `cd explore/fans-ht/verify && python3 v5_closed_structure_taylor.py` | PASS | 17.7 | 194 | rc 0; last line: n=4 order 1: -sum_e z_e int g_end y_e = -pi**2*l1**2*lN**2*(20*l1*z_a1 + 10*l1*z_a2 + 4*l1 |
| fans_v7 | `cd explore/fans-ht/verify && python3 v7_d1_all_n.py` | PASS | 1.6 | 70 | rc 0; last line: n=7: (2,0) brute = (-1)^{n(n+1)/2} eq-1-40 = (-1)^{n(n+1)/2} J prod det(Phi_i,Phi_i+1) (ge |
| fm_tests | `cd explore/circuit-general/forest-moments && python3 tests_exact.py` | PASS | 4.2 | 106 | rc 0; last line: OK |
| forest_model | `python3 code/tests/test_forest_model.py` | PASS | 0.5 | <0.5 s sample | rc 0; last line: OK |
| forests_n3 | `cd explore/circuit-general/current-chambers/forests && python3 verify.py 3 2e6` | PASS | 3.2 | 342 | rc 0; last line: time 2.3s; directory untracked in git at 945b5c1 |
| four_mark | `cd explore/nonSP/verify && python3 four_mark_relations.py` | PASS | 0.5 | <0.5 s sample | rc 0; last line: K33 pairing ((0, 2), (1, 3)) row in nullspace [0, 0, -4] |
| full_ward | `cd explore/nonSP/verify/full_ward && python3 verify_identities.py` | PASS | 19.9 | 441 | rc 0; last line: all 60 Ward polynomials; nontrivial lower faces [41, 21, 22] |
| gkw_bitri | `cd explore/taxonomy/higher-order-completion/gkw-eq109 && python3 check_bitriangle.py` | PASS | 40.2 | 94 | rc 0; last line: rescaling: \|alpha ratio\|=1 => c_T^5=1 => c_T=1 (real); \|Gamma_C ratio\|=1 => \|c_H\|=1; then |
| gkw_eps2 | `cd explore/taxonomy/higher-order-completion/gkw-eq109 && python3 replay_repo_epsilon2.py` | PASS | 0.5 | <0.5 s sample | rc 0; last line: unequal-time controls: 9 |
| htd2_bitri | `cd explore/circuit-general/ht-d2 && python3 bitriangle_density.py` | PASS | 0.5 | <0.5 s sample | rc 0; last line: sources [['l0'], ['l1'], ['l2']] : D * U^(1/2) = l0*l2/(2*(t0*t2 + t0*t3 + t0*t4 + t1*t2 + |
| jacobi_ward | `cd explore/physics/anomalies/q2-insertion && python3 jacobi_ward.py` | PASS | 21.0 | 219 | rc 0; last line: The quartic zeta channel and all 22 five-slot Ward residuals vanish over the rationals. |
| known | `python3 code/tests/test_known.py` | PASS | 109.5 | 1752 | rc 0; last line: passed 16, failed 0 |
| ld_cartan | `cd explore/line-defects && python3 cartan_residue.py` | PASS | 0.5 | <0.5 s sample | rc 0; last line: (2, 1, -3) Tr_ad(X^4) = 1764 one ordered colour = -1764 C = -1/(8*period**3) |
| ld_chain | `cd explore/line-defects && python3 chain.py` | PASS | 0.5 | <0.5 s sample | rc 0; last line: grounded covariance, gauge box, three gravity boxes passed |
| ld_gauge | `cd explore/line-defects && python3 check_gauge.py` | PASS | 0.5 | <0.5 s sample | rc 0; last line: published transverse coefficients 3696 ordered longitudinal tests 25 |
| lifts_nf4 | `cd explore/taxonomy/qn-holomorphic && python3 a_run_lifts.py 4dN2 sl2 fund*4 4 2 --d2 --flavour 4 --flavsinglet` | FAIL | 1100.3 | 277 | killed at 1100 s; stdout lines 1–136 = a_lifts_4dN2_sl2_nf4_k4d2_singlet.log lines 1–136; line 137 not reached |
| lifts_nf4_last | `cd explore/taxonomy/qn-holomorphic && python3 a_run_lifts.py 4dN2 sl2 fund*4 4 2 --d2 --flavour 4 --flavsinglet --kmin 4 --only_d 2.0 --only_q 2.2.0.0.0.0` | PASS | 531.9 | 288 | sector lines = a_lifts_4dN2_sl2_nf4_k4d2_singlet.log lines 136–137 (528 s) |
| lifts_pure_k3 | `cd explore/taxonomy/qn-holomorphic && python3 run_lifts.py 4dN2 sl2 - 5 0 --kmin 3 --d2` | PASS | 2.1 | 97 | stdout = lifts_4dN2_sl2_pure_d0.log (timing lines excluded) |
| llc_forests | `cd explore/circuit-general/atlas && python3 check_llc_forests.py` | PASS | 2.6 | 121 | rc 0; last line: n=6: product forests (ordered A,B) 194, (unordered) 101; reducible by series-parallel + so |
| msym_v1 | `cd explore/msym-D8/verify && python3 v1_edge_vertex.py` | PASS | 1.1 | 69 | rc 0; last line: (d) d = 4: c_Omega i^d (2 pi)^d = 16*pi**4 |
| n2_norm | `cd explore/physics/3dN2-supercharge && python3 normalization.py` | PASS | 1.1 | 68 | rc 0; last line: t=['3/8', '4/5', '7/5', '7/9', '7/6'] lam=['3', '4', '1'] : (R/pi^3)^2 = 4, sign(R) = +1 ; |
| n4_llc | `cd explore/taxonomy/qn-holomorphic && python3 n4_llc_check.py` | PASS | 1.1 | 106 | rc 0; last line: b1 / a1 = -1   (LLC: -1) |
| nilp_n1sl3 | `cd explore/taxonomy/qn-holomorphic && python3 nilp_explicit.py 4dN1 sl3 fund 1 4 21 1` | PASS | 1.0 | 97 | stdout = a_nilp_4dN1_sl3_fund_anomalous.log (timing lines excluded) |
| nilp_n4 | `cd explore/taxonomy/qn-holomorphic && python3 nilp_explicit.py 4dN4 su2 - 3 3 3 1` | PASS | 15.7 | 115 | stdout = a_nilp_4dN4_su2.log (timing lines excluded) |
| norm_c4 | `cd explore/msym-D8/code && python3 norm_c4.py` | PASS | 0.5 | <0.5 s sample | rc 0; last line: (d) so(5): int dtheta (1/3!) f C C C == (1/2) f gamma c c : True |
| polygon | `cd explore/taxonomy/one-loop && python3 polygon.py` | PASS | 0.5 | <0.5 s sample | rc 0; last line: c_H = (-1)^H/H!: ['-1', '1/2', '-1/6', '1/24', '-1/120', '1/720', '-1/5040', '1/40320'] |
| polyreduce | `PYTHONPATH=$PYTHONPATH:$PWD/code python3 explore/circuit-general/atlas/test_polyreduce.py` | PASS | 1.1 | 100 | rc 0; last line: K4[1,1,2,2,2,2]b (with Y1) plan [('S', 7), ('S', 6), ('S', 2), ('S', 5), ('Y', 0), ('S', 1 |
| pta_verify | `cd explore/circuit-general/period-theorem-audit && python3 verify.py` | FAIL | 3.1 | 91 | rc 1: stored input hash of papers/I_circuits/sections/periods.tex changed; recomputed blocks equal checks.json |
| rgraphs | `cd explore/taxonomy/qn-holomorphic && python3 rgraphs.py` | PASS | 0.5 | <0.5 s sample | rc 0; last line: H=5 n=2 unicyclic 13 |
| s6_lift | `cd explore/twisted-holography-N4/finiteN_k2/threshold-quantum && python3 s6_exact_lift.py 2147483647 2147483629 4611686018427387847 4611686018427387817 4611686018427387787 4611686018427387761` | FAIL | 0.5 | <0.5 s sample | rc 1: needs cache O{m}_p{q}.pkl (s4_chain.py output), absent from REPO |
| sixd_signs | `cd explore/six-d-Q3/native-face-composition && python3 signs.py` | PASS | 1.0 | 21 | rc 0; last line: certificate sha256 95f0d66217ca477b54e78ede798d621e5e23850aa7db5cdc42eada49e2f8e4b8 |
| sl23 | `cd explore/physics/anomalies && python3 check_sl23.py` | PASS | 0.5 | <0.5 s sample | rc 0; last line: sl3: T_1/(tr x^2)^2 = 3/16, T_3/(tr x^2)^2 = -1/2560, zeta3 part 0 |
| spider_mom | `cd explore/circuit-general/current-chambers/spider && python3 verify_moments.py` | PASS | 12.5 | 147 | rc 0; last line: ALL MOMENT CHECKS PASSED; directory untracked in git at 945b5c1 |
| spider_pw | `cd explore/circuit-general/current-chambers/spider && python3 verify_pointwise.py` | PASS | 2.1 | 93 | rc 0; last line: ALL POINTWISE CHECKS PASSED; directory untracked in git at 945b5c1 |
| spider_struct | `cd explore/circuit-general/current-chambers/spider && python3 verify_structure.py` | PASS | 53.8 | 361 | rc 0; last line: ALL STRUCTURE CHECKS PASSED; directory untracked in git at 945b5c1 |
| star | `python3 code/tests/test_star.py` | PASS | 7.8 | 96 | rc 0; last line: all passed |
| supertrace | `cd explore/taxonomy/one-loop && python3 supertrace.py` | PASS | 0.5 | <0.5 s sample | rc 0; last line: remark: for k odd (H even) Tr_adj x^k = 0 for every g with invariant form; Tr_U x^k = 0 fo |
| tern_assoc | `cd explore/twisted-holography-N4/code && python3 ternary_associator.py` | PASS | 3.1 | 22 | rc 0; last line: Coefficient of contracted third ghost jets in the primitive: 1/72 |
| tern_prod | `cd explore/twisted-holography-N4/code && python3 ternary_product.py` | PASS | 4.2 | 23 | rc 0; last line: Two-loop Ward identity on 396 product and 63 source monomials. |
| tern_tree | `cd explore/twisted-holography-N4/code && python3 ternary_tree.py` | PASS | 0.5 | <0.5 s sample | rc 0; last line: Q0 of the ternary symbol has reduced coefficient -1/16384; all 4225 bulk pairs vanish. |
| topo_banana | `cd explore/circuit-general/topological && python3 t3_banana.py` | PASS | 28.2 | 40 | rc 0; last line: time 28.1s |
| topo_norm | `cd explore/circuit-general/topological && python3 t1_normalization.py` | PASS | 3.7 | 40 | rc 0; last line: total graphs 88, failures 0, bitriangle (3.56) True, time 3.2s |
| topo_rho2 | `cd explore/circuit-general/topological && python3 t1_rho_square.py` | PASS | 177.4 | 571 | rc 0; last line: summary: graphs True, P_n True, non-graphic True, hafnian identity True; time 176.8s |
| topo_van | `cd explore/circuit-general/topological && python3 t1_vanishing.py` | PASS | 14.1 | 41 | rc 0; last line: V1, V2 hold: True ; time 13.7s |
| v1_edge_forms | `cd deepen/normalization/verify && python3 v1_edge_forms.py` | PASS | 2.1 | 72 | rc 0; last line: P_WW (literal (22)) / P per component: {(3, 4): 4, (0, 4): 4, (0, 3): 4} |
| v3_sources | `cd explore/twoloop-universal/verify && python3 v3_sources.py` | PASS | 1.1 | 73 | rc 0; last line: time 0.4 s |
| v5_assembly | `cd deepen/normalization/verify && python3 v5_assembly_count.py` | PASS | 0.5 | 99 | rc 0; last line: catalog D=3 n=2: 2 tight graphs; max degree <= 3: [([2, 2, 2, 2, 3, 3], 4), ([2, 2, 2, 2, |
| validate_a | `PYTHONPATH=$PYTHONPATH:$PWD/code python3 explore/taxonomy/qn-holomorphic/validate_kernels.py a` | PASS | 0.5 | <0.5 s sample | rc 0; last line: n=6 ends (0, 6): I = (-1)^{n(n-1)/2} det^n/((n!)^3(n+1)) [7 monomials]: True |
| ward8d | `cd explore/taxonomy/8d-order-three && python3 ward.py` | PASS | 16.2 | 253 | rc 0; last line: dssdssdssdsss 26382 24848 |

## arXiv:2611.24160 (sources/LLC_main.tex)

| id | number | statement | REPO reproduction |
|---|---|---|---|
| A1 | eq-sum-spinor-conventions (eq, l.143) | $\partial/\partial x^{a\dot a}=-\tfrac12\partial_{a\dot a}$, $\epsilon^{\dot+\dot-}=1$, $\Omega=2dx^{+\dot+}\wedge dx^{+\dot-}$ | inapplicable (convention) |
| A2 | local-ch9-common-action, eq-sum-interaction-density (l.154,165) = eq-B-10 (l.1275); eq-B-8, eq-BV-free-action, eq-B-11, eq-B-12 | twisted BV action; vertices $bcc$, $c\gamma\beta$, $\bar W(\gamma,w)$ | inapplicable (defines the model) |
| A3 | eq-sum-Q-expansion (l.171) = eq-1-1 (eq, l.1854), Def b-00153 | $Q=Q_0+\sum_n\hbar^nQ_n$, $Q_n\mathcal O=\frac1{(n+1)!}\{\mathcal I,\dots,\mathcal I,\mathcal O\}$ | inapplicable (definition) |
| A4 | eq-sum-Q0-explicit (l.176) = eq-B-15 (l.1508); local-ch9-su-action (l.195) | $Q_0$ on letters; $\mathcal N=4$: $Q_0C=\frac i2C^A{}_{BC}C^BC^C$ | not reproduced |
| A15 | finding (I) (l.422) | LS: 12 $d_2$ pairs through level 22; $\beta$-def.: 1 $d_2$ pair at level 21 | not reproduced |
| A16 | finding (II) (l.424) | $d_1\ne0$ in 16 $SO(7)$ + 1 $SO(9)$ sectors (≤22), $SO(11)$ level 26; $Sp(3),Sp(4)$ $d_1=0$ | not reproduced |
| A17 | finding (III) (l.426) | $SU(3)$ threshold 24 ($X_7^a$, $n_\pm=2$); $SU(4)$ threshold 28; none for $SU(5)$–$SU(15)$ | not reproduced |
| A18 | finding (IV) (l.428) | X40: $H_Q=H_{QC}=8$ vs graviton dim 7; $X_7$: 26 vs 25 | not reproduced |
| A20 | charge tuples printed in tab-census-overview, local-ch9-su-classes, local-ch9-sosp-classes | 21 tuples $(E;R_I;J_L,J_R)$ and levels, e.g. $(4,4,4;0,0)_7\mapsto(\frac{19}2;\frac32^3;\frac52,0)$, level 24 | not reproduced |
| A21 | tab-census-overview (Table, l.450) | thresholds and lift counts per theory | not reproduced |
| A22 | tab-su-frontier (Table, l.503) | no trace relation for $2(E+J_L)\le2N+1$; scans complete through 33, 30, 28, 28, 30, 31/33/34, 36 | not reproduced |
| A23 | local-ch9-su-classes (Table, l.530), row $\mathcal O_0$ | $SU(2)$ $(4,4,4;0,0)_7$, level 24: completion closed through $\hbar^4$; survives $[\mathbb Q]$ | not reproduced · replay FAIL: rc 1: needs cache O{m}_p{q}.pkl (s4_chain.py output), absent from REPO |
| A24 | local-ch9-su-classes, row $\mathcal O_1$ (l.~540) | $(6,6,6;0,0)_9$, level 36: $d_1\ne0$ $[p,p']$ | not reproduced |
| A25 | local-ch9-su-classes, rows P39, X40, $X_7^a$ + partner $(0,0,0;5,5)_7$, $F_1$, $(5,4,4;1,1)_{10}$, $(7,4,4;1,0)_{11}$, $(6,4,4;1,1)_{11}$, $(7,5,4;1,0)_{11}$, $B_1$ | $H_Q$, $H_{QC}$, $f$, $d_r$ data, $R_k\in\mathrm{im}\,Q_0$ | not reproduced |
| A26 | local-ch9-su-classes, $SU(4)$ row | $(4,2,2;2,2)_9$: $f=1$ $[\mathbb Q]$, $C$-odd; $d_1$ from all 453 classes of $(5,3,3;1,1)_9$ has rank 0 | not reproduced |
| A27 | local-ch9-sosp-classes (Table, l.571) | $SO(5)$ $(3,2,2;1,1)_7$ $f=1$; $SO(7)$ rk $d_1=1$; $Sp(3)$ $(5,0,0;3,3)_9$ $H_Q=1,H_{QC}=0$; $SO(9)$ $H_Q=6$; $SO(11)$ $H_Q=23$ | not reproduced |
| A28 | text after local-ch9-sosp-classes (l.~590) | $SO(2N+1)$ threshold $(2N-3,3,3;0,0)_{2N+2}$, $E=\frac{4N+5}2$, $N=3,4,5$ | not reproduced |
| A29 | tab-sosp-sduality (Table, l.596) | discrepant counts $2,2,6,7^*,12$; $d_1\ne0$ counts $1,1,3,4^*,7$ (sum 16); $SO(9)$: $0,0,0,0,2$ / 1 | not reproduced |
| A30 | local-ch9-g2-gram-class (l.616) | $\det=\frac16\epsilon\epsilon\,\mathrm{tr}\,\mathrm{tr}\,\mathrm{tr}$; $\dim C^6=4$, rk $Q_0=3$, $H_Q=1$, $H_{QC}=0$ | not reproduced |
| A31 | local-ch9-g2-results (l.623) | totals 2075 and 170 at level 23 | not reproduced |
| A32 | local-ch9-ls-action (l.628) | $\rho=12345/678$, $h_e=4321/97$; 53 $d_1$ pairs, 12 $d_2$ pairs | not reproduced |
| A33 | LS selection rule (unlabelled, l.636) | conserved $\Theta$ and $c=\theta_2+2\theta_3\bmod3$ | not reproduced |
| A34 | local-ch9-ls-fortuity (Table, l.640) | $h$, stable $h$, $f$, rk $d_2$ for $P_{14}$–$P_{21}$ | not reproduced |
| A35 | local-ch9-ls-lifts (Table, l.667) | 12 $d_2$ lift rows | not reproduced |
| A36 | local-ch9-ls-first-pages (l.699) | $P_{14}$: $5\xrightarrow{3}2\xrightarrow{1}1$; $Q_2\mathcal O_0=0$ | not reproduced |
| A37 | local-ch9-beta-first-lift (l.719) | rk $d_2=1$, $(5,2,2;1,0)_8\to(3,0,0;3,2)_7$; $\dim\mathrm{BPS}_\hbar=4$ | not reproduced |
| A38 | local-ch9-quiver-couplings, -results (l.734,742) | $\kappa$-independence; 61/43 blocks; 37 and 26 $d_2$ candidates | not reproduced |
| A39 | local-ch9-sqcd-results (l.766), $SU(2)$ | $\mathcal N=2$ $SU(2)$, $N_f=4$: $d_1=0$, $d_2$ rank 0 | reproduced (stored log replayed in two runs) · `explore/taxonomy/qn-holomorphic/REPORT.md:46; a_lifts_4dN2_sl2_nf4_*.log` · [lifts_nf4] FAIL · [lifts_nf4_last] PASS · lines 1–136 by [lifts_nf4], lines 136–137 by [lifts_nf4_last]; all d_1, d_2 ranks 0 |
| A40 | local-ch9-sqcd-results, counts | $SU(2)$: 42 $d_2$ candidates; $SU(3)$: 8 sectors, 13 candidates | not reproduced |
| A41 | local-ch9-mass-ir-potential (l.788) | $W_{IR}=\frac1{2M}(\ldots)$, $\gamma^1\gamma^2\gamma^1\gamma^2$ term | not reproduced |
| A42 | local-ch9-mass-classes, -census (l.798,815) | classes $w^2$, $\mathcal O_7$, $\mathcal O_{16}$; 5 census rows | not reproduced |
| A43 | local-ch9-sqed-source (l.850) | $\dim\ker=18$, $\dim\mathrm{im}=17$, $H=1$ | not reproduced |
| A44 | local-ch9-sqed-d1 (l.858) | $d_1=0$; rank $394\to395$ $[\mathbb Q]$ | not reproduced |
| A45 | local-ch9-sqed-lift (l.862) | $d_2=-2(ig)^2y^4/(m^2(64\pi^2)^2)[\partial(\gamma_+\gamma_-)\partial^2(\gamma_+\gamma_-)\partial^2(\gamma_+\gamma_-)]$ | not reproduced |
| A46 | local-ch9-higher-lifts (Table, l.877), pure $\mathcal N=2$ $SU(2)$ lowest row | $(10;0,0;-5)_{-2}$: rk $d_2=1$ | `explore/taxonomy/qn-holomorphic/REPORT.md:45; lifts_4dN2_sl2_pure_d0.log` · [lifts_pure_k3] PASS · arguments inferred from the log header. REPO sector $\{b,\beta_\Phi^3,\gamma_\Phi\}$, $d=0$ |
| A47 | local-ch9-higher-lifts, other rows | SQED 2/3/4-loop; $\mathcal N=2$ $SU(2)$, $SU(3)$, singlet-deformed lifts | not reproduced |
| A48 | text after local-ch9-higher-lifts (l.~880–918) | 4-loop lift certified on 106,587 monomials; pure $SU(2)$ $d_2\ne0$ in 12 blocks (5 over $\mathbb Q$); singlet: 7 blocks, $d_3$ at weights 13, 14 | not reproduced |
| A49 | Introduction (l.130–134) | no 2-loop lift in the $\mathcal N=4$ sectors tested; SQED 2/3/4-loop and $\mathcal N=2$ $SU(2),SU(3)$ 2/3-loop lifts exist | not reproduced |
| A50 | tab-sum-dictionary (Table, l.942) | $y_e$ = current, $\lambda_v$ = injection, $t_e$ = resistance | inapplicable (dictionary of definitions) |
| A53 | tab-sum-complexity (Table, l.1060), fan row | fan has $F_{2n+2}$ spanning trees; density on $(0,1)^{2n-2}\times\Delta^2$; $O(n)$ operations per term | `explore/fans-ht/verify/logs/v3_rho.log:2-11` · [fans_v3_rho] PASS · indirect, $n=2,4,6$: $\lvert\det[B^T;C_\triangle]\rvert=8,55,377=F_6,F_{10},F_{14}$, and #terms(Pf) is the same (det = ±#trees, code/tests/test_engine.py:75). Agent scratch: matrix-tree count $=F_{2n+2}$ for $n=1..10$ |
| A55 | b-00904 (Table, l.1145) | $(S_{BV},u)=av$: $a=-2,-1,-i\sqrt2,i\sqrt2$ | not reproduced |
| A56 | eq-B-5, b-00919 (l.1176,1248) | $\Omega\wedge dx^{-\dot+}\wedge dx^{-\dot-}=-8\,d^4x_E$ | not reproduced |
| A57 | eq-B-7 (l.1229) | $c=c_{gh}-2\bar\theta_{\dot a}V_-^{\dot a}+2i\bar\theta\bar\theta\lambda_-$ and analogues | not reproduced |
| A58 | eq-B-13 (l.1308) | $\beta^{(0)}=\bar F^\ddagger-\frac i{\sqrt2}\psi_+$, $b^{(0)}=-\frac i2\lambda^\ddagger+\frac14f_{++}$ | not reproduced |
| A59 | Prop b-00159, eq-field-form-dictionary (l.1318) | component coefficients $-\frac12,\frac i4,-\frac1{2\sqrt2},\frac18$ | not reproduced |
| A60 | footnote-16--eq3.4, b-00931 (l.1343,1356) | $w=\frac12\partial c$; $-\frac14ww=-\frac1{16}\partial(c\partial c)$ | not reproduced |
| A61 | eq-CY-component-equations … eq-CY-completion-images (l.1367–1394) | BV completion of Chang–Yin letters | not reproduced |
| A62 | eq-B-14 (l.1407) | factors $i\sqrt2$, 4, 2 | not reproduced |
| A63 | eq-ordered-scalar-variation … eq-CY-gaugino-transferred (l.1428–1492) | transferred variations | not reproduced |
| A64 | eq-B-20, eq-B-21 (l.1525,1543) | $\bar\partial$-homotopy, Wick derivatives | not reproduced |
| A65 | eq-C-quadratic-action, eq-A-20, eq-dbar-star (l.1556–1579) | $H=-\frac12\delta^{\mu\nu}\partial_\mu\partial_\nu$ | not reproduced |
| A66 | eq-C-proper-time-inverse, eq-C-heat-spatial (l.1594,1601) | $[K_t]_\Omega=-\frac{e^{-\lvert x\rvert^2/2t}}{32\pi^2t^2}dx^{-\dot+}\wedge dx^{-\dot-}$, $\int\Omega\wedge[K_t]_\Omega=1$ | not reproduced |
| A67 | eq-C-heat-homotopy, eq-C-free-two-point (l.1607,1618) | $\langle c^Ab_B\rangle=\hbar\delta^A_B[P]_\Omega$, $\langle\gamma\beta\rangle=-\hbar[P]_\Omega$ | not reproduced |
| A68 | eq-C-contact-boundary … eq-C-RG-correlator (l.1630–1738) | formal QME, Ward and RG identities | inapplicable (formal identities, no numbers) |
| A69 | Def b-00151, eq-A-28 (l.1798) | brackets with Koszul signs | inapplicable (definition) |
| A70 | eq-W-fibre-explicit, eq-W-jet-edge (l.1819,1826) | $W=-2\delta\,\partial F/\partial z_e$ | not reproduced |
| A71 | eq-D-lambda (l.1869) | $\lambda\mapsto-\frac12\partial$ | not reproduced |
| A72 | eq-1-7 (l.1905) with eq-C-heat-edge-cut (l.1757), eq-UV-boundary (l.1925), Prop b-00169 / eq-C-current-delta-integral (l.1876) | $\mathcal I_\Gamma=(-8\pi^2)^n\lim\sum_j(-1)^{j-1}\int\ldots$; reordering sign $(-1)^n$ | `explore/msym-D8/code/norm_c4.log; code/htk/CONVENTIONS.md:77` · [norm_c4] PASS · sign chain only ($d=2$, $n=1..8$). Constants $-1/(8\pi^2)$, $-8\pi^2$ are taken from the source |
| A73 | eq-C-explicit-propagator (l.1932) | $[P]_\Omega=-\frac{(x_v-x_w)^-d(x_v-x_w)^-}{32\pi^2}\int_\varepsilon^L\frac{dt}{t^3}e^{-\ldots/2t}$ | not reproduced |
| A74 | eq-1-8, eq-C-current-Jacobian (l.1938,1943) | $y_e=(x_{e(0)}-x_{e(1)})^-/(2t_e)$; $[K]-dt\wedge[\bar\partial^*K]=-\frac{1}{8\pi^2}e^{-y(x+z)}d^2y_e$ | not reproduced |
| A75 | constant before eq-kernel-current-form (l.1947) | $(-1)^n(-8\pi^2)^n(-\frac1{8\pi^2})^{2n+1}=-\frac1{(8\pi^2)^{n+1}}$ | not reproduced |
| A76 | after eq-C-fourier-exponent (l.1971–1979) | $2(2\pi i)^2=-8\pi^2$; $-\frac{(-8\pi^2)^{n+1}}{(8\pi^2)^{n+1}}=(-1)^n$ | not reproduced |
| A77 | eq-1-9 (l.1973), eq-C-oriented-cycle (l.1889), eq-C-projective-times = eq-sum-kirchhoff-laws (l.930) | KCL $\sum_{e(0)=v}y_e-\sum_{e(1)=v}y_e=\lambda_v$; KVL $\sum_C\pm t_ey_e=0$ | inapplicable (defining laws implemented in htk.brute) |
| A78 | eq-operatope (l.1983) = eq-sum-operatope-def (l.923) | $\mathcal I_\Gamma=\int_{y\in\Delta_\Gamma,\,\mathrm{KCL}}e^{-\sum y_ez_e}\bigwedge_{e\notin T}(-d^2y_e)$, independent of $T$ | `code/htk/CONVENTIONS.md:73; code/tests/test_engine.py:61,82` · [engine_sel] PASS · htk $K$ is this integral up to $(-1)^{n(n+1)/2}$. The identification is confirmed through #91–#99 |
| A79 | Lemma b-00180, eq-1-12 (l.2010) | nonzero graph has $\lvert I\rvert=2\lvert V\rvert-3$ | not reproduced |
| A80 | Lemma b-00194 (l.2033) | $\lvert I_S\rvert\le2\lvert V_S\rvert-3$ for every $S\subseteq\Gamma$ | not reproduced |
| A81 | Cor b-00188, eq-1-13 (l.2068–2078) | no self-loops or parallel edges; $[P(x+z)]\wedge[P(x+z')]=0$ | not reproduced |
| A82 | Lemma b-00207, eq-1-11 (l.2091) | $\lvert V\rvert=n+2$, $\lvert I\rvert=2n+1$, loops $=n$ | not reproduced |
| A83 | Prop b-00210 (l.2103) | cubic vertices ⇒ the only nonzero $Q_n$ graph is the fan | `explore/taxonomy/qn-holomorphic/rgraphs.log:2-5` · [rgraphs] PASS · partial: $H=2$, $n=1..4$; enumeration gives 1 graph with $\sum1/\lvert\mathrm{Aut}\rvert=\frac12$. Unicyclic graphs not enumerated |
| A84 | Lemma b-00213, eq-cubiccount (l.2118–2128) | $\deg\mathcal O=n+1$; $\#\mathrm{src}\le3(n+1)-2(2n+1-\deg\mathcal O)$ | not reproduced |
| A85 | Lemma b-00217 (l.2136) | no cycle among interaction vertices | not reproduced |
| A86 | Cor b-00222 (l.2147) | renormalizable $\mathcal N=1$: every nonzero $Q_n$ graph is a cubic fan | not reproduced |
| A87 | Prop b-00225, Lemma local-3f6d7139…, Lemma b-00228, eq-1-15, eq-antifield-loss (l.2155–2196) | ≤1 $\bar W$ vertex; ≥$n$ internal edges; $\#(b,\beta)_{\rm out}=\#(b,\beta)_{\mathcal O}-n-\#\bar W$ | not reproduced |
| A88 | Cor b-00235 (l.2199) = Thm b-00096 / eq-sum-finite (l.324) | $Q_n\mathcal O=0$ for $n>\#(b,\beta)$; $\bar W$ terms vanish for $n+1>\#(b,\beta)$ | not reproduced |
| A89 | Prop b-00240, eq-superpotential-spokes, eq-1-16 (l.2205–2222) | one $\bar W$ vertex ⇒ $\deg\mathcal O=n+1$; $\sum\ell_i=n$, $\ell_i\ge1$, $\deg\bar W\ge a+1$ | not reproduced |
| A90 | Remark b-00246, Cor b-00247 (l.2225–2227) | ≤2 arms ⇒ fan; $\deg\bar W\le3$ ⇒ fan; otherwise spider | not reproduced |
| A91 | eq-1-37 (l.2249) = eq-sum-integration-domain (l.226) | $0<r_j<1$ for $j\le2n-2$; $(r_{2n-1},r_{2n})\in\Delta^2$ | `code/htk/CONVENTIONS.md:156; code/tests/test_known.py:72` · [known] PASS · chart of the htk tests (map in header) |
| A92 | eq-1-40 (l.2253) | general-source fan density (sources on all path vertices) | `code/tests/test_known.py:125; explore/fans-ht/verify/logs/v7_d1_all_n.log; explore/twoloop-universal/verify/VERIFY.md:79-83` · [known] PASS · [v3_sources] PASS · [fans_v7] PASS · htk $n=1..4$; brute Kirchhoff $n=1..7$; $n=2$ integral $-\frac1{24}[l_1,l_3+2l_2][l_3,l_1+2l_2]$, $I^{S1}=-K$ |
| A93 | eq-1-38 (l.2268) | path currents are polynomial in $r$ | `test_known.py:125; fans-ht v7; explore/fans-ht/code/check_taylor.py:53-76` · [known] PASS · [fans_taylor] PASS · equal to Kirchhoff currents |
| A94 | eq-1-39 (l.2282) | spoke currents by conservation | `test_known.py:125; fans-ht v7` · [known] PASS · [v3_sources] PASS · [fans_v7] PASS |
| A95 | eq-1-41 (l.2291) = eq-sum-fan-kernel-explicit (l.1021) | $(\lambda_1\lambda_{n+1})^n\prod_{j<n}r_{2j-1}^{n-j}r_{2j}(1-r_{2j})^{j-1}r_{2n}^{n-1}$ | `test_known.py:95,115; explore/fans-ht/code/check_closed_forms.py; fans-ht/VERIFY.md:150` · [known] PASS · [fans_closed] PASS · symbolic $n=1..12$; brute endpoint $n=1..8$ |
| A96 | eq-1-42 (l.2304) (value of eq-sum-Qnzero) | $\mathcal I(\lambda;0)=(\lambda_1\lambda_{n+1})^n/((n!)^3(n+1))$ | `test_known.py:95; qn-holomorphic/REPORT.md:42; fans-ht/verify/logs/v5_closed_structure_taylor.log; explore/taxonomy/one-loop/REPORT.md:25` · [known] PASS · [fans_v5] PASS · [validate_a] PASS · htk $n=1..3$; kernels $n=1..6$; integral $n=1..30$. qn-holomorphic writes the sign as $(-1)^{n(n-1)/2}$ in its own labelling |
| A97 | eq-triangle-current, b-00267, eq-1-25 (l.2324–2337) | $-dy\wedge dy=(\lambda_1\lambda_2)dr_1\wedge dr_2$; $\mathcal I_\triangle=(\lambda_1\lambda_2)\int_{\Delta^2}e^{-\sum yz}$ | `test_known.py:125 ($n=1$); one-loop/REPORT.md:25` · [known] PASS · [polygon] PASS · triangle $I^{S1}=+\Delta/2$ |
| A98 | after eq-1-25 (l.2343) | $\int_{\Delta^2}r_1^ir_2^j=\frac{i!j!}{(i+j+2)!}$ | `code/tests/test_dirichlet.py:30-38,134` · [dirichlet] PASS · checked against exact cubature |
| A99 | eq-1-46 (l.2344) | $\mathcal I_\triangle=(\lambda_1\lambda_2)e^{\ldots}\sum_{i,j}\frac{[-\lambda_1Z]^i[\lambda_2Z]^j}{(i+j+2)!}$ | `test_known.py:166` · [known] PASS · orders 0..3 |
| A100 | eq-B-series-derivation, eq-1-64 (l.2371,2380) | series move: $(t_{vu},t_{vw})=(a_1,a_2)R$, $\lambda_u\mathrel{+}=a_2\lambda_v$, $\lambda_w\mathrel{+}=a_1\lambda_v$ | `explore/circuit-general/atlas/REPORT.md:22-31; test_polyreduce.log` · [polyreduce] PASS · reconstructed currents equal htk.brute currents |
| A101 | eq-B-parallel-derivation, eq-1-63 (l.2396,2405) | parallel merge: $t_i=T/w_i$, $y_i=w_iY$, $\sum w_i=1$ | `as #100` · [polyreduce] PASS |
| A102 | Thm b-01142, eq-kernel-series-parallel, b-01151 (l.2422–2487) | $y_{uw}=r_2y^{\rm red}_{uw}$, $y_{vu}=r_1\lambda_v-(1-r_2)y^{\rm red}_{uw}$; kernel recursion | `atlas/test_polyreduce.py:3-4 (fan(3) at D=2 = htk spred); fans via #92–#96` · [polyreduce] PASS · non-fan Laman graphs not tested at D=2. CANDIDATE to extend |
| A103 | footnote at l.2479 | $d(\frac{t_{vu}}{t_{uw}})\wedge d(\frac{t_{vw}}{t_{uw}})=-\frac{r_2}{(1-r_2)^3}dr_1\wedge dr_2$; the map reverses orientation | not reproduced |
| A104 | Prop local-d52b533c…, eq-fan-local-ratios, eq-fan-source-transfer, eq-fan-step-currents, b-00282 (l.2492–2533) | $r_{2i-1}=B_i/(a_i+B_i)$, $r_{2i}=(a_i+B_i)/(a_i+B_i+b_{i+1})$; transferred sources; step currents | `explore/fans-ht/verify/vlib.py:374-397; test_known.py:72; v7 log` · [fans_v7] PASS · REPO's own inversion (fans-ht/VERIFY.md:19); $n=1..7$ |
| A105 | eq-B-fan-first-cycle, eq-B-fan-general-fractions, eq-fan-operator-product, eq-B-fan-second-merge (l.2559–2593) | $\lambda^{\rm red}$ after the first cycle; fractions; product of kernel factors | `explore/fans-ht/verify/v2_density.py:110; test_known.py:125` · [fans_v2] PASS |
| A106 | eq-fan-output-translation, eq-fan-output-points (l.2606,2612) = eq-sum-N4-points (l.231) | $\sum_jy_{j,n+2}z_j=\lambda_1x_1(r,z)+\lambda_{n+1}x_{n+1}(r,z)$, explicit $x_1,x_{n+1}$ | not reproduced |
| A107 | eq-1-44 (l.2634) | $\int\prod r_j^{m_j}=\frac{m_{2n-1}!m_{2n}!}{(m_{2n-1}+m_{2n}+2)!}\prod_{j\le2n-2}\frac1{m_j+1}$ | `code/tests/test_dirichlet.py:85,134` · [dirichlet] PASS · intervals × $\Delta^2$ via htk.dirichlet.monomial_integral |
| A108 | after eq-1-44 (l.2637–2648) | $\int_0^1r(1-r)^{j-1}=\frac1{j(j+1)}$; $\frac1{n!}\frac1{(n-1)!n!}\frac1{n(n+1)}=\frac1{(n!)^3(n+1)}$ | `fans-ht/verify/logs/v5_closed_structure_taylor.log` · [fans_v5] PASS · through the integral, $n=1..30$ |
| A109 | exponent decomposition (unlabelled, l.~2652) | $-\sum_ey_ez_e=-\lambda_1z_{1,n+2}-\lambda_{n+1}z_{n+1,n+2}-\sum_iy_{i,i+1}(z_{i,i+1}+z_{i+1,n+2}-z_{i,n+2})$ | `explore/fans-ht/code/check_taylor.py:53-76` · [fans_taylor] PASS · T1, $n=2,4,6$ |
| A110 | eq-fan-full-taylor (l.2659) = eq-sum-N4-coeff (l.280) | every Taylor coefficient as a finite factorial sum; $m=0$ term gives eq-1-42 | `explore/fans-ht/code/check_taylor.py:144-168` · [fans_taylor] PASS · T4: $n=2,3$, orders 0..2, against direct integration of eq-1-41. Implemented in threshold-quantum/qn.py:26-40. CANDIDATE for larger $n$ and order |
| B1 | eq-2-16 (6.1) | $Q_1=-\frac1{64\pi^2}\int_\Delta d^2r\,d^3\theta\,d^4z_1d^4z_2\,C_{ARD}C_{BRE}\partial C^D(x+(1-r_1)z_1+r_1z_2)\partial C^E(x+r_2z_1+(1-r_2)z_2)\delta_A\delta_B$ | reproduced (partial) · `explore/taxonomy/qn-holomorphic/n4_llc_check.log:5-7; explore/twisted-holography-N4/README.md:2052-2056` · [n4_llc] PASS · [tern_tree] PASS · only normalization relative to Q_0 and Q_2 is checked; displaced averages ⟨1−r_1⟩=2/3, ⟨r_2⟩=1/3 |
| B2 | after eq-2-16, l.2710 | Q_1(AB), no derivatives: 2 equal cross-contractions × area(Δ)=1/2 | `code/tests/test_known.py:95-97; explore/circuit-general/current-chambers/spider/verify_moments.log:2` · [known] PASS · [spider_mom] PASS · kernel ½⟨λ_1,λ_2⟩ |
| B3 | eq-2-29 (6.2) | $Q_1(AB)-(Q_1A)B\mp A\,Q_1B=-\frac1{64\pi^2}\int d^3\theta\,C_{XRD}C_{YRE}\partial C^D\partial C^E\,\frac{\delta A}{\delta C^X}\frac{\delta B}{\delta C^Y}$ | reproduced (instance) · `explore/twisted-holography-N4/code/ternary_product.py:389-391` · [tern_prod] PASS · SU(2) gravitons; checked as 4·Q_0O_1=−Q_1(G_1G_2G_3) |
| B4 | eq-2-40 (6.4) | $\sum_k\frac{\hbar^{k-2}}{k!}\{\mathcal I^k\}=\sum_n\frac{\hbar^n}{n+2}Q_n\mathcal I=0$ | not reproduced |
| B5 | eq-nilpotence (6.5) | Q_0^2=0,\ \{Q_0,Q_1\}=0,\ Q_0Q_2+Q_1^2+Q_2Q_0=0,\ Q_0Q_3+Q_1Q_2+Q_2Q_1+Q_3Q_0=0 | reproduced (instance) · `explore/taxonomy/qn-holomorphic/a_nilp_4dN4_su2.log:1-11; explore/twisted-holography-N4/README.md:2058` · [nilp_n4] PASS · [tern_tree] PASS · 4d N=4 su(2), orders 1–3, mod 2^31−1, κ=1/2 forced; SU(2): Q_1²O_0=−Q_0Q_2O_0 on 168 coefficients, exact |
| B6 | eq-2-41 (6.8) | $\mathrm{Tr}_R(t_A\{t_B,t_C\})=0$ | reproduced (converse instance) · `explore/taxonomy/qn-holomorphic/a_nilp_4dN1_sl3_fund_anomalous.log:3; explore/taxonomy/qn-holomorphic/REPORT.md:69` · [nilp_n1sl3] PASS · sl3+fund: {Q_0,Q̂_1}≠0; obstruction 2(tr_adj−tr_R)X³ |
| B7 | b-00468 (6.9) | $Q_n\mathcal I=0\ \forall n$ | not reproduced |
| B8 | after b-00468, l.2794 | $\mathcal I_\triangle=\tfrac12$ | `code/tests/test_known.py:95` · [known] PASS · eq-1-42 at n=1 |
| B9 | b-00478 (6.10) | $Q_1\mathcal I=\frac{ig^3}{128\pi^2}\mathrm{Tr}_R(t_A\{t_B,t_C\})c^A\partial c^B\partial c^C$ | not reproduced |
| B10 | after b-00478, l.2808 | $antifield count \le1-n<0\Rightarrow Q_{n\ge2}\mathcal I=0$ | not reproduced |
| B11 | eq-chain (6.13) | $\mathbf Q(A\star B)=(\mathbf QA)\star B+(-1)^{\|A\|}A\star\mathbf QB$ | reproduced (instance) · `explore/twisted-holography-N4/code/ternary_product.py:382-407; explore/twisted-holography-N4/README.md:2080` · [tern_prod] PASS · Q_0O_1=−Q_1O_0, Q_0O_2=−Q_1O_1−Q_2O_0, Q_1O_2=0; SU(2), 3 gravitons |
| B12 | eq-2-55 (6.17), eq-2-32 (6.18), eq-2-33 (6.19) | $O_1=A_1B_0+A_0B_1+\{\mathcal I,A_0,B_0\},\ O_2=\dots$ | reproduced (instance) · `ternary_product.py:304-311,401-407` · [tern_prod] PASS · inputs with A_{≥1}=B_{≥1}=0 |
| B13 | eq-ring-associativity (6.20) | $(A\star B)\star C=A\star(B\star C)\ \text{in}\ \mathrm{BPS}_\hbar$ | reproduced (instance) · `explore/twisted-holography-N4/code/ternary_associator.py:83-103; explore/twisted-holography-N4/README.md:2084` · [tern_assoc] PASS · explicit primitive with 72, 315, 6 monomials at ħ¹, ħ², ħ³ |
| B14 | eq-ring-commutativity (6.21) | $A\star B=(-1)^{\|A\|\|B\|}B\star A\ \text{(cohomology)}$ | not reproduced |
| B15 | eq-ring-unit (6.22) | $1\star A=A;\ \text{unit graphs violate } 2n\le2(n+1)-3$ | not reproduced |
| B16 | eq-ring-root-contractions (6.24) | signs (-1)^{\|A\|},\ (-1)^{\|D\|+1} | not reproduced |
| B17 | eq-ring-parallel-channel (6.25) | parallel-mark channel =0 | not reproduced |
| B18 | after eq-ring-twisted-jacobi, l.2944 | $ternary graphs\|V\|=n+3,\ \|I\|=2n+3,\ \text{loop order } n+1$ | not reproduced |
| B19 | after eq-ring-common-root-homotopy, l.3001 | $2n+1 physical contractions vs \le n antifields ⇒ termination$ | not reproduced |
| B20 | eq-2-31 (6.28) | $[\hbar^n](A\star B)=\frac{(-1)^n}{n!(8\pi^2)^n}\sum_\Gamma\int\dots,\ \|V\|=n+2,\|I\|=2n+1,\ n\ \text{chords}$ | not reproduced |
| B21 | local-ch8-finite-product-bound (6.30) | $[\hbar^n](A\star B)=0\ \text{for}\ n>\#_{b,\beta}(A)+\#_{b,\beta}(B)$ | reproduced (instance) · `explore/twisted-holography-N4/README.md:2080,2088` · [tern_prod] PASS · 3 gravitons: β counts in O_1 ≤ 2, in O_2 ≤ 1; terminates at ħ³ |
| B22 | eq-2-34 (6.31) | $[\hbar](A\star B)=\frac{i\hbar}{32\pi^2}\int_\Delta d^3\theta\,C\,\partial\tfrac{\delta A}{\delta C}\tfrac{\delta B}{\delta C}$ | reproduced (instance) · `ternary_product.py:110-136,153-158` · [tern_prod] PASS · moments 1/2; derivative transfer 1/6, −1/6, 2/6, 1/6; normalization tied by the Ward check of row 3 |
| B23 | after eq-2-34, l.3096 | $\frac{i\hbar}{64\pi^2}\int d^3\theta\,C_X{}^{YZ}\dots\ \text{(no derivatives)}$ | reproduced (instance) · `ternary_product.py:131` · [tern_prod] PASS |
| B24 | eq-productedges (6.32) | 3 Laman graphs (13,14,23,24,34),(12,13,23,24,34),(12,14,23,24,34) | reproduced (count) · `code/tests/test_forest_model.py:27` · [forest_model] PASS · count 3 at n=2; edge lists not compared |
| B25 | eq-product2A (6.33) | $\frac{\hbar^2}{2(32\pi^2)^2}\!\int(1-r_2-r_4);\ +\frac{\hbar^2}{(32\pi^2)^2}\!\int r_2(1-r_1)(1-r_3-r_4);\ -\frac{\hbar^2}{(32\pi^2)^2}\!\int r_1r_2r_4$ | reproduced (instance) · `ternary_product.py:192-235,401-407` · [tern_prod] PASS · cited there by the old label "(2-37)"; zero input jets, integrated weights; the sign remark on the direct fan (l.375-377) is about the igc↔c convention and does not claim an LLC error |
| B26 | eq-ring-propagator-residue (6.39) | $[P]_\Omega=-\frac{x^-dx^-}{8\pi^2\|x\|^4};\ \lim_{\varepsilon\to0}[1-(1+\tfrac{r^2}{2\varepsilon})e^{-r^2/2\varepsilon}]=1$ | not reproduced |
| B27 | eq-ring-descendant (6.37) | $descendant factor \tfrac14$ | not reproduced |
| B28 | eq-normal-ordering-J (6.43) | $\hbar^{2n+1}/(\hbar\,n!\,\hbar^n)=\hbar^n/n!$ | not reproduced |
| B29 | eq-ring-scalar-associator (6.46); l.3309, l.3319 | $\frac{\hbar}{64\pi^2}\dots;\ \{\mathcal I,A,D\}=\frac g{64\pi^2}C_{EX}{}^Y\partial c^E\partial(\partial A/\partial\gamma^2_X)\gamma^3_Y$ | not reproduced |
| B30 | eq-1-47 (7.1) | $Q_n\ \text{graphs}:\|V\|=n+2,\ \|I\|=2n+1$ | `explore/taxonomy/qn-holomorphic/a_nilp_4dN4_su2.log:2-4` · [nilp_n4] PASS |
| B31 | eq-spiderdomain (7.2), eq-spider-reduced (7.3), eq-1-51 (7.4) | $0<r_{i,j}<1,\ \sum_ir_{i,2\ell_i}<1;\ \lambda^{red},\ y^{red}_{AB},\ y^{red}_{v_{ij}B}$ | `explore/circuit-general/current-chambers/spider/spider_chamber.py:501; explore/circuit-general/current-chambers/spider/verify_moments.log:2-12` · [spider_mom] PASS · [spider_pw] PASS · LLC route R equals chamber route C, htk series–parallel route S and closed form Z, including z-Taylor orders 0..3 |
| B32 | eq-1-54-general (7.5), eq-ch7-rewrite-06..08 (7.6–7.8), eq-spider-full-measure (7.9) | $\int\prod dr(1-\sum r_{i,2\ell_i})\prod_i[\langle\lambda^{red}_{v_{i\ell_i}},y^{red}_{AB}\rangle\prod_j(1-r_{i,2j})\langle\lambda^{red}_{v_{ij}},y^{red}_{v_{i,j+1}B}\rangle]e^{-\sum yz}$ | `explore/circuit-general/current-chambers/spider/verify_moments.log:2-12; explore/circuit-general/current-chambers/spider/verify_moments_n5.log` · [spider_mom] PASS · profiles through n=5 |
| B33 | eq-spider-qn-sources (7.10), eq-1-54 (7.11) | $(1-\sum r_{i,2\ell_i})\prod_ir_{i,2\ell_i}^{\ell_i-1}\prod_jr_{i,2j-1}^{\ell_i-j}r_{i,2j}^{j-1}(1-r_{i,2j})\langle\lambda_{v_{i1}},y^{red}_{AB}\rangle^{\ell_i}$ | `explore/circuit-general/current-chambers/spider/spider_chamber.py:501; verify_moments.log:2-12` · [spider_mom] PASS |
| B34 | after eq-1-54, l.3553 | $\int_0^1r^{j-1}(1-r)dr=\frac1{j(j+1)}\to\frac1{(\ell-1)!\ell!};\ \prod(\ell_i-1)!/(n+1)!$ | `explore/circuit-general/current-chambers/spider/verify_structure.py:10; verify_structure.log:3` · [spider_struct] PASS · Beta-form prefactor [(n+1)!∏(ℓ_i−1)!ℓ_i!]^{−1} |
| B35 | eq-spider-zero-displacement (7.12) | $\frac1{(n+1)!\prod\ell_i!}\int_{(0,1)^n}\prod_i[\prod_jdr\,r_{i,2j-1}^{\ell_i-j}]\langle\lambda_{v_{i1}},y^{red}_{AB}\rangle^{\ell_i}$ | reproduced (values) · `verify_structure.log:3; verify_moments.log:2-12` · [spider_struct] PASS · [spider_mom] PASS · 14 profiles through n=5; this integral form is not itself evaluated |
| B36 | after (7.12), l.3562 | $a=1:\ \text{cube}=1/n!,\ \mathcal I=\frac{\langle\lambda_{v_{11}},\lambda_A\rangle^n}{(n!)^3(n+1)}$ | `verify_moments.log:2-5; test_known.py:95` · [spider_mom] PASS · [spider_struct] PASS · [known] PASS · 1/2, 1/24, 1/864, 1/69120 |
| B37 | eq-spider-two-arm-value (7.13) | $\tfrac1{24}\langle\lambda_{11},\lambda_{21}+2\lambda_A\rangle\langle\lambda_{21},\lambda_{11}+2\lambda_A\rangle$ | `explore/circuit-general/current-chambers/spider/verify_moments.log:6; explore/twoloop-universal/verify/v3_sources.py:84-113, v3_sources.log:5` · [spider_mom] PASS · [v3_sources] PASS · log gives (−u_{12}+2x_2)(u_{12}+2x_1)/24, an exact match; v3_sources says "minus RHS", which is one edge transposition (fan vs spider order), so consistent |
| B38 | after (7.13), l.3569 | $\lambda_A=0:\ -\tfrac1{24}\langle\lambda_{11},\lambda_{21}\rangle^2$ | `verify_moments.log:6` · [spider_mom] PASS |
| B39 | eq-spider-supercharge (7.14) | $\text{prefactor }\frac{(-1)^n}{(n+1)!(8\pi^2)^n}$ | not reproduced |
| B40 | eq-1-19 (7.15) | $\Gamma\setminus\{A,B\}=\sqcup T_j,\ \|I_j\|=\|T_j\|-1,\ \|E_j\|=\|T_j\|+1,\ \le1\ \bar W\ \text{per tree}$ | not reproduced |
| B41 | eq-1-23 (7.17) | $\#\deg2=\deg_\Gamma\bar W-2;\ \text{at }\bar W:\deg\bar W-\deg_\Gamma\bar W;\ \text{total}\ \deg\bar W-2$ | not reproduced |
| B42 | l.3650 (7.21) | $\text{degree sum }3\|T_j\|-1$ | not reproduced |
| B43 | eq-sourceless-component (7.20) | $d^2y_e\wedge d^2y_f=0\ \text{(source-free component)}$ | not reproduced |
| B44 | b-01166 (7.22) | single star–triangle current map | `code/tests/test_star.py:49-71` · [star] PASS · 138 sites vs Kirchhoff |
| B45 | eq-kernel-star-triangle (7.23), eq-star-current-wedge (7.26) | $\int_0^1\!\int_0^1dr_1dr_2\,r_1r_2\langle y^{red}_{ux},y^{red}_{wx}\rangle e^{-\sum yz}\bigwedge(-d^2y^{red})$ | `code/htk/star.py:753-766; explore/circuit-general/ht-d2/REPORT.md:78` · [star] PASS · htk form (−1)^{n−1}r_1r_2 det·D_red, equal to LLC via sgn J_aff=−1 |
| B46 | eq-star-laman-count (7.24), eq-paired-laman-count (7.29) | reduced graphs Laman | not reproduced |
| B47 | l.3742 | $J=-\frac{r_2^3t_{uw}t_{ux}^2}{r_1^2((1-r_1)(1-r_2)t_{uw}+(1-r_2)t_{ux}+(1-r_1))^3}<0$ | not reproduced |
| B48 | b-01180 (7.27) | paired star–triangle current map | `test_star.py:73-100` · [star] PASS · 17 sites |
| B49 | eq-kernel-two-leaves (7.28) | $(r_1-r_2)(1-r_3-r_4)\langle y^{red}_{uA},y^{red}_{AB}\rangle\langle y^{red}_{uB},y^{red}_{AB}\rangle\ \text{on}\ (0,1)^2\times\Delta^2$ | `code/htk/star.py:1050-1059; test_star.py:84` · [star] PASS · htk density carries an overall − (htk orientation); no discrepancy claimed |
| B50 | l.3815 | (1-r_3-r_4)^2-(1-r_3-r_4)(1-r_1-r_4)+(1-r_3-r_4)(r_3-r_2)=(r_1-r_2)(1-r_3-r_4) | not reproduced |
| B51 | eq-Dirichlet (7.32) | $\int_\Delta\prod r_j^{k_j}=\frac{\prod k_j!}{(\dim\Delta+\sum k_j)!}$ | `code/tests/test_dirichlet.py:31-40` · [dirichlet] PASS · vs the exact Grundmann–Möller rule (htk/dirichlet.py:216) |
| B52 | b-00405 (Thm 7.6) | every cubic product forest reduces by series–parallel + source-free single/paired stars | reproduced (n≤6) · `explore/circuit-general/atlas/check_llc_forests.log` · [llc_forests] PASS · 1, 3, 8, 23, 65, 194 forests, all reducible |
| B53 | l.3855–3860 | 8 three-loop forests (3 multi-tree, 5 single-tree) | `test_forest_model.py:27; explore/circuit-general/current-chambers/forests/verify_n3.log` · [forest_model] PASS · [forests_n3] PASS |
| B54 | tab-ch7-three-loop-forests, | Aut F\|column\|6,1,1,1,1,1,1,2 | not reproduced |
| B55 | tab-ch7 row 3.4 | $+\tfrac1{864}\langle\lambda_1,\lambda_A\rangle^3$ | `explore/circuit-general/current-chambers/forests/verify_n3.log:19` · [forests_n3] PASS · exact ForestMoments + MC (z=1.09); ⟨λ_1,λ_A⟩=1 |
| B56 | row 3.5 | $-\tfrac1{576}\langle\lambda_1,\lambda_A\rangle^3$ | `verify_n3.log:25` · [forests_n3] PASS |
| B57 | row 3.6 | $-\tfrac1{576}\langle\lambda_1,\lambda_A\rangle^3$ | `verify_n3.log:31` · [forests_n3] PASS |
| B58 | row 3.7 | $+\tfrac1{864}\langle\lambda_1,\lambda_A\rangle^3$ | `verify_n3.log:37` · [forests_n3] PASS |
| B59 | row 3.8 | 0 | `verify_n3.log:43; explore/circuit-general/forest-moments/tests_exact.py:201` · [forests_n3] PASS · [fm_tests] PASS · general rational sources in R5 |
| B60 | rows 3.1–3.3 | "three-/two-root polynomial" (not printed) | not reproduced |
| B61 | l.3895 | $Jacobians r_1r_2r_4(1-r_5-r_6)\langle\rangle,\ -r_3r_4r_5\langle\rangle;\ \text{2 transpositions cancel}$ | not reproduced |
| B62 | eq-ch7-alt-chain-kernel (7.33) | $-\langle\lambda_1,\lambda_A\rangle^3\int_{(0,1)^4}\int_{\Delta^2}r_1r_2r_3r_4^2r_5(1-r_5-r_6)e^{-\sum yz}$ | not reproduced |
| B63 | l.3906 | $y_{1A}=r_3y^{(2)}_{1A},\ y_{2B}=r_1(y^{(2)}_{1B}+(1-r_4)y^{(2)}_{AB}),\dots$ | not reproduced |
| B64 | eq-product-four-loop-evaluated (7.34) | $-\tfrac1{576}(\lambda_1\lambda_A)^3,\ 0$ | `verify_n3.log:25,43` · [forests_n3] PASS |
| B65 | eq-ch7-fork-kernel (7.35) | $\langle\lambda_1,\lambda_A\rangle^3\int(r_1-r_2)(1-r_3-r_4)r_5(1-r_5-r_6)e^{-\sum yz};\ y^{red}\to r_5,(1-r_5-r_6)$ | not reproduced |
| B66 | eq-ch7-fork-first-jet (7.36) | $-\partial_{z^{+\dot c}_{2A}}\mathcal I\|_0=\tfrac1{8640}\langle\lambda_1,\lambda_A\rangle^3(2\lambda_1-\lambda_A)_{+\dot c}$ | `explore/circuit-general/forest-moments/tests_exact.py:183-215; explore/circuit-general/forest-moments/DERIVATION.md:455-478; explore/circuit-general/forest-moments/README.md:61` · [fm_tests] PASS · general sources; REPO child vertex 1 corresponds to LLC vertex 2; the twin edge gives − |
| B67 | l.3941 | $\#\text{forests},\ n=1..7:\ 1,3,8,23,65,194,576$ | `test_forest_model.py:27; atlas/check_llc_forests.log` · [forest_model] PASS · [llc_forests] PASS · REPO extends to 1753, 5369 |
| B68 | l.3941 | tree charts and moments through 7 loops (companion repo) | not reproduced |
| B69 | eq-2-3 (8.1) | $Q_n=\frac{(-1)^n}{(n+1)!(8\pi^2)^n}\sum_\Gamma\int\dots$ | reproduced (n≤2, ratios) · `explore/taxonomy/qn-holomorphic/n4_llc_check.log:5-7` · [n4_llc] PASS |
| B70 | after eq-2-3 | $Q_n:(d_+,d_-)\mapsto(d_++n,d_-+n)$ | reproduced (instance) · `lifts_4dN2_sl2_pure_d0.log:3-5` · [lifts_pure_k3] PASS · d_1: d+(1,1); d_2: d+(2,2) |
| B71 | eq-2-8 (8.3) | $\frac{(-1)^ni^{n+1}}{2(32\pi^2)^n}\int\prod_{j<n}r_{2j-1}^{n-j}r_{2j}(1-r_{2j})^{j-1}r_{2n}^{n-1}\dots$ | reproduced (kernel) · `test_known.py:95-163` · [known] PASS · density and currents for n≤4; the prefactor is not reproduced |
| B72 | after eq-2-8 | $\text{prefactor}=\tfrac12i^{n+1}(-8\pi^2)^{-n}4^{-n};\ (\lambda\lambda)^n\mapsto4^{-n}\partial^{2n}$ | not reproduced |
| B73 | eq-Qnzero (8.4) | $\frac{(-1)^ni^{n+1}}{2(32\pi^2)^n(n!)^3(n+1)}C\cdots$ | reproduced (kernel factor) · `test_known.py:95-97; explore/circuit-general/current-chambers/spider/verify_moments.log:2-5` · [known] PASS · [spider_mom] PASS |
| B74 | l.4033 | $Q_1\|_{z=0}:\ -\frac1{128\pi^2}C_{A_1RD}C_{A_2RE}$ | reproduced (instance) · `ternary_product.py:348-361` · [tern_prod] PASS |
| B75 | eq-2-17 (8.5) | $Q_2=-\frac i{2(32\pi^2)^2}\int r_1r_2r_4\dots$ | reproduced (kernel, ratio) · `test_known.py:125-163; n4_llc_check.log:5` · [known] PASS · [n4_llc] PASS |
| B76 | eq-2-26 (8.6) | $Q_1(\gamma_A\beta^B)=\frac{g^2}{64\pi^2}C_{ARD}C_{BRE}\partial c^D\partial c^E$ | reproduced (ratio) · `n4_llc_check.py:1-4; .log:5-7` · [n4_llc] PASS · normalized by a_1 |
| B77 | eq-2-27 (8.7) | $\frac{ig}{64\pi^2}(C_{ARD}C_{BRE}+C_{BRD}C_{ARE})\partial c^D\delta^{EF}\partial\gamma^3_F$ | reproduced (ratio) · `n4_llc_check.log:7` · [n4_llc] PASS · b_1/a_1=−1 |
| B78 | footnote, l.4077 | $\frac{i\sqrt2g^2}{16\pi^2}C^A{}_{RD}C^{BR}{}_E\bar\lambda^D\bar\lambda^E$ | not reproduced |
| B79 | l.4079 | $Q_2\|_{z=0}\ \text{prefactor}\ -\frac i{48(32\pi^2)^2};\ \deg_\theta 6-6=0$ | `n4_llc_check.log:5 (a_2=−1/48); ternary_product.py:286,403` · [n4_llc] PASS · [tern_prod] PASS |
| B80 | eq-2-28 (8.8) | $Q_2(\beta_1\beta_2\beta_3)=-\frac{ig^2}{48(32\pi^2)^2}\sum_{S_3}CCC\,\partial\partial c\,\partial\partial c\,\gamma$ | `n4_llc_check.log:6; explore/twisted-holography-N4/README.md:2058` · [n4_llc] PASS · [tern_tree] PASS · a_2a_0/a_1²=−1/24; SU(2) check on 168 coefficients |
| B81 | l.4086 | $-\frac{\sqrt2g^2}{6(32\pi^2)^2}\sum_\sigma\dots$ | not reproduced |
| B82 | eq-2-58 (9.3) | $Q_0\mathrm{Tr}(dC)^p=0$ | not reproduced |
| B83 | eq-graviton-odd-factor (9.4) | $3n-(n+1)=2n-1>0;\ \ge2(n+1)>3$ | not reproduced |
| B84 | b-00630, eq-2-60 (9.5) | $Q_nG=0\ \forall n$ | not reproduced |
| B85 | eq-multigraviton-closure (9.2) | $\mathbf Q(G_1\star\cdots\star G_m)=0,\ \mathcal O\|_{\hbar=0}=\prod G_i$ | reproduced (instance) · `ternary_product.py:382-407; explore/twisted-holography-N4/README.md:2076-2100` · [tern_prod] PASS · m=3, SU(2), through ħ³ |
| B86 | eq-scalarfermionQ1 (9.10) | $Q_1(AB)=\frac{g^2}{32\pi^2}C^X{}_{RD}C^{YR}{}_E\gamma^1_X\gamma^2_Y\partial c^D\partial c^E$ | not reproduced |
| B87 | local-ch8-graviton-component-extraction (9.8) | $factor -\tfrac12$ | not reproduced |
| B88 | b-00658 (9.9) | $Q_0B=-iC^{XYZ}\gamma^2\gamma^2\gamma^3=0$ | not reproduced |
| B89 | eq-2-65 (9.11) | $\frac g{32\pi^2}C_D{}^{XY}\partial c^D\partial\gamma^1_X\gamma^2_Y;\ \frac i{32\pi^2}\cdot\tfrac12\cdot ig\cdot(-2)(-1)(-1)$ | `ternary_product.py:144-150` · [tern_prod] PASS · SU(2) component value −1 → +g/(32π²) |
| B90 | eq-2-66 (9.14) | $Q_0[\hbar](A\star B)=-Q_1\mathcal O_0$ | not reproduced |
| B91 | l.4223 | $\deg_\theta\mathcal O_0=5,\ \mathcal O_1=2$ | not reproduced |
| B92 | eq-finiteexample (9.15) | $A\star B=AB+\hbar\frac g{32\pi^2}C_D{}^{XY}\partial c^D\partial\gamma^1_X\gamma^2_Y\ \text{exactly}$ | reproduced (partial) · `ternary_product.py:144-150` · [tern_prod] PASS · ħ¹ term only |
| B93 | b-00699 (9.33), eq-first-page-series (9.32) | $d_1=\pi_0Q_1i_0,\ d_2=\pi_1\pi_0(Q_2-Q_1h_0Q_1)i_0i_1,\ d_3=\dots$ | not reproduced |
| B94 | eq-page-transfer (9.22) | $\hbar\mathbf Q^{(r+1)}=\pi_r(\mathbf Q^{(r)}-d_r)[1+h_r(\cdot)]^{-1}i_r$ | not reproduced |
| B95 | eq-ch9-canonical-subquotient (9.40), eq-ch9-fortuitous-rank-bound (9.42) | $\sum_r\mathrm{rk}\,d_r^k\le\dim\mathrm{BPS}^k_{\hbar^0}-\dim M^k=\dim F^k$ | not reproduced |
| B96 | ch9-general-graph-bound (9.43), ch9-antifield-count (9.44) | graph and antifield bounds | not reproduced |
| B97 | eq-ch8-transfer-lowering (9.45) | $\ell r+(m+1)-(\ell-1)r=r+m+1$ | not reproduced |
| B98 | l.4613 | $2(E+J_L)=2\Theta+3(n_++n_-);\ w_{IR}=q_A+q_B+2(n_++n_-)$ | reproduced (first part) · `code/holography/charges.py:22-35` · [charges] PASS · w_IR not |
| B99 | local-ch8-finite-correction-degree (9.47) | $\deg_\theta\mathcal O_s=\deg_\theta\mathcal O_0-3s$ | reproduced (instance) · `explore/twisted-holography-N4/README.md:2088` · [tern_prod] PASS · 9−3n |
| B100 | §10, l.4742 | $N=4: d_1\ne0 in 19 sectors (SU(2) 1, SO(7) 16 \le22, SO(9) 1, SO(11) 1); no d_{r\ge2}$ | not reproduced · companion repo; REPO su(2) at k≤3,\|d\|≤2 finds no d_1≠0, consistent since the LLC lift is at level 36 |
| B101 | l.4742 | $SU(3) Leigh–Strassler \le22: 53 pairs with d_1\ne0, 12 with d_2\ne0$ | not reproduced |
| B102 | l.4742 | $[\mathbb Q] three lowest LS two-loop lifts$ | not reproduced |
| B103 | l.4742 | lowest 2-, 3-, 4-loop lifts, abelian and N=2 SU(2) | reproduced (partial) · `explore/taxonomy/qn-holomorphic/lifts_4dN2_sl2_pure_d0.log; explore/taxonomy/qn-holomorphic/REPORT.md:45` · [lifts_pure_k3] PASS · only the N=2 SU(2) two-loop case, rk d_2=1 |
| B104 | eq-A-15 (A.3) | $Q_0C=\tfrac i2CCC$ | `n4_llc_check.py:4; .log:1` · [n4_llc] PASS · a_0=1/2 |
| B105 | eq-2-63 (A.8), eq-graviton-differential-degree (A.9) | $\deg_\theta(Q_nX)=\deg_\theta X-3n$ | reproduced (instance) · `explore/twisted-holography-N4/README.md:2080,2088` · [tern_prod] PASS |
| B106 | eq-E-charges (A.10) | $E=\tfrac12(\Theta+Y)+n_++n_-,\ R_I=\theta_I-\tfrac12(\Theta-Y),\ J_L=\tfrac12(\Theta-Y+n_\pm),\ J_R=\tfrac12(n_+-n_-),\ E=\sum R+2J_L$ | `code/holography/charges.py:5,18-35` · [charges] PASS · BPS relation asserted at l.32 |
| B107 | appE2-0020 (Tab. A.1) | letter charges (E;R_I;J_L,J_R) | `code/holography/tests/test_charges.py:16-24` · [charges] PASS · γ¹, β_1, b, ∂c |
| B108 | l.4865 | $\lambda=(4,4,4;0,0),Y=7:\ E=\tfrac{19}2,R_I=\tfrac32,J_L=\tfrac52,2(E+J_L)=24$ | not reproduced |
| B109 | eq-E-grading (A.12) | $Q_n:C^Y(\lambda)\to C^{Y+1-n}(\lambda-n\mathbf d),\ \Delta Y=1-n,\ \Delta\theta_I=-n$ | reproduced (instance n=1,2) · `lifts_4dN2_sl2_pure_d0.log:3-5` · [lifts_pure_k3] PASS |
| B110 | local-ch8-transfer-grading (A.13–A.14) | $\Delta Y=-r-m,\ \Delta\lambda=-(r+m+1)\mathbf d$ | not reproduced |
| B111 | b-00758 (Cor. A.2) | $d_r\ne0\Rightarrow r\le\min\theta_I;\ \text{exact}\Rightarrow r\le\min(n_+,n_-)$ | not reproduced |
| B112 | App. B | $D_k:(J_L-\tfrac k2,\ gh+1-k);\ d_r:\Delta gh=1-r$ | not reproduced |
| B113 | eq-1-24 (C.1) | spanning-tree formula for y_e | not reproduced |
| B114 | eq-spinor-dterm-generator (App. D) | $factor \tfrac18$ | not reproduced |
| B115 | eq-spinor-projector-dterm (D.4) | $factors \tfrac12,\tfrac14,\tfrac18$ | not reproduced |
| B116 | eq-derivative-interaction (D.6) | $\mathcal I=-\tfrac g2Cbcc-ig\,c\,t\gamma\beta+\bar W,\ w=\tfrac12\partial c$ | not reproduced |
| B117 | eq-spinor-degree-count (D.9) | \|I\|-1+2=2(\|V\|-1) | not reproduced |
| B118 | eq-sourced-Sigma (E.1), local-B-sourced-current-map (E.2) | $sourced star map, coefficient t_{wx}/((1-r_2)\Sigma)$ | `test_star.py:7-10 (sourced centres); explore/circuit-general/forest-moments/DERIVATION.md ~490` · [star] PASS · I checked by hand that 1/(t_{vu}G_v)=R_{wx}/P equals the LLC coefficient |
| B119 | local-B-sourced-operator (E.3) | sourced operator, overall − | reproduced (implemented) · `explore/circuit-general/all-product-forests/DERIVATION.md:4-6; code/htk/forest_kron.py` · [fm_tests] PASS · per the FM README, tests_exact covers 100 topologies through 5 loops |

## arXiv:2207.14321 Budzik–Gaiotto–Kulp–Williams–Wu–Yu (Operatope); arXiv v1 sequential numbering

| id | number | statement | REPO reproduction |
|---|---|---|---|
| 1 | (2),(3) | P=(x̄²dx̄¹−x̄¹dx̄²)/\|x\|⁴; ∂̄P=π²dx̄¹dx̄²δ⁴(x) | not reproduced |
| 2 | (7),(10),(11),(13) | K_t=t⁻²e^{−\|x\|²/t}; P_ε=∫_ε^∞dt ∂̄*K_t; ∂̄P_ε=K_ε d²x̄; 𝒫=(dt/t)(x̄²dx̄¹−x̄¹dx̄²)K_t+d²x̄K_t | not reproduced |
| 3 | (12) | ∫K_t d²x̄ d²x/(2πi)²=1 | not reproduced |
| 4 | (15),(16) | (d_t+∂̄)𝒫=0; i_{t∂_t+x̄·∂̄_x}𝒫=0 | not reproduced |
| 5 | (17),(18) | 𝒫=e^{−y·x}d²y, y=x̄/t | not reproduced |
| 6 | (14),§2.7 | ∂_ε[ε,L]^{\|Γ1\|}=Σ_e(−1)^e[t_e=ε]×Π[ε≤t_{e'}<L] ≅ RP^{\|Γ1\|−1}_> | inapplicable (contour definition) |
| 7 | (25),(26) | I_Γ=∫Π_e𝒫(x_{e(0)}−x_{e(1)}+z_e,…,t_e)Π_{v≠v0}e^{λ_v·x_v}d²x_v/(2πi)² | inapplicable (definition) |
| 8 | (23) | 2\|Γ0\|=\|Γ1\|+3 | `code/enumerate_graphs.py:3-5; notes/compendium.tex:240` · [enum] PASS · d=2 case of (d−1)\|I\|=d\|V\|−d−1 |
| 9 | (24) | 2\|Γ0[S]\|≥\|Γ1[S]\|+3 | `code/enumerate_graphs.py:29; compendium.tex:240` · [enum] PASS |
| 10 | Fig.1 | number of Laman graphs at \|Γ0\|=2..5: 1,1,1,3 | `code/enumerate_graphs.py:26` · [enum] PASS |
| 11 | (27),(32) | y_e=t_e⁻¹(x̄_{e(0)}−x̄_{e(1)}); λ_v=Σ_{e(0)=v}y_e−Σ_{e(1)=v}y_e | not reproduced · REPO derivation only (notes/compendium.tex:230-234); no replay |
| 12 | (28) | 2\|Γ1\|=(\|Γ1\|−1)+2(\|Γ0\|−1) | `as row 8` · [enum] PASS · equivalent to (23) |
| 13 | (33) | I_Γ=∫_{Δ_Γ}[Π_e e^{−y_e·z_e}d²y_e][Π_{v≠v0}δ(λ_v−Σ_{e(0)=v}y_e+Σ_{e(1)=v}y_e)] | `code/htk/CONVENTIONS.md:73,81-83; compendium.tex:232` · [known] PASS · =I^{S1}; n=3: row 57 |
| 14 | (34) | Σ_{e∈ℓ}t_e y_e=0 | not reproduced · REPO derivation only (compendium.tex:232); no replay |
| 15 | §2.8 | weight of I_Γ is 2\|Γ1\|−2\|Γ0\|+2 (λ weight +1, z weight −1) | not reproduced · REPO derivation only (compendium.tex:233); no replay |
| 16 | (35) | I_Γ[λ,z_e−δ_{e(0)}+δ_{e(1)}]=e^{Σλ_v·δ_v}I_Γ[λ,z_e] | reproduced (triangle only) · `code/tests/test_known.py:166-190` · [known] PASS |
| 17 | (36)-(38) | Σy_e·z_e=Σλ_v·z̃_v+ΣY_ℓ·Z_ℓ | inapplicable (bookkeeping) |
| 18 | (39) | sliding graph: 2\|Γ̃0\|=\|Γ̃1\|+4; 2\|Γ̃0[S]\|≥\|Γ̃1[S]\|+3 | `explore/nonSP/verify/four_mark_relations.md:3,15` · [four_mark] PASS · used at \|V\|=7 |
| 19 | Fig.4 | connected sliding graphs at \|Γ̃0\|=3,4,5: 1,2,5 ("eight simplest") | not reproduced |
| 20 | (42),(43), fn13 | σ(Γ̃,S)=sign of the reordering to (Γ̃[S] edges, Γ̃(S) edges); \|Γ1\| is odd for Laman graphs | `subject/literature/repro_operatope_tritriangle.py` · [lit_op] PASS · σ = sign of reordering (G[S] edges, G(S) edges); enters (51) checks |
| 21 | (45) | Σ_Sσ Δ_{Γ̃[S]}×Δ_{Γ̃(S)}=0 | inapplicable (chain-level form of (51)) |
| 22 | (50),(51) | Σ_{Laman S}σ I_{Γ̃[S]}[λ_v+∂_v;z_e]I_{Γ̃(S)}[λ_p;z_ℓ]=0, ∂_v=Σ_{ℓ(0)=v}∂_{z_ℓ}−Σ_{ℓ(1)=v}∂_{z_ℓ} | reproduced (4-loop instances) · `four_mark_relations.md:3; explore/nonSP/verify/full_ward/README.md:52,62; subject/literature/repro_operatope_tritriangle.py` · [full_ward] PASS · [lit_op] PASS · z=0: (78), (92), (97), (108), (114); with K: extra (−1)^{mn} |
| 23 | (52) | Σ_{v∈S}(λ_v+∂_v)=λ_{p0}+∂-terms at p0 | inapplicable (consistency remark) |
| 24 | (55),(56) | I_seg=e^{λ2·z12} (reference 1) = e^{−λ1·z12} (reference 2) | not reproduced |
| 25 | (59)-(61) | bisegment: 0=e^{(λ3−∂_{z23})·z13}e^{−λ2·z23}−e^{−λ2·z23}e^{(λ2+λ3)·z13} | not reproduced |
| 26 | (63) | y13=(t12/t13)y12+(t23/t13)y23 | not reproduced · REPO derivation only (compendium.tex:248); no replay |
| 27 | (66),(67) | I_tri=e^{λ2·z12+λ3·z13}∫_{tri(0,λ2,−λ3)}e^{−y23·Z}d²y23, y23=t12λ2−t13λ3 | not reproduced · REPO derivation only (compendium.tex:246-250); no replay |
| 28 | (68) | t-integral form (convention block) | `compendium.tex:249` · [known] PASS |
| 29 | (69),(70) | intermediate t-integrals | not reproduced |
| 30 | (71) | I_tri=−e^{λ2·z12+λ3·z13}(λ2∧λ3)[e^{−λ2·Z}/(λ1·Zλ2·Z)+e^{λ3·Z}/(λ1·Zλ3·Z)+1/(λ2·Zλ3·Z)] | `test_known.py:166-190` · [known] PASS · scratch: (71)=(72) to O(Z⁵) |
| 31 | (72) | I_tri=(λ2∧λ3)e^{λ2·z12+λ3·z13}Σ_{n,m}(λ3·Z)^n(−λ2·Z)^m/(n+m+2)! | `test_known.py:166-190; code/tests/verify_independent.log:270; subject/literature/repro_operatope_tritriangle.py` · [known] PASS · [lit_op] PASS · orders 0–3 |
| 32 | (73)-(75) | I_tri=e^{−λ1·z13−λ2·z23}f_tri[λ1,λ2;Z], f_tri=(λ1∧λ2)Σ(−λ1·Z)^i(λ2·Z)^j/(i+j+2)! | `test_known.py:166-190; compendium.tex:249; subject/literature/repro_operatope_tritriangle.py` · [known] PASS · [lit_op] PASS · paper=I^{S1}=−K_htk |
| 33 | (72) at z=0 | I_tri(λ;0)=(λ1∧λ2)/2 | `test_known.py:95-122; verify_independent.log:262; subject/literature/repro_operatope_tritriangle.py` · [known] PASS · [lit_op] PASS |
| 34 | (76) | f_tri[λ2,λ1;−Z]=−f_tri[λ1,λ2;Z] | not reproduced |
| 35 | (77) | f_tri=e^{λ2·Z}f_tri[λ2,−λ1−λ2;Z]=e^{−λ1·Z}f_tri[−λ1−λ2,λ1;Z] | not reproduced |
| 36 | (79),(80) | square relation: 4 segment×triangle terms | reproduced at z=0 · `subject/literature/repro_operatope_tritriangle.py` · [lit_op] PASS · (51) on (78): 4 segment×triangle terms sum to 0 |
| 37 | (81),(83) | (83) with E₁/E=e^{λ1·Z}, Z=z13+z34−z24−z12 | not reproduced · false as printed; true with Z→−Z in all four f arguments |
| 38 | (84) | 0=e^{λ1·Z}f[λ1+λ2,λ3;Z]+f[λ1,−λ1−λ3;−Z]+f[λ1+λ3,λ2;Z]−f[λ1,λ2;−Z] | not reproduced · false at O(Z); true with third term f[λ1+λ3,λ2;−Z]. CANDIDATE |
| 39 | (85),(86) | (84)+(76)+weight 2+SU(2) generators (85) fix f_tri order by order | not reproduced |
| 40 | §4.5 | the only 2-loop Laman graph is the bitriangle | `enumerate_graphs.py:26` · [enum] PASS |
| 41 | (87)-(89) | Z1=z13+z34−z14, Z2=z13−z23+z24−z14; I_bi=e^{−λ1·z14+λ2·(z13−z14−z23)+λ3·(z13−z14)}f_bi | not reproduced |
| 42 | §4.5 | f_bi has weight 4 | not reproduced · REPO derivation only (compendium.tex:233); no replay |
| 43 | (90) | f_bi[λ1,λ2,λ3;Z1,Z2]=e^{λ4·Z2}f_bi[λ2,λ1,λ3;Z1−Z2,−Z2] | not reproduced |
| 44 | (91) | f_bi=e^{−λ2·Z2}f_bi[λ1,λ2,λ4;−Z1,−Z2] | not reproduced |
| 45 | (93)-(95) | square-triangle relation (§4 data) | reproduced at z=0 · `subject/literature/repro_operatope_tritriangle.py` · [lit_op] PASS · (51) on (92): 4 terms sum to 0 |
| 46 | §4.6 | (95)+SU(2)+reflections fix f_bi to O(z²) | not reproduced |
| 47 | (96) | f_bi[λ;0,0]=(1/24)(λ1∧(λ2+2λ3))(λ2∧(λ1+2λ3)) | `explore/twoloop-universal/VERIFY.md:83; explore/twoloop-universal/verify/v3_sources.log:2-3; notes/compendium.tex:276; subject/literature/repro_operatope_tritriangle.py` · [v3_sources] PASS · [lit_op] PASS · S1 labels (1,2,3)=paper (1,3,2); odd edge permutation; paper(lex)=−K_htk(lex)=+K_htk(fan order) |
| 48 | (96) at λ3=0 | −(λ1∧λ2)²/24 | `test_known.py:95-122; verify_independent.log:263` · [known] PASS |
| 49 | (97)-(100) | flying V, 6 segment×bitriangle terms | reproduced at z=0 · `subject/literature/repro_operatope_tritriangle.py` · [lit_op] PASS · (51) on (97): 6 terms sum to 0; scratch check (not in REPO): printed (97)–(100) false at O(Z) |
| 50 | (101) | six-term z=0 identity | not reproduced |
| 51 | (103)-(106) | W1=z13+z34+z45−z15, W2=z13+z35−z15, W3=z15−z25+z24−z34−z13; δ=(z15,z25,z15−z13,−z13+z15−z34) | not reproduced |
| 52 | (107) | f_3[λ1..λ4;W]=e^{(λ3+λ4)·Z3}f_3[λ2,λ1,λ4,λ3;W2+W3,W1+W3,−W3] | not reproduced · false; true with overall − and Z3→W3, to O(W²) |
| 53 | (108)-(113) | (113) tritriangle bootstrap relation | reproduced at z=0 · `subject/literature/repro_operatope_tritriangle.py` · [lit_op] PASS · (51) on (108): S=13,15,36,2456; holds with I_3=+I^{S1}(lex), fails with printed (119) |
| 54 | §4.8 | (113) at z=0 + SU(2) leave 1 free coefficient; the Z2 symmetry adds nothing | not reproduced |
| 55 | (114)-(118) | second sliding graph relation (118) | reproduced at z=0 · `subject/literature/repro_operatope_tritriangle.py` · [lit_op] PASS · (51) on (114): S=35,46,134,256; holds with I_3=+I^{S1}(lex), fails with printed (119) |
| 56 | (119) at λ3=λ4=0 | f_3=(λ1∧λ2)³/864 | reproduced (magnitude) · `test_known.py:95-122; verify_independent.log:264; compendium.tex:262,266; subject/literature/repro_operatope_tritriangle.py` · [known] PASS · [lit_op] PASS · (119) at λ3=λ4=0: printed = −I^{S1}(lex) |
| 57 | (119) | 28-term cubic (§4 data) | reproduced up to overall sign · `subject/literature/repro_operatope_tritriangle.py` · [lit_op] PASS · printed (119) = −I^{S1}(lex) = −K_htk(lex) (n=3: I^{S1}=K), 150 monomials; sign fixed by (51) on (108), (114) given (75), (96) |
| 58 | fn16 | tritriangle is the only 3-loop graph contributing with cubic interactions | not reproduced |
| 59 | Fig.1, §4.8 | three 3-loop Laman graphs | `enumerate_graphs.py:26` · [enum] PASS |
| 60 | (120)-(127) | operations {O_n..O_0}_λ; λ_v→λ_v+Σ_k∂_k | inapplicable (factorization-algebra operations) |
| 61 | (129),(130) | 𝒫^{2d}=π⁻¹e^{−s²}d²s (s=x/√t)=(πt)⁻¹e^{−\|x\|²/t}d²x−(2π)⁻¹t⁻²dt e^{−\|x\|²/t}(x¹dx²−x²dx¹) | not reproduced · REPO derivation only (explore/circuit-general/topological/REPORT.md:22); no replay |
| 62 | (131)-(133) | regularised propagator (2π)⁻¹(1−e^{−\|x\|²/ε})(x¹dx²−x²dx¹)/\|x\|²; source (πε)⁻¹e^{−\|x\|²/ε}d²x | not reproduced |
| 63 | (134),(135) | ∫π⁻¹e^{−r²}r dr dθ=dθ/2π; I^{2d}=∫_{Δ^θ}Π dθ_e/2π | not reproduced |
| 64 | §6.1, (136) | I^{2d}=0 except the segment; ω^{2d}=η∧η≡0; η=0 at odd loop number | `REPORT.md:91-105,119-123` · [topo_van] PASS · [topo_rho2] PASS · (H,T)=(0,2), η↔ρ_n; REPO proves all n |
| 65 | (137) | ω_Γ=ρ_Γ(λ¹)∧ρ_Γ(λ²) | not reproduced · REPO derivation only (code/htk/CONVENTIONS.md:64-66; REPORT.md:27); no replay |
| 66 | (139)-(143) | 𝒫^{3d}=π^{−1/2}e^{−s²−xy}dy ds; propagator (1/4)(x̄^Cdx^R−½x^Rdx̄^C)/\|x\|³; source (πε³)^{−1/2}e^{−\|x\|²/ε}dx̄^Cdx^R | not reproduced |
| 67 | (144) | ω^{3d}=ρ(λ)∧η, which vanishes at odd loop number | `REPORT.md:121; notes/flagship/flagship.tex:1061` · [topo_van] PASS · T=1, n odd |
| 68 | (146) | 𝒫^{T,H}=π^{−T/2}e^{−s²−xy}d^Hy d^Ts | not reproduced · REPO derivation only (REPORT.md:22); no replay |
| 69 | (147)-(149) | (H+T)\|Γ0\|=(H+T−1)\|Γ1\|+H+T+1, ≥ on induced subgraphs | `code/enumerate_graphs.py:3-5` · [enum] PASS · d=H+T |
| 70 | fn18 | H+T=1 ⇒ \|Γ0\|=2, multi-edges allowed | not reproduced · REPO derivation only (REPORT.md:127); no replay |
| 71 | (150) | ω^{H,T}=Π_iρ_Γ(λ^i)∧η_Γ^T | not reproduced · REPO derivation only (CONVENTIONS.md:66; REPORT.md:121); no replay |
| 72 | (151),(152) | ω_tri=−exp(−[t1(z2+z3)+(t2+t3)z1]·λ1/T−[(t1+t3)z2+t2(z1−z3)]·λ2/T)(t1dt̂1−t2dt̂2+t3dt̂3)T⁻³(λ1∧λ2), T=Σt | not reproduced |
| 73 | (153)-(157) | general gauge 𝒫=F(y,x)d²y with ∫F d²y=(2πi)²δ²(x) | inapplicable (no values) |

## arXiv:2401.08113v4 Wang

| id | number | statement | REPO reproduction |
|---|---|---|---|
| 1 | Def 1–2 | P(z,w)=((d−1)!/π^d)‖z−w‖^{−2d}Σ_i(−1)^{i−1}(z̄^i−w̄^i)∏_{j≠i}d(z̄^j−w̄^j); ∂̄P=δ·d^d(z̄−w̄) | not reproduced |
| 2 | Ex. 1 | d=1: P̃_{0,∞}(z_2−z_1, z̄_2−z̄_1)=(1/π)·1/(z_1−z_2) | not reproduced · scratch check (not in REPO): Def 2 at d=1 gives 1/(π(z_2−z_1)), so the sign is flipped. The figure is missing from the text |
| 3 | §2.1 | H_t=(2πt)^{−d}e^{−‖z‖²/2t}d^dz̄; (∂_t+Δ)H_t=0; Δ=∂̄∂̄*+∂̄*∂̄; ∂̄*=−2Σ_i∂_{z^i}ι_{∂/∂z̄^i}; H_0=δ·d^dz̄ | reproduced (d=3,4: normalization and ∂̄*) · `explore/msym-D8/VERIFY.md:20` · [msym_v1] PASS · Conversion H_Wang = 2^d[K_t]_REPO (REPO Ω∧dx̄ = 2^d d^{2d}x). The heat equation itself is not checked |
| 4 | Prop 1 | lim_{ε→0,L→∞} P̃_{ε,L} = P (Def 2) | not reproduced |
| 5 | Lemma 1 | P_t := −dt∧∂̄*H_t + H_t = π^{−d}e^{−(z−w)·y}d^dy, y=(z̄−w̄)/(2t) | reproduced (d=3,4) · `explore/msym-D8/VERIFY.md:20` · [msym_v1] PASS · REPO check (c) gives (2π)^{−d}e^{−y·x}d^dy for [K_t] = 2^{−d}H; multiplying by 2^d gives Wang's formula |
| 6 | Lemma 2(1) | (d_t+∂̄)P_t = 0 | not reproduced |
| 7 | Lemma 2(2) | (tι_{∂_t} + Σ_i z̄^iι_{∂_{z̄^i}} + Σ_i w̄^iι_{∂_{w̄^i}})P_t = 0 | not reproduced · REPO derivation only (explore/six-d-Q3/all-orders/all_orders.tex:48); no replay |
| 8 | §2.3 | Γ=Γ'⊔Γ'' ⇒ W_Γ=±W_{Γ'}W_{Γ''}; a self-loop ⇒ W_Γ=0 | not reproduced |
| 9 | (2.2) | W̃=π^{−d#E}e^{−Σ_eΣ_iρ^e_i w_i·y_e}∏_e y_e^{n_e}∏_e d^dy_e, y_e=(2t_e)^{−1}Σ_iρ^e_i w̄_i | not reproduced |
| 10 | Prop 5 | connected Γ'⊂Γ with d#Γ'_0 < (d−1)#Γ'_1+d+1 ⇒ W̃_Γ=0 | not reproduced · REPO derivation only (explore/six-d-Q3/all-orders/all_orders.tex:41); no replay |
| 11 | Rem 6, (2.3) | exponent = −½Σ_{i,j<#Γ_0} w_i·M_Γ(t)_{ij}w̄_j, with M_Γ the 1/t_e-weighted Laplacian, last vertex deleted | not reproduced |
| 12 | Thm 4 | det M_Γ(t) = Σ_{T∈Tree(Γ)}∏_{e∉T}t_e / ∏_{e∈Γ_1}t_e | not reproduced |
| 13 | Cor 1 | (M_Γ^{−1})^{ij} = Σ_{C∈Cut(Γ;{i,j},{#Γ_0})}∏_{e∈C}t_e / Σ_T∏_{e∉T}t_e | not reproduced |
| 14 | Cor 2 | (d^{−1})^{ej} := t_e^{−1}Σ_iρ^e_i(M^{−1})^{ij} = [Σ_{Cut({j,h(e)},{#Γ_0,t(e)})} − Σ_{Cut({j,t(e)},{#Γ_0,h(e)})}]∏_Ct/(t_eΣ_T∏t); abs ≤ 2 | not reproduced |
| 15 | Lemma 3 | on corner C_{Γ'_1}: Σ_T∏_{e∉T}t_e = Σ_{i=h_1(Γ')}^{h_1(Γ)} ρ^iP_i, P_i homogeneous of degree i, P_{h_1(Γ')} ≠ 0 | not reproduced |
| 16 | Lemma 4 | (M^{−1})^{ij} and (d^{−1})^{ej} extend smoothly to the compactified [0,∞)^{#Γ_1}; proof numerator Σ_{i=h_1(Γ')}^{h_1(Γ)+1}ρ^iP̃_i | not reproduced |
| 17 | Lemma 5(2) | abs(D∫Δ'*W̃(Φ_k)) ≤ C''(1+Σ_i‖k_i‖)^{Σn_{i,e}+#Γ_1+2·ord D} | not reproduced |
| 18 | Lemma 5 (proof) | π^{d#E}(2π)^{−d(#V−1)}∫Δ'*W̃ = e^{½Σ(∂∂̄+k∂̄)−½k·M^{−1}k̄}·Pω evaluated at 0; deg P < Σn+#E | not reproduced |
| 19 | Thm 5, Cor 3–5 | lim_{ε→0}W_ε^L((Γ,n),Φ) exists for all Γ without self-loops and Φ∈Ω_c; the L→∞ limit is a distribution | not reproduced |
| 20 | Rem 10 | order of W_0^L((Γ,n),−) ≤ Σn_{i,e}+#Γ_1 | not reproduced |
| 21 | Prop 9 (4.2), Lemma 6, (4.6) | ∂̄W_0^L(Γ,Φ) = (−1)^{#E}∫_{∂C}∫W̃(Φ); ∫W̃(∂̄Φ) = (−1)^{(d−1)#E}d_t∫W̃(Φ) | not reproduced |
| 22 | Prop 10 | ∂_L-face contributions → 0 as L→∞ | not reproduced |
| 23 | Def 16 (4.3)–(4.4) | Laman: d#Γ'_0 ≥ (d−1)#Γ'_1+d+1 for every connected Γ'⊂Γ, with equality for Γ | `PLAN.md:66; code/enumerate_graphs.py:4` · [enum] PASS · REPO rewrite PLAN.md:68: #E=dn+1, #V=(d−1)n+2. d=2 totals equal the Laman counts 1,1,3,13,70,608 (code/enumerate_graphs.py:26; code/tests/test_engine.py:166) |
| 24 | Thm 6(1) | Γ not Laman ⇒ O_{(Γ,n)}(Φ) = ∫_{∂C_{Γ_1}}∫W̃ = 0 | reproduced (derivation d=3; instances d=2) · `explore/six-d-Q3/all-orders/all_orders.tex:221; explore/nonSP/verify/full_ward/README.md:52` · [full_ward] PASS · d=2: only tight faces are kept, and 60/60 sums agree |
| 25 | Thm 6(2) (4.5) | Γ Laman ⇒ O(Φ) = ∫_{C^d}(DΦ) at w_i=0 (i≠#Γ_0); D has constant coefficients, is holomorphic, ord D = Σn_{i,e}+#Γ_1−1 | reproduced (order only, instances) · `PLAN.md:74; explore/nonSP/verify/full_ward/README.md:3` · [known] PASS · n=0 means kernel degree #E−1 in λ. Instances: (d+1)-gon density det(λ_1..λ_d) for d=2..5 (test_S4_polygons, l.194); d=2, n=4 kernels are quartic in brackets (degree 8, #E=9) |
| 26 | Thm 6 (proof) | D = (2π)^{d(#V−1)}π^{−d#E}∫_{∂C}[(∏ξ)^d det M(ξ)^d N!]^{−1}(½Σ_{ijk}M(ξ)_{ij}∂_{w_i^k}∂_{w̃_j^k})^N ι_{ω∨}Σ_eP_{Γ_1∖e}∏dξ, N=Σn+#E−1 | not reproduced · scratch check (not in REPO): the Gaussian in e^{−wMw̄/2ρ} produces M^{−1}; the paper prints M with ½ρ. See Problems |
| 27 | Thm 6 (proof) | m components: ρ-exponent ≥ d#Γ_0−(d−1)#Γ_1−md−1 ≥ d#Γ_0−(d−1)#Γ_1−m(d+1); prefactor (2π)^{d(#Γ_0−m)} | not reproduced |
| 28 | Prop 11 | ∂_0-face Γ' = Σ_{n'}C_{n'}W_0^L((Γ/Γ',n'),D_{n'}Φ); sign (−1)^{(#Γ'_1−1)(#Γ_1−#Γ'_1)+dσ}; composition sign (−1)^{(#Γ'_1−1)(#Γ_1−#Γ'_1)} | reproduced (signs, d=3,4) · `explore/six-d-Q3/native-face-composition/README.md:280` · [sixd_signs] PASS · Sign table at README.md:292, for 0≤a,b≤12; certificate signs.json |
| 29 | Cor 6 | ∂̄W_0^∞(Γ,Φ) = (−1)^{#E−1}Σ_{Γ'∈Laman(Γ)}(−1)^{σ(Γ',Γ/Γ')}∫_{∂_0-face Γ'}(…) | not reproduced |
| 30 | (4.7) | (−1)^{(d−1)#Γ_1}O_Γ(∂̄Φ) = Σ_{Γ'∈Laman(Γ)}(−1)^{(d+1)σ(Γ',Γ/Γ')}O_{Γ'}∘O_{Γ/Γ'}(Φ) | not reproduced |
| 31 | Thm 7 (4.8) | Σ_{Γ'∈Laman(Γ)}(−1)^{(d+1)σ(Γ',Γ/Γ')}O_{Γ'}∘O_{Γ/Γ'}(Φ) = 0 | reproduced (instances d=2,4; derivation d=3) · `explore/nonSP/verify/full_ward/README.md:52,62; explore/taxonomy/8d-order-three/README.md:81; explore/six-d-Q3/all-orders/all_orders.tex:235` · [full_ward] PASS · [ward8d] PASS · see notes 31a–31c below the table |

## arXiv:2403.13049 Gaiotto–Kulp–Wu; HTML sequential numbering [TeX]

| id | number | statement | REPO reproduction |
|---|---|---|---|
| 1 | txt l.608 | gh(anomaly of \{I_1,I_2\})=n_1+n_2-2H-2T+1; gh(\{I_1,I_2\})=n_1+n_2-H-T+1 | not reproduced |
| 2 | (10) | $\beta^i=(d-\Delta_i)g^i+O(g^2)$ | inapplicable (background RG, not a GKW result) |
| 3 | (29),(30) | $\{A_\mu J^\mu,A_\nu J^\nu\}=\#\,cF_{12}$ | inapplicable (coefficient left as #) |
| 4 | (48),(49) [3.3–3.4] | $dVol=\prod dx^C/2\pi i;\ \int\pi^{-T/2}e^{-x_R^2-x\bar x}dVol\,d^H\bar x\,d^Tx_R=1$ | `explore/taxonomy/higher-order-completion/gkw-eq109/REPORT.md:11` · [gkw_bitri] PASS · used as input; banana calibration l.50–54 |
| 5 | (51),(60),(244) [3.6,3.15] | $d\mathcal P=0\ (\mathrm{mod}\,dz);\ P=(2\bar z du-u d\bar z)/4r^3;\ \int_{B^3}dVol\wedge d'P=1$ | `explore/physics/3dN2-supercharge/REPORT.md:44–53` · [n2_norm] PASS · H=T=1 only |
| 6 | (55) [3.10] | $n\|\Gamma_0\|=(n-1)\|\Gamma_1\|+n+1\Rightarrow\|\Gamma_1\|=nL+1,\ \|\Gamma_0\|=(n-1)L+2$ | `code/enumerate_graphs.py:3–5; explore/circuit-general/topological/REPORT.md:127; notes/compendium.tex:537` · [engine_sel] PASS · for n=1: 2 vertices, L+1 edges |
| 7 | footnote, txt l.618 | $2-Laman = planar Laman: 2\|\Gamma_0\|=\|\Gamma_1\|+3$ | `code/tests/test_engine.py:176–177; PLAN.md:107` · [engine_sel] PASS · d=2 totals 1,1,3,13,70,608 = LAMAN_COUNTS |
| 8 | Fig. 2 caption | $\#(L=0,1,2)=(1,1,n-1);\ L=2:\ (n+1)\text{-gon}\cup(n+k)\text{-gon along }k\text{ edges},\ k=1..n-1$ | R (counts for n=2..6) · `results/graph_counts.txt:36–38; code/tests/test_engine.py:178–179; explore/circuit-general/topological/REPORT.md:115` · [engine_sel] PASS · paper wrong at n=1 and n≥7; construction incomplete (Problems 5) |
| 9 | (63) [3.18] | $I_\Gamma=\int_{\Delta_\Gamma}\prod_{v\ne v_*}\delta(\lambda_v-\sum_{e(0)=v}y_e+\sum_{e(1)=v}y_e)\prod_e\pi^{-T/2}e^{-z_ey_e}\cdots$ | not reproduced |
| 10 | (64) | $(\lambda_v+\sum_{e(0)=v}\partial_{z_e}-\sum_{e(1)=v}\partial_{z_e})I_\Gamma=0$ | not reproduced |
| 11 | (65)–(67) | $\sum_S\sigma\Delta_{\Gamma[S]}\times\Delta_{\Gamma(S)}=0;\ \sum_S\sigma'I_{\Gamma[S]}(\lambda+\partial;z)I_{\Gamma(S)}(\lambda;z)=0,\ \tau=1$ | not reproduced |
| 12 | Figs. 3–4 | $square–pentagon is \tau=1 almost 3-Laman; Fig. 4 3-Laman quadratic identity$ | not reproduced |
| 13 | (71) | $P=\tfrac12\mathrm{sign}\,x\ \ (H,T)=(0,1)$ | `explore/taxonomy/higher-order-completion/gkw-eq109/REPORT.md:56; explore/circuit-general/topological/REPORT.md:142` · [gkw_bitri] PASS · REPO: \int B\,dt=-\tfrac12\mathrm{sign}\,u; ratio (−1)^{E−1} |
| 14 | (73) [3.28] | $I_N=2^{1-N}\ (N\text{ odd}),\ 0\ (N\text{ even})$ | `explore/circuit-general/topological/REPORT.md:133–134; explore/taxonomy/higher-order-completion/gkw-eq109/REPORT.md:50–51; notes/compendium.tex:858` · [topo_banana] PASS · N≤7; K_N=\pi^{n/2} for n even |
| 15 | (74) | (-1)^{N_1+N_2}I_{N_3}I_{N_1+N_2}-(-1)^{N_3}I_{N_2}I_{N_1+N_3}+I_{N_1}I_{N_2+N_3}=0 | not reproduced |
| 16 | (75) | $\prod_e ds_e=\prod t_e^{-3/2}\sum_k(-1)^{k-1}t_k\,dt_{\hat k}\,(x_R/2)^{N-1}dx_R$ | not reproduced · scratch check (not in REPO): signs correct; non-basic term (−x_R/2)^N∏dt/∏t^{3/2} omitted |
| 17 | (76)–(81) | $\mathrm{sign}(s_{12})^{N-1}(-1)^{N_{21}};\ \Delta_{N_{12},N_{21}}=\Delta^+\times\Delta^--\Delta^-\times\Delta^+;\ (78)\equiv0$ | not reproduced |
| 18 | (82) | I_{N_{12},N_{21}}=[(-1)^{N_{21}}-(-1)^{N_{12}}]2^{-N_{12}-N_{21}} | not reproduced |
| 19 | (83) | I_{N_{12},0}I_{0,N_{13}+N_{23}}-I_{N_{13},0}I_{N_{23},N_{12}}+I_{N_{23},0}I_{N_{12}+N_{13},0}=0 | not reproduced |
| 20 | (85),(99) at z=0 | $I_N=\oint\frac{dw}{2\pi i}e^{\lambda w}\prod_e(w+z_e)^{-1}\to\lambda^{N-1}/(N-1)!$ | R (z=0, N≤3) · `explore/taxonomy/higher-order-completion/gkw-eq109/REPORT.md:52–54` · [gkw_bitri] PASS · REPO ι_E integral = (−1)^{N−1} × GKW (orientation) |
| 21 | (88) | $I_{N+N'}(\lambda_1+\lambda_2;z',z+\partial_{\lambda_1})I_{N''}(\lambda_1;z'')=I_{N''}(\lambda_1+\partial_z;z'')I_{N+N'}(\cdots)$ | not reproduced |
| 22 | (94)–(96) | $I_{N_{13}}(\lambda_2-\partial_{z_{12}};z_{23})I_{N_{23}+N_{12}}(\lambda_1;z_{13},z_{12})-(-1)^{N_{12}}(\cdots)-(\cdots)=0$ | not reproduced |
| 23 | (99),(100),(101) | $I_N=\sum_e e^{-\lambda_1z_e}\prod_{e'\ne e}(z_{e'}-z_e)^{-1};\ =(-1)^{N-1}I_N(-\lambda_1;-z);\ =e^{\lambda_1\delta}I_N(\lambda_1;z+\delta)$ | not reproduced · z≠0 not checked; (101) is an instance of (64) |
| 24 | (102) [3.52] | $\omega_\Gamma=\alpha_\Gamma^T\prod_{i=1}^H\rho_\Gamma[\lambda^i;z^i]$ | R (bitriangle, z=0) · `explore/taxonomy/higher-order-completion/gkw-eq109/REPORT.md:35; explore/circuit-general/topological/REPORT.md:186` · [gkw_bitri] PASS · ω^dir/(α∧ρ)=1; general Γ listed as open |
| 25 | txt l.1811 | $\alpha_\Gamma,\rho_\Gamma\text{ closed},\ \deg=\|\Gamma_1\|-\|\Gamma_0\|+1$ | not reproduced |
| 26 | (103),(104) [3.53–3.54] | $\alpha_\Gamma=\int\prod_e\pi^{-1/2}e^{-s_e^2}ds_e,\ s_e=t_e^{-1/2}(x_{e(0)}-x_{e(1)})$ | `explore/circuit-general/topological/REPORT.md:35–37` · [topo_norm] PASS · =(−1)^n(4π)^{−n/2}ρ_n; 88 graphs (D≤4, n≤3; D≤2, n=4; banana n=6) |
| 27 | (105) [3.55] | $\alpha_{\rm segment}=1$ | `explore/taxonomy/higher-order-completion/gkw-eq109/REPORT.md:50` · [gkw_bitri] PASS |
| 28 | txt l.1833 | $\alpha_\Gamma=\pm1\ \text{for trees}$ | not reproduced |
| 29 | txt l.1835 | $\alpha_\Gamma=0\ \text{for odd }L$ | `explore/circuit-general/topological/REPORT.md:116` · [topo_rho2] PASS · Pf=0; fiber integral 0 |
| 30 | Fig. 6 | $\theta(1,2,2)\text{ is the only 2-loop 2-Laman graph}$ | `results/graph_counts.txt:2,36; notes/compendium.tex:718` · [engine_sel] PASS |
| 31 | (106) [3.56] | $\alpha_{\rm bitri}=\tfrac1{8\pi}U^{-3/2}\mathrm{Br}(t,dt),\ U=\text{Kirchhoff polynomial}$ | `explore/taxonomy/higher-order-completion/gkw-eq109/REPORT.md:34; explore/circuit-general/topological/REPORT.md:39` · [gkw_bitri] PASS · [topo_norm] PASS · direct/printed=1; 2UΦ_GKW=Br |
| 32 | (107) [3.57] | $\alpha_\Gamma^2=0\ (L\ge1)$ | R (REPO proves it) · `explore/circuit-general/topological/REPORT.md:91–114` · [topo_rho2] PASS · paper only says "checked"; REPO proof via det(X∧X)=0; checked D≤4, n≤3 and D≤3, n=4 |
| 33 | txt l.1863, l.2341, l.2729 | loop terms vanish for T≥2 (bulk) and T^∂≥2 (defect); (H,T)=(0,2) is formality | R (bulk) · `explore/circuit-general/topological/REPORT.md:119–123` · [topo_van] PASS · every H+T split, D≤4, n≤3; defect case not checked separately |
| 34 | (108) [3.58] | $\rho_\Gamma=\int\prod dVol_ve^{\lambda_vx_v}\prod_e e^{-(z_e+x_{e(0)}-x_{e(1)})y_e}dy_e$ | not reproduced · derived only: ρ^GKW=±U^{−1}∏ψ, sign open |
| 35 | (109) [3.59] | $\omega_{\rm bitri}=-\tfrac{\pi^2}4U^{-5/2}(\prod t)\lambda_1(\lambda_1+\lambda_2+\lambda_3)e^{(\cdots)}dVol_t$ | REPO disagrees · `explore/taxonomy/higher-order-completion/gkw-eq109/REPORT.md:7,38,42,46; explore/physics/3dN2-supercharge/REPORT.md:65–67` · [gkw_bitri] PASS · [gkw_eps2] PASS · [n2_norm] PASS · [htd2_bitri] PASS · printed/direct=−2π³ at z=0; corrected prefactor +1/(8π); z-dependence unchecked |
| 36 | (110) [3.60] | $dVol_t=-\tfrac{dt_{12}dt_{23}dt_{24}dt_{31}}{t_{12}t_{23}t_{24}t_{31}}+\cdots=-\iota_E(\prod dt)/\prod t$ | `explore/taxonomy/higher-order-completion/gkw-eq109/REPORT.md:27` · [gkw_bitri] PASS |
| 37 | (111),(112) | $exponent of (109): A=\text{3×3 Laplacian in }t^{-1},\ Bz=\{-z_{12}/t_{12}+z_{31}/t_{31},\ldots\}$ | not reproduced |
| 38 | (134) | $[\psi I_i,\psi I_j]=(-1)^{\|I_i\|}(I_iI_j+(-1)^{\|I_i\|\|I_j\|}I_jI_i)$ | inapplicable (graded sign identity; no REPO analogue) |
| 39 | (135) [4.23] | $\{f,g\}=\sum\hbar^{N-1}\tfrac{I_N}{N!}\eta^{\otimes N};\ \tfrac{I_N}{N!}=1,0,\tfrac1{24},0,\tfrac1{1920},0,\tfrac1{322560}$ | `explore/circuit-general/topological/REPORT.md:143; explore/circuit-general/topological/t3_banana.log:29` · [topo_banana] PASS |
| 40 | (136) [4.24] | $I^\star_N=\tfrac12I_N+I_{N+1}=2^{-N}$ | `explore/circuit-general/topological/t3_banana.log:22–28; explore/circuit-general/topological/REPORT.md:145` · [topo_banana] PASS · N≤6 |
| 41 | (137) | $f\star g=m\circ e^{\eta/2}(f\otimes g)$ | `explore/circuit-general/topological/REPORT.md:145–147` · [topo_banana] PASS |
| 42 | (154) | $\omega_{BM}=\frac{d^2w}{(2\pi i)^2}\frac{\bar w_1d\bar w_2-\bar w_2d\bar w_1}{\|w\|^4}$ | not reproduced |
| 43 | (155),(254) | $\{O_1{}_{\lambda_1}\{O_2{}_{\lambda_2}O_3\}\}\mp\{O_2\{O_1O_3\}\}+(-1)^{\|O_1\|}\{\{O_1O_2\}_{\lambda_1+\lambda_2}O_3\}=0$ | not reproduced |
| 44 | (156),(260) | $ternary λ-bracket relation with factors \tfrac{1\pm(-1)^{\|O_1\|}}2$ | not reproduced |
| 45 | (163) | $\omega_{\Gamma_A}=-\tfrac1{8\pi}\tfrac{t_{12}t_{13}t_{10}}{(t_{12}t_{13}+t_{12}t_{10}+t_{13}t_{10})^{3/2}}(\cdots)$ | R (sign −1) · `explore/taxonomy/higher-order-completion/gkw-eq109/REPORT.md:37` · [gkw_bitri] PASS · direct/printed=−1; (H,T)=(0,2) |
| 46 | (164) | $\int_0^\infty\!\!\int_0^\infty(x+y+xy)^{-3/2}dxdy=2\pi$ | not reproduced |
| 47 | (167) | $\omega_{\Gamma_B}=\tfrac{t_{12}t_{13}^2t_{10}t_{23}t_{30}\,dVol_t}{64\pi^2(\cdots)^{3/2}(\cdots)^{3/2}}$ | not reproduced |
| 48 | (169)–(171) | $\omega_{\Gamma_B}=\omega_{\Gamma_B,\parallel}\wedge\omega_{\Gamma_B,\perp}$ | not reproduced |
| 49 | (176) | $\omega_{\Gamma_C}=-\lambda^2\tfrac{(t_{12}t_{13}t_{10})^2}{(t_{12}t_{13}+t_{12}t_{10}+t_{13}t_{10})^3}(\cdots)$ | R (sign −1) · `explore/taxonomy/higher-order-completion/gkw-eq109/REPORT.md:36` · [gkw_bitri] PASS · direct/printed=−1; (H,T)=(1,1) |
| 50 | (177) | $\int_0^\infty\!\!\int_0^\infty xy(x+y+xy)^{-3}dxdy=\tfrac12$ | not reproduced |
| 51 | (180) | $\omega_{\Gamma_D}=\omega_{\Gamma_D,\parallel}\wedge\omega_{\Gamma_D,\perp},\ \omega_{\Gamma_D,\parallel}=\omega_{\Gamma_B,\perp}$ | not reproduced · probable typo (Problems 4) |
| 52 | (185) | $\omega_{\Gamma_E}=-\tfrac1{8\pi}\tfrac{t_{12}t_{13}t_{10}}{(\cdots)^{3/2}}(\cdots)\wedge\cdots$ | not reproduced |
| 53 | (187),(188) | $\omega_{\Gamma_F}=-\tfrac1{8\pi}\sqrt{t_{12}t_{13}t_{10}t_{23}t_{30}}[\cdots];\ \omega_F=\omega_{F,\parallel}\wedge\omega_A$ | not reproduced |
| 54 | (196)–(198) | $\|\Gamma_1\|=1-kn,\ \|\Gamma_0\|=1+k+\|\Gamma_1\|\ (k\ge0)\Rightarrow\Gamma\text{ is a tree}$ | not reproduced |
| 55 | (240) | $K_\epsilon=(\pi\epsilon)^{-d/2}e^{-\epsilon^{-1}(x_R^2+x\bar x)}d^H\bar x\,d^Rx_R$ | not reproduced |
| 56 | (241),(243) | $\nabla^2=\tfrac14\partial_R^2+\partial\bar\partial,\ \nabla^2K_\epsilon=\partial_\epsilon K_\epsilon$ | not reproduced |
| 57 | (255), txt l.3890, l.3957 | $\sum_6\{\{-,-\},-,-\}+\sum_4\{\{-,-,-\},-\}=0;\ 12+12\text{ graphs cancel pairwise}$ | not reproduced |
| 58 | txt l.3491 | bisegment integral ≡ 0; "the only degree-1 almost 2-Laman graph" | not reproduced |
| 59 | (279),(286) | case-defined operations (prefactorization/operad appendix) | inapplicable (definitions) |
| 60 | §5.1.1, txt l.2367–2381 | $\Gamma_A,\ (H,T)=(0,2),\ T^\partial=1:\ \text{4-form},\ 4\text{ integrals}$ | not reproduced |

## arXiv:2408.03192v2 Balduf–Gaiotto

| id | number | statement | REPO reproduction |
|---|---|---|---|
| 1 | (1.1), §5, Thm 2 | α_Γ∧α_Γ = 0 for every Γ with L ≥ 1; equivalently Q_E = 0 in (5.8) for all E⊂E_Γ with #E = 2L | `explore/circuit-general/topological/REPORT.md:104,114; explore/circuit-general/period-theorem-audit/README.md:14` · [topo_rho2] PASS · [pta_verify] FAIL · (H): Q_E=0 symbolic for 2L=4,8 and rational for 2L=12; the control with the sign dropped is nonzero. (G): all graphs with D≤4, n≤3, and D≤3, n=4 |
| 2 | §1, (3.6) | tree (L=0): α_Γ is a 0-form; P_Γ = sgn(E_Γ)∏_e(−2a_e)∧_v dx_v | not reproduced |
| 3 | §1 | ⇒ no quantum corrections with T ≥ 2 topological directions | `explore/circuit-general/topological/REPORT.md:121` · [topo_van] PASS · D≤4, n≤3, every split H+T=D; the controls are nonzero |
| 4 | (2.1)–(2.4), Ex 2–3 | Σ_es_e² = x^T𝕃x, 𝕃 = 𝕀^T𝔻^{−1}𝕀; dunce's cap 𝕀 = [[1,−1],[1,0],[0,1],[0,1]], 𝕃 = [[1/a_1+1/a_2, −1/a_1],[−1/a_1, 1/a_1+1/a_3+1/a_4]] | reproduced (Ex. 3) · `subject/literature/repro_bg_dunce.py` · [lit_bg] PASS |
| 5 | (2.6)–(2.7), Ex 4–6 | −2ds = 𝔻^{−3/2}ρ, ρ_e = (𝕀x)_e da_e − 2a_e(𝕀dx)_e; explicit for the bubble and the cap | not reproduced |
| 6 | Ex 7 | cap: P̄_Γ = ∧_eρ_e has 17 monomials, e.g. 4a_1a_4x_1x_2 da_2da_3dx_1dx_2 and −x_1x_2³ da_1da_2da_3da_4 | not reproduced |
| 7 | (2.9), (4.1)–(4.2) | α_Γ = [(−2)^{#E}∏_e a_e^{3/2}]^{−1}∫_{R^{#V−1}}e^{−x^T𝕃x}P̄_Γ | not reproduced |
| 8 | Ex 8 | bubble (L=1): α_Γ = 0 | `explore/circuit-general/topological/REPORT.md:116` · [topo_rho2] PASS · D=1, n=1 is the bubble; odd n gives a fiber integral of 0 |
| 9 | (3.5)–(3.7), Lemmas 1–2 | P_Γ = Σ_{T spanning}sgn(T)∏_{e∉T}(𝕀x)_e∏_{e∈T}(−2a_e)∧_{e∉T}da_e∧_v dx_v; cycle flags cancel; L da's and x-degree L | reproduced (GKW form) · `explore/circuit-general/topological/REPORT.md:31` · [topo_norm] PASS · REPO form Φ_GKW = (−1)^nΣ_Tε_T det B_T⟨F∏_{e∉T}w_e⟩dt_{T^c}; 88 graphs |
| 10 | Ex 9 | cap: P_Γ = 4x_1x_2(−a_1a_3[24]+a_1a_4[23]−a_2a_4[13]+a_2a_3[14]) + 4x_2²(−a_2a_3[14]+a_1a_2[34]+a_2a_4[13]), with [ij]=da_ida_j, ∧dx_1dx_2 | not reproduced |
| 11 | Ex 10–11 | cap: 5 flag selections = 5 spanning trees {1,3},{1,4},{1,2},{2,3},{2,4}; no flag contains a cycle | not reproduced |
| 12 | (3.8), Lemma 3 | sgn(T) = (−1)^{Σ_{e_i∉T}i − L/2}·det𝕀[T] | not reproduced |
| 13 | Ex 12 | cap: sgn(T) = −1,+1,+1,+1,−1 for T = {1,3},{1,4},{1,2},{2,3},{2,4}; det𝕀[T] = 1 for all T | not reproduced |
| 14 | Lemma 4 | L odd ⇒ α_Γ = 0 | `explore/circuit-general/topological/REPORT.md:116,121; explore/circuit-general/period-theorem-audit/README.md:35` · [topo_van] PASS · REPO argument: Pf_odd = 0, plus τ→−τ parity |
| 15 | Lemma 5.1 | Γ disconnected ⇒ α_Γ = 0 | not reproduced |
| 16 | Lemma 5.2 | Γ = Γ_1∘_vΓ_2 ⇒ α_Γ = ±α_{Γ_1}∧α_{Γ_2} | not reproduced |
| 17 | Lemma 5.3 | bridge e: α_Γ = ±2a_e·α_{Γ_1}∧α_{Γ_2} | not reproduced |
| 18 | (4.3) | ∫e^{−x^T𝕃x}W d^nx = π^{n/2}(det𝕃)^{−1/2}exp(¼(𝕃^{−1})_{jk}∂_j∂_k)W at x=0 | inapplicable (standard Gaussian identity) |
| 19 | Ex 13 | ψ_cap = a_1a_3+a_2a_3+a_1a_4+a_2a_4+a_3a_4; α_cap = π[a_4([13]+[23]) − a_3([14]+[24]) + (a_1+a_2)[34]]/(8ψ^{3/2}) | `subject/literature/repro_bg_dunce.py; explore/circuit-general/topological/tb.py` · [lit_bg] PASS · α_BG = (−1)^{(#V−1)L} π^{#E/2}(2√π)^{−L}U^{−1/2}Φ_GKW = (π/4)det(G)^{−1}Pf/√U (a=t, x=τ/2, U=ψ); and from (1.3) directly |
| 20 | (4.4), Ex 14 | X_T = ∏_{e∉T}(𝕀x)_e, at most 2^L monomials; cap: X_{13}=X_{14}=x_1x_2, X_{12}=x_2², X_{23}=X_{24}=x_1x_2−x_2² | not reproduced |
| 21 | (4.5) | only the L-derivative term survives: ((L/2)!)^{−1}(¼𝕃^{−1}∂∂)^{L/2} = (2^L(L/2)!)^{−1}(𝕃^{−1}∂∂)^{L/2} | not reproduced |
| 22 | (4.6), Lemma 8 | (𝕃^{−1})_{ij} = (−1)^{i+j}ψ^{i,j}/ψ; deg ψ = L, deg ψ^{i,j}_{vertex} = L+1 | not reproduced |
| 23 | Ex 15 | cap: ψ^{1,1} = (a_1a_3+a_1a_4+a_3a_4)a_2, ψ^{1,2} = −a_2a_3a_4, ψ^{2,2} = (a_1+a_2)a_3a_4 | `subject/literature/repro_bg_dunce.py` · [lit_bg] PASS · from 𝕃 of Ex. 3 via (4.6) |
| 24 | (4.7) | α_Γ = π^{(#V−1)/2}[2^{L+#E}(L/2)!∏_e a_e ψ^{(L+1)/2}]^{−1}(Σ_{j,k}(−1)^{j+k}ψ^{j,k}∂_{x_j}∂_{x_k})^{L/2}W_Γ | not reproduced · index typo (see Problems) |
| 25 | Ex 16 | (A_{ij}∂_i∂_j)²x_1x_2x_3x_4 = 8A_{12}A_{34}+8A_{13}A_{24}+8A_{14}A_{23} for symmetric A; 12 terms after one step, 24 = 4! in total | not reproduced |
| 26 | Ex 17 | cap: x_1x_2 → 2ψ^{1,2}; x_2² → 2ψ^{2,2} | not reproduced |
| 27 | (4.8)–(4.9) | [dT̄]α = π^{(#V−1)/2}sgn(T)(−1)^{#V−1}∏_{e∈T}2a_e/(2^{L+#E}(L/2)!∏_e a_e ψ^{(L+1)/2})·Σ_s((−1)^{j+k}ψ^{j,k}∂_j∂_k)^{L/2}X_{T,s} | not reproduced |
| 28 | (4.10) | Y_{T,s} := ((−1)^{j+k}ψ^{j,k}∂_j∂_k)^{L/2}X_{T,s}, printed as homogeneous of degree "(L+1)^{L/2}" | not reproduced · typo for (L+1)L/2 |
| 29 | Lemma 6, (4.11) | Y_{T,s} = sgn(X_{T,s})(−1)^{Σ_k k}Σ_{σ∈S_L}ψ^{σ(i_1),σ(i_2)}⋯; prefactor π^{(#V−1)/2}sgn(T)(−1)^{#V−1}/(4^L(L/2)!∏_{e∉T}a_e ψ^{(L+1)/2}) | not reproduced |
| 30 | Ex 18 | cap: [da_2∧da_4]α_Γ = −a_3/(8ψ^{3/2}) (π omitted) | `subject/literature/repro_bg_dunce.py` · [lit_bg] PASS · −πa_3/(8ψ^{3/2}); printed without π |
| 31 | Thm 1 | [dT̄]α_Γ = π^{(#V−1)/2}(−1)^{#V−1}/(4^L(L/2)!ψ^{(L+1)/2})·det𝕀[T]·Σ_{σ∈S_L(T̄)}ψ^{σ(e_1),σ(e_2)}⋯ψ^{σ(e_{L−1}),σ(e_L)} | not reproduced |
| 32 | Ex 19 | 14-vertex 2-loop graph: T̄={e_2,e_8} gives Σ_sY = 2a_2a_8(a_11+…+a_15) = −2a_2a_8ψ^{e_2,e_8}; T̄={e_10,e_15} gives 2a_10a_15(a_1+…+a_5) = 2a_10a_15ψ^{e_10,e_15} | not reproduced |
| 33 | (4.12) | number of distinct summands = L!/((L/2)!2^{L/2}) = (L−1)!! = 1,3,15,105,945,10395 for L=2,…,12 | not reproduced |
| 34 | Ex 20 | (da_1da_2+da_3da_4)^{∧2} = 2da_1da_2da_3da_4; (da_1da_2da_3+da_4)^{∧2} = 0 | inapplicable (exterior-algebra illustration) |
| 35 | Ex 21 | cap: α∧α = 0; cross terms a_4(−a_3)[(da_1da_3)(da_2da_4)+(da_2da_3)(da_1da_4)] = 0 | `subject/literature/repro_bg_dunce.py` · [lit_bg] PASS · from the computed α |
| 36 | Lemma 7 | 2L > #E ⇔ #E > 2#V−2 ⇒ α∧α = 0 (e.g. multiedge on 2 vertices) | reproduced (special case of row 1) · `explore/circuit-general/topological/REPORT.md:114` · [topo_rho2] PASS · covered by the D=1 bananas in (G) |
| 37 | Remark after Lemma 7 | r-regular: #E ≤ 2#V−2 "exactly if r ≤ 4"; n-Laman n#V=(n−1)#E+n+1 ⇒ #E ≤ 2#V−2 | not reproduced · scratch check (not in REPO): false at r=4 (#E=2#V); true for r≤3 (r=3 needs #V≥4). The n-Laman part holds for all n≥2: slack (n−2)#V−n+3 ≥ 1 |
| 38 | (5.1)–(5.4), Ex 22 | α∧α = Σ_{#E=2L}Q̄_E·dE over C(2L,L) partitions; sgn(E_1⊕E_2) = sgn_perm(E_1⊕E_2)sgn_perm(E_1)sgn_perm(E_2); (da_1da_3)∧(da_2da_4) = −dE | not reproduced |
| 39 | (5.6)–(5.7), Lemma 9, (B.3)–(B.4) | det𝕀(E_1,∅)det𝕀(E_2,∅) = ψ^{E_1,E_2} ∈ {−1,0,1}; ψ^{A,B} = ψ^{−(n−1)}Σ_{m}sgn(m)∏_{(p_1,p_2)∈m}ψ^{p_1,p_2} | not reproduced · REPO derivation only (explore/circuit-general/topological/REPORT.md:104); no replay |
| 40 | Ex 23 | L=2, E={1,2,3,4}: partitions {12,34},{13,24},{14,23} have signs +1,−1,+1; ψQ_E = 0 identically | `explore/circuit-general/topological/REPORT.md:111` · [topo_rho2] PASS · (H), symbolic, 2L=4 |
| 41 | (5.9)–(5.12), proof of Thm 2 | sgn(E_1⊕E_2)sgn(m) = sgn_perm(S); Q_E = Σ_{S∈S_{2L}}sgn(S)∏ψ^{s_i,s_{L+i}}·(two matching sums); alternating cycles of length 4k; reflection = 2k−1 transpositions | `explore/circuit-general/topological/REPORT.md:107` · [topo_rho2] PASS · REPO uses the same involution |
| 42 | Lemma 10 | ψ^{A,B} = Σ_{R⊂Γ∖(A∪B), #R=L−#A}det𝕀(R∪A,∅)det𝕀(R∪B,∅)∏_{e∈R}a_e | not reproduced |
| 43 | Lemma 11 | for e=v_1→v_2: −(−1)^{v_1}ψ^{v_1,v} + (−1)^{v_2}ψ^{v_2,v} = (−1)^{e+#E}a_eψ^{e,v} | not reproduced |
| 44 | Lemma 12 | (−1)^{v_2+v_4}ψ^{v_2,v_4} − (−1)^{v_1+v_4}ψ^{v_1,v_4} + (−1)^{v_1+v_3}ψ^{v_1,v_3} − (−1)^{v_2+v_3}ψ^{v_2,v_3} = (−1)^{e_1+e_2+1}a_{e_1}a_{e_2}ψ^{e_1,e_2} | not reproduced |
| 45 | App. C (C.1)–(C.5) | scalar parametric Feynman rules (Schwinger trick, Gaussian, ψ^{−D/2}) | inapplicable (textbook review; normalization loose) |

## arXiv:2407.08667v3 Wang–Williams

| id | number | statement | REPO reproduction |
|---|---|---|---|
| 1 | Thm 1.1 (= Thm 3.9, Cor 3.19; Props 3.17–3.18) | $\lim_{\varepsilon\to0}W^L_\varepsilon((\Gamma,n),\Phi)$ exists for every decorated graph (UV finite to all orders) | not reproduced |
| 2 | Thm 1.2 (= Thm 2.2, Thm 3.27) | $d'>1$: $O_{(\Gamma,n)}=0$ for all $n$, quantizable to all orders; $d'=1$: quantizable over $\mathbb C[[\hbar]]/\hbar^2$ | `explore/circuit-general/topological/REPORT.md:119–123` · [topo_van] PASS · finite check over all admissible graphs with $D\le4$, $n\le3$, every split $H+T=D$, $\kappa=0$; 14.8 s; graphs.py imports networkx |
| 3 | §1 after Thm 1.2 | topological-holomorphic CS on $\mathbb R\times\mathbb C^2$ expected to have a two-loop anomaly | reproduced; REPO refines · `notes/flagship/flagship.tex:58, 1027; notes/5d-cs-all-orders/README.md:12–18` · [v5_assembly] PASS · [cs5_lie] PASS · [cs5_heat] PASS · [cs5_paper] PASS · REPO finds $O_2=\frac{\pi N}{240}\int\Omega[\partial_1\partial_2][\partial_3\partial_4](-3W_{133}+2W_{223})$, $N=-U\hbar^2/(64\pi^5)$, sign $U=\pm1$ not fixed. Non-exact for simple $\mathfrak g\ne\mathfrak{sl}_2$ and for |
| 4 | (9) | $S=\int d^dz(\frac12\langle\alpha,d\alpha\rangle+\frac16\langle\alpha,[\alpha,\alpha]\rangle)$, $d+d'$ odd; $\deg S=2(d+d'-3)$; $\mathbb Z$-graded iff $d+d'=3$ | inapplicable (BV grading bookkeeping, no kernel) |
| 5 | §2.2 items 1–9; Cor 3.28 | twist identifications $(d',d)$; hybrid CS anomaly-free for items (1),(2),(6)–(9) | inapplicable (physical twist identifications) |
| 6 | (21), (22) | $\bar\partial^*=-2\sum\partial_{z_i}\iota_{\partial_{\bar z_i}}$, $d^*=-\sum\partial_{x_i}\iota_{\partial_{x_i}}$, $H=[2^{d+d'}(\pi t)^{d+d'/2}]^{-1}e^{-(2\lvert z\rvert^2+\lvert x\rvert^2)/4t}d^d\bar z\,d^{d'}x$ | reproduced, with conversion · `deepen/normalization/verify/VERIFY.txt:26–29; logs/v1_edge_forms.log:16–17` · [v1_edge_forms] PASS · REPO finds $\int\Omega\wedge H_{WW}=4$ and $P_{WW}/P=4$ componentwise, against its own $\int\Omega\wedge K=1$. Also $D^*_{WW}=D^*/2$, $H_{WW}=H/2$ under $x=\sqrt2\tau$. The 4 equals $\Omega\wedge d\tau\,d^2\bar z/(d\tau\ |
| 7 | Rem 3.2 | $\tilde P$ has form degree $d+d'-1$, types $(d,d'-1)\oplus(d-1,d')$ in $(d\bar z,dx)$ | reproduced at $(d,d')=(2,1)$ · `deepen/normalization/verify/VERIFY.txt:20` · [v1_edge_forms] PASS · components $d\bar z_1d\bar z_2$ and $d\tau\,d\bar z_i$ |
| 8 | Def 3.3, Lemma 3.4 | $\tilde P=2^d\Gamma(a)\pi^{-a}R^{-a}(2\sum_i(-1)^{i-1}\bar z_i\,d\bar z_{\hat i}d^{d'}x+\sum_i(-1)^{d+i-1}x_i\,d^d\bar z\,dx_{\hat i})$; $(\bar\partial+d)\tilde P=\delta$ | not reproduced |
| 9 | Prop 3.6 | $\tilde P_{0,\infty}=\lim_{\varepsilon\to0,L\to\infty}\tilde P_{\varepsilon,L}$, closed form | reproduced at (2,1), REPO normalization · `deepen/normalization/verify/VERIFY.txt:20; notes/flagship/flagship.tex:126` · [v1_edge_forms] PASS · $\int_0^\infty D^*K_tdt=r^{-5}\{(\tau\text{-part}):3\tau/32\pi^2,\ -3\bar z_1/16\pi^2,\ 3\bar z_2/16\pi^2\}$, equal to IJZ (2.12) |
| 10 | (38)/(40), (50), Prop 3.20 (69) | signs $(-1)^{\frac{d+d'-1}2\lvert\Gamma_1\rvert(\lvert\Gamma_1\rvert-1)+\lvert\Gamma_1\rvert}$; prefactor $(-1)^{d'^2(\lvert\Gamma_0\rvert-1)}\pi^{-(d+d'/2)\lvert\Gamma_1\rvert}$; $(\bar\partial+d)W^L_0=(-1)^{\lvert\Gamma_1\rvert}\int_\partial$ | not reproduced |
| 11 | Lemma 3.11 | $P_t=\pi^{-(d+d'/2)}e^{-(z-w)\cdot u-v\cdot v}d^du\,d^{d'}v$, $u=(\bar z-\bar w)/2t$, $v=(x-y)/2\sqrt t$ | reproduced at (2,1); matches at (0,1) · `deepen/normalization/verify/VERIFY.txt:19; explore/circuit-general/topological/REPORT.md:22` · [v1_edge_forms] PASS · (2,1): $K_t-dt\wedge D^*K_t=(4\pi^{5/2})^{-1}e^{-\eta^2-y\cdot z}d\eta\,dy_1dy_2$ (factor 4 as in #6). (0,1): $\Theta=\pi^{-1/2}e^{-\eta^2}d\eta$, cited from a source [src], no script |
| 12 | Lemma 3.12 (43) | $(d_t+\bar\partial+d)P_t=0$ | reproduced at (2,1) · `deepen/normalization/verify/VERIFY.txt:19` · [v1_edge_forms] PASS |
| 13 | Lemma 3.12 (44) | $(\iota_{Eu_t}+\iota_{Eu_{\bar z}}+\iota_{Eu_{\bar w}}+\iota_{Eu_x}+\iota_{Eu_y})P_t=0$ | not reproduced |
| 14 | §3.1 (with Prop 3.13) | self-loop $\Rightarrow W=0$; disconnected $\Gamma$: $W$ factorizes | not reproduced |
| 15 | Prop 3.15 (= Prop 3.21 non-Laman, local part) | $\exists$ connected $\Gamma'\subseteq\Gamma$ with $(d+d')\lvert\Gamma'_0\rvert<(d+d'-1)\lvert\Gamma'_1\rvert+d+d'+1\Rightarrow\tilde W((\Gamma,n),\Phi)=0$ | not reproduced · htk rejects such graphs (raises errors). Multi-edge case at $T\ge2$ is derivation-only [drv]. CANDIDATE (high) |
| 16 | Lemma 3.16, (57), Props 3.17–3.18 | Loewner bound $C_\Gamma=\lvert\Gamma_1\rvert\max\lvert(\rho\rho^T)^{ee'}\rvert$; exponent $-\frac14\tilde q^TM^{-1}M(\tilde t^2)M^{-1}\tilde q$ | not reproduced |
| 17 | Prop 3.21 (Laman part, with proof) | $O=\int(D\Phi)\rvert_{\rm diag}$, $D$ holomorphic, constant coefficients, order $\le\sum n_{i,e}+\lvert\Gamma_1\rvert-1$; Gaussian factor $(2\pi)^{(d+d'/2)(\lvert\Gamma_0\rvert-m)}$ | reproduced at one loop · `explore/taxonomy/one-loop/REPORT.md:15–25` · [polygon] PASS · polygon $(H,0)$: $K=(-1)^H\Delta/H!$ with $\Delta$ of order $H=\lvert\Gamma_1\rvert-1$, which saturates the bound |
| 18 | Prop 3.22 | contracted-graph factorization; $O_{\Gamma'}=0\Rightarrow O_\Gamma=0$; the $L\to\infty$ limit exists | not reproduced |
| 19 | Prop 3.23 | connected Laman, $d'\ge1$, $h_1$ odd $\Rightarrow O_{(\Gamma,n)}=0$ | `explore/circuit-general/topological/REPORT.md:121–123; notes/flagship/flagship.tex:463` · [topo_van] PASS · check V2 ($T=1$, $n$ odd): $\mathrm{Pf}_{\rm odd}=0$ and reflection sign $(-1)^n$; control $T=1$, $n$ even is nonzero |
| 20 | Lemma 3.24 | $d=0,d'=2$, $h_1\ge1$: $\int_{(\mathbb R^2)^{\lvert\Gamma_0\rvert-1}}\tilde W((\Gamma,n),1)=0$ | reproduced (conclusion only) · `explore/circuit-general/topological/REPORT.md:121` · [topo_van] PASS · REPO: integrand $\Omega=0$ pointwise at $(H,T)=(0,2)$, $n\le3$. The explicit $P_t=\frac i{8\pi}e^{-z\bar z/4t}(\dots)$ and the proof's exactness identity are not reproduced (CANDIDATE, symbolic) |
| 21 | Prop 3.26 | connected Laman, $d'\ge2$, $\lvert\Gamma_0\rvert\ge3\Rightarrow O_{(\Gamma,n)}=0$ | `explore/circuit-general/topological/REPORT.md:91–98, 119–123` · [topo_van] PASS · [topo_rho2] PASS · check V1, $\kappa=0$ only (the $\kappa\ne0$ integrand is nonzero, as a control). All-$n$ argument via $\rho_n\wedge\rho_n=0$ [drv]. t1_rho_square takes 196 s |
| 22 | Thm A.6 | $\det M_\Gamma(t)=\sum_T\prod_{e\notin T}t_e/\prod_et_e$, $M_{ij}=\sum_e\rho^e_it_e^{-1}\rho^e_j$ | not reproduced |
| 23 | Cor A.7, Cor A.8 | $(M^{-1})^{ij}=\sum_{C\in{\rm Cut}(\{i,j\},\{\lvert\Gamma_0\rvert\})}\prod_{e\in C}t_e/\sum_T\prod_{e\notin T}t_e$; $\lvert(d_\Gamma^{-1})^{ej}\rvert\le2$ | not reproduced |
| 24 | Def A.10 (73), (74); proof of Thm 3.27 | $(d+d')\lvert\Gamma'_0\rvert\ge(d+d'-1)\lvert\Gamma'_1\rvert+d+d'+1$, with equality for $\Gamma$ $\Leftrightarrow\lvert\Gamma_1\rvert=Dh_1+1$, $\lvert\Gamma_0\rvert=(D-1)h_1+2$, $D=d+d'$ | `deepen/normalization/verify/VERIFY.txt:133; notes/flagship/flagship.tex:472; code/htk/CONVENTIONS.md:35` · [enum] PASS · [v5_assembly] PASS · [cs5_paper] PASS · $D=2,3$, $n\le6$; 50,650 induced-subset inequalities; $h_1=0$ gives only the interval |
| 25 | Rem A.11 | $d+d'=2$: these are the classical (planar-rigidity) Laman graphs | `results/graph_counts.txt:1–6; PLAN.md:107` · [enum] PASS · counts $1,1,3,13,70,608$ for $n=1..6$ equal the Laman numbers; runtime not stated |
| 26 | Lemma B.10 | $\tilde\xi=\xi^2/\sqrt{\sum\xi^4}$, $\tilde\rho=\rho^2\sqrt{\sum\xi^4}$ | not reproduced |

## arXiv:2302.14292 Fernández; HTML sequential [PDF]

| id | number | statement | REPO reproduction |
|---|---|---|---|
| F1 | §3 after (8) [after 3.1] | dim J[m,n] = −(m+n), dim J̃ = −2−(m+n); spin 1−(m+n)/2, −1−(m+n)/2 | inapplicable (quantum-number assignment) |
| F2 | (12)–(14) [4.4–4.6] | $J_b[r,s](z)J_c[m,n](w)\sim\frac{f^a_{bc}}{z-w}J_a[r{+}m,s{+}n]$; same for $\tilde J_bJ_c\to\tilde J_a$ | not reproduced |
| F3 | §5, fn 5 [§5] | GS cancellation iff g ∈ {sl2, sl3, so8, exceptional}; $\mathrm{Tr_{adj}}X^4=\lambda_\mathfrak g^2(\mathrm{Tr_{fun}}X^2)^2$ | inapplicable (rep. theory cited from [10]) |
| F4 | (15),(17),(19), fn 4 [5.1,5.3,5.5] | $\frac{\lambda_\mathfrak g}{(2\pi i)\sqrt{12}}\eta\mathrm{Tr}(\mathcal A\partial\mathcal A)$; spacetime $\frac{\lambda_\mathfrak g}{2\pi i\sqrt6}\rho\mathrm{Tr}F\wedge F$; $S=S[\mathcal A,\mathcal B]+iS[\eta,\mathcal A]$ | inapplicable (twistor→spacetime reduction from [10]) |
| F5 | fn 7 | 1-loop corrections contain no E, F and exactly one extra J̃ | inapplicable (ħ-scaling selection rule) |
| F6 | §7 after (22), Fig. 7 | BRST variation of the bulk triangle vanishes in a 6d holomorphic theory [21] | not reproduced |
| F7 | (25)–(26) [7.3–7.4] | $P=\frac{1}{(2\pi)^2}\frac{\epsilon\bar Z d\bar Z d\bar Z}{\|Z-W\|^6}$, $\frac1{2\pi i}\bar\partial p=-\delta^{(3)}$, $\int d^3Z\,\delta=1$ | not reproduced |
| F8 | (27)–(28) [7.5–7.6] | contraction terms ∝ $\epsilon_{\dot\alpha\dot\beta}\bar v^{\dot\alpha}\bar v^{\dot\beta}=0$; only the boundary term survives | not reproduced |
| F9 | after (30) [7.8]; App. B | only r+s+m+n=0 contributes (dim −2); for J̃J (dim −4) only (0,0,0,0) | not reproduced |
| F10 | (32) [7.10] | $\mathcal M_{0000}=-(\frac1{2\pi i})^2(\frac1{4\pi^2})^3\frac14\cdot8\,\bar z_{12}d\bar z_0\,\mathcal I$ | not reproduced |
| F11 | (34)–(35) [7.12–7.13] | form structure $=8[\bar v_x,\bar v_y]\bar z_{12}d\bar z_0d\bar z_xd^2\bar v_xd^2\bar v_y$ | not reproduced |
| F12 | (36)=(53) [7.14=A.7] | $\mathcal I=-\frac{(-2\pi i)^6}{(2!)^36}\frac{3z_0+z_{12}/2}{\|z_{12}\|^2}$; $\mathcal M_{0000}=\frac{1}{96\pi^2}(\frac{3z_0}{z_{12}}+\frac12)d\bar z_0$ | `explore/line-defects/chain.py:132–136,144; README.md:16–25` · [ld_chain] PASS · $z_1=w$, $z_2=z$; $3z_0+z_{12}/2=2w+z$; factor $\bar z_{12}/\|z_{12}\|^2=1/(w-z)$ implicit |
| F13 | (47) [A.1] | Feynman parametrization | inapplicable (standard identity) |
| F14 | (48)–(51) [A.2–A.5] | intermediate: $\frac{5!}{(2!)^2}\int t^2(1-t)^2$; $(-2\pi i)^3$ per angular integral; $-\frac{4!(-2\pi i)^3}{(2!)^3}\int t^2(1-t)(tz_1+(1-t)z_2)$ | not reproduced |
| F15 | (52) [A.6] | $\mathcal I=-\frac{(-2\pi i)^6}{(2!)^3\|z_{12}\|^2}\int_0^1(t^2z_1+t(1-t)z_2)dt$ | `README.md:20–23; chain.py:132–133` · [ld_chain] PASS · simplex integral ∫((1−u)w+uz) = w/3+z/6, same prefactor |
| F16 | (37) [7.15] | anomaly $=\frac1{2\pi i}\frac1{96\pi^2}\int(3z_0C^{cd}_{ab}{:}J_c\tilde J_d{:}+K^{ef}f^d_{ae}f^c_{bf}f^l_{cd}\tilde J_l)$ | not reproduced |
| F17 | (38)–(40) [7.16–7.18] | $K^{ab}f^e_{ad}f^d_{bc}=2h^\vee\delta^e_c$ ⇒ second term → $h^\vee f^c_{ab}\tilde J_c$ | not reproduced |
| F18 | (43)–(44) [7.21–7.22], α | $J_b[0,1](z)J_a[1,0](w)\sim\frac{\alpha}{z-w}C^{cd}_{ab}{:}J_c\tilde J_d{:}$, $\alpha=\frac1{32\pi^2}=-\frac{3}{2(2\pi i)^2 12}$ | reproduced (kernel level) · `chain.py:145 (M without z-insertion = 1/(32π²(w−z))); check_gauge.py (M₁ = −1/2, α = −M₁/16π²); README.md:25` · [ld_chain] PASS · color and residue matching in prose only |
| F19 | (43)–(45) [7.21–7.23], β | $+\frac{\beta}{(z-w)^2}f^c_{ab}\tilde J_c+\frac{\beta}{2(z-w)}f^c_{ab}\partial\tilde J_c$, $\beta=\frac{h^\vee}{48\pi^2}$ | partial · `chain.py:144 (constant ½·1/96π²; M₂ = −1/6); README.md:25 (prose)` · [ld_gauge] PASS · [ld_chain] PASS · h^∨ reduction (F17) not coded |
| F20 | fn 8 (and fn 2) | α matches Costello–Paquette [6] after normalization | `cartan_residue.py:39 (C = −1/(8(2πi)³)); README.md:57 ((2πi)C = 1/(32π²), prose)` · [ld_cartan] PASS · cross-check: `higher_f/README.md:66,73` seed 1/(32π²) (2412.17168) |
| F21 | App. B, unnumbered | $\mathcal M_{0000}(x^0x^1,y^2d\bar y^0)=-\mathcal M_{0000}(x^0x^2,y^1d\bar y^0)$ | reproduced (implicitly) · `check_gauge.py:31–43 (hol (1,0,0,1) vs (0,1,1,0): ∓(1/48, 1/96))` · [ld_gauge] PASS |
| F22 | (46)=(57),(58); (55) [7.24=B.4,B.5; B.2] | $\tilde J_b[0,1](z)J_a[1,0](w)\sim\frac{\alpha}{z-w}K^{fe}f^c_{ae}f^d_{bf}{:}\tilde J_c\tilde J_d{:}$; for $\tilde J[1,0]J[0,1]$, coefficient $-\alpha$ | not reproduced |
| F23 | (60) [C.2] | $\mathcal M=-\frac14(\frac1{2\pi i})^2(\frac1{4\pi^2})^3 8\bar z_{12}d\bar z_0\frac{(2+k_1+k_2)!(2+l_1+l_2)!}{4k_1!k_2!l_1!l_2!}\mathcal I$ | not reproduced |
| F24 | unnumbered after (61); (62)–(63) [C.3–C.5] | Y-integral $\frac{(5+l_1+l_2)!}{2(2+l_1+l_2)!}\int\ldots$; selection a=b, c=d+1 / a=b+1, c=d | not reproduced |
| F25 | (64) [C.6] | $\sum_{ac}\frac{a!c!(m+n-a-c)!(a+c-1)!(2+l_1+l_2-a-c)!}{2(2+l_1+l_2)!(m+n)!}(-2\pi i)^3\mathcal I_{\mathbb C^3}$ | not reproduced |
| F26 | (66)–(67) [C.8–C.9] | $\mathcal I_{\mathbb C^3}=\frac{(-2\pi i)^3}{\|z_{12}\|^2}\frac{(r+m-a)!(s+n-c)!C}{(2+k)!(2+l-a-c)!(2+m+r+n+s-a-c)!}$, C as printed | not reproduced |
| F27 | after (67) [C.9] | selection m+r = k₁+l₁+1, n+s = k₂+l₂+1 | not reproduced |
| F28 | (68) with M₁, M₂, Σ̃ [C.10] | $\mathcal M=-\frac1{16\pi^2}(\mathcal M_1\frac{z_0}{z_{12}}+\frac12\mathcal M_2)d\bar z_0$ | `check_gauge.py:13–43; README.md:25` · [ld_gauge] PASS · 3,696 coefficients, r+s+m+n = 2..8; 25 longitudinal tests are a REPO extension beyond the paper |
| F29 | unnumbered general OPE after (68) | $JJ\sim\sum\frac{-1}{16\pi^2(z-w)}K(ff\mathcal M_1^{kl}+ff\mathcal M_1^{lk}){:}J\tilde J{:}-\frac{\mathcal M_2^{kl}}{8\pi^2}h^\vee f(\ldots)\tilde J$; $\tilde JJ\sim\sum\frac{-\mathcal M_1}{16\pi^2(z-w)}Kff{:}\tilde J\tilde J{:}$ | not reproduced |

## arXiv:2211.06417 Bittleston

| id | number | statement | REPO reproduction |
|---|---|---|---|
| B1 | (1.1)=(3.13)=(A.13) | $\mathrm{Split}^{1\text{-loop}}_+=\frac{4t(1-t)}{180(4\pi)^2}\frac{[12]^4}{\langle12\rangle^2}$ | inapplicable (4d loop amplitude) |
| B2 | (3.12) | $\mathcal M_3^{1\text{-loop}}(1^+2^+3^+)=\frac{i}{180(4\pi)^2}\frac{[12][23]^2[31]^2}{\langle12\rangle}$ | inapplicable (4d amplitude) |
| B3 | (3.6)=(A.10) | $\mathrm{Split}^{\rm tree}_-=-\frac{[12]}{4t(1-t)\langle12\rangle}$, $\mathrm{Split}^{\rm tree}_+(1^-2^+)=-\frac{4t^3[12]}{(1-t)\langle12\rangle}$ | inapplicable (4d amplitude) |
| B4 | (3.7), (3.11) | no 1-loop split in the true limit; Split^{1-loop} → 0 | inapplicable (4d amplitude) |
| B5 | (3.16) | tree splits at t = ½, ⟨12⟩ = √2 z₁₂, reproduce (2.21) | inapplicable (amplitude–OPE dictionary) |
| B6 | (2.21), (2.28)–(2.29) | $w[p,q](z)w[r,s](0)\sim\frac{ps-qr}{z}w[p{+}r{-}1,q{+}s{-}1]$; same for $w\tilde w$; $\tilde w\tilde w\sim0$ | not reproduced |
| B7 | (2.25) | $\sum p(n-q+1)w[m,n]D_{p,q}hD_{m+1-p,n+1-q}h=\frac12\sum(ps-qr)w[\ldots]D_{p,q}hD_{r,s}h$ | not reproduced |
| B8 | (2.22)–(2.23), (3.19)–(3.20), Tables 1–2, §2.2 | Ham(C²) brackets, decompositions, quantum numbers, generation (p+q ≤ 3, r+s ≤ 2), R_ℓ intertwiner | inapplicable (Lie / rep. theory) |
| B9 | fn 1, fn 16 | only the symplecton s = −1/4 deforms Ham(C²) | inapplicable (Lie deformation theory) |
| B10 | (2.30)=(2.33) | $\mathcal A=\frac{1}{4\cdot5!}(\frac{i}{2\pi})^3\int\mathrm{tr}(\mathbf s\partial\mathbf s^3)$ | not reproduced |
| B11 | §2.3 text | the η loop doubles the anomaly coefficient | not reproduced |
| B12 | (2.38) | $\delta S=-\frac{\mu^2}{8\pi i}\int\mathrm{tr}(\mathbf s\partial\mathbf s)\mathrm{tr}(\partial\mathbf s^2)$ | not reproduced |
| B13 | (2.39) | tr X⁴ = ½ (tr X²)² for the sl2 fundamental | inapplicable (trace identity) |
| B14 | (2.40)=(6.3)=(6.24) | $\mu^2=\frac1{5!}(\frac{i}{2\pi})^2$ | not reproduced |
| B15 | (2.43)=(6.2) | $\frac{\mu}{\sqrt2}\rho R\wedge R+\frac12(\Delta\rho)^2$ | inapplicable (twistor→spacetime reduction) |
| B16 | (3.18), (3.21), (3.22) | $w[p,q](z)w[r,s](0)\sim\frac{2}{5\pi^2}\frac{R_4(p,q,r,s)}{(4!)^2}(\frac{\tilde w[p{+}r{-}4,q{+}s{-}4]}{z^2}+\frac{\partial\tilde w}{2z})$ | reproduced (p+q=r+s=4 case) · `subject/literature/repro_bittleston_alpha.py` · [lit_bitt] PASS · α = 2/(5π²); general R_4(p,q,r,s)/(4!)² not reproduced; REPO README.md:35 calls α a simple-pole coefficient |
| B17 | (4.6)=(B.13); (B.8)–(B.12) | general R₄/(4!)² structure, α_{m,n} = α_{5,5} | not reproduced · CANDIDATE (defect boxes at other jets, e.g. R₄(3,1,1,3)/(4!)² = −1/4); (4.6) prints w̃[p+r−4, r+s−4] and 1/z instead of 1/(2z) |
| B18 | §4.1; (B.4), (B.6), (B.10) | no correction for m+n ≤ 2; at worst simple poles for m+n ≤ 3; linear terms need m,n ≥ 5, bilinear m,n ≥ 4; w̃w̃ undeformed at all loops | inapplicable (sl2⋉Heisenberg / dilation selection rules) |
| B19 | (4.9)–(4.13), Prop. 1 | ∮ = z₂(9w[2,2] + β₄₄ w[0,0]w̃[0,0]); $z_2w[2,2]w[2,2]\sim\frac{\alpha}{6z_2}\tilde w[0,0]$; lhs (3/2)α w̃[0,0]; 6w[4,1]; rhs 0 | not reproduced |
| B20 | (4.14) | lhs 6α w̃[1,0], rhs 0 | not reproduced |
| B21 | (4.16) | β^{2,2}_{5,5} = 2α | not reproduced |
| B22 | (5.7)–(5.9) | $P=\frac{\varepsilon\bar Zd\bar Zd\bar Z}{4\pi^2\|Z\|^6}=\frac1{8\pi^2}\bar\partial^\dagger\frac{d^3\bar Z}{\|Z\|^4}$, $\bar\partial P=2\pi i\bar\delta^3$, $\int d^3Z\bar\delta^3=-1$ | not reproduced |
| B23 | (5.12)–(5.13) | $P_{12}P_{24}$ form $=-2[\bar v\bar v][d\bar vd\bar v]d\bar z_{12}d\bar z_{24}=0$: no contraction terms | not reproduced |
| B24 | §5.3 | bulk triangle (Fig. 8b) vanishes [48] | not reproduced |
| B25 | (5.16) | three-propagator form $=8[\bar v_2\bar v_3](\bar z_{12}d\bar z_{23}d\bar z_{34}-\ldots)d^4\bar v$ | not reproduced |
| B26 | (5.17), (C.3), (C.12) prefactor | $\frac{2^23^2\bar z_{14}d\bar z_0}{\pi^8}\int\ldots$ | not reproduced |
| B27 | (5.18) | $\mathcal I_{1001}=-\frac{(9z_{14}+70z_0)d\bar z_0}{70\pi^2z_{14}}$, $\mathcal I_{0110}=-\frac{(2z_{14}+28z_0)d\bar z_0}{70\pi^2z_{14}}$ | `via B54, B56; subject/literature/repro_bittleston_alpha.py` · [ld_chain] PASS · [lit_bitt] PASS · $z_{14}=w-z$, $z_0=\frac{w+z}2$ |
| B28 | (5.19)–(5.22) | (5.20) $=\frac{1}{2\pi i}(-\frac1{10\pi^2})(\tilde w[0,0]+5z_0{:}\{\cdot\}{:}+2z_0{:}\{\cdot\}{:})$; (5.22) $=\frac{1}{2\pi i}(-\frac1{5\pi^2})(\tilde w[0,0]+7z_0(\ldots))$ | reproduced ((5.22) total) · `subject/literature/repro_bittleston_alpha.py` · [lit_bitt] PASS · Σ Fig.10a+10b = (1/2πi)(−1/(5π²))(w̃[0,0] + 7z_0(:w[1,0]w̃[0,1]: + :w[0,1]w̃[1,0]:)); OPE (2.21), z_{14}=w−z, z_0=(w+z)/2 |
| B29 | (5.24) | bilocal $=\frac1{4\pi i}\int(\alpha\tilde w[0,0]+2\beta^{2,2}_{5,5}z_0(\ldots))$ | `subject/literature/repro_bittleston_alpha.py` · [lit_bitt] PASS |
| B30 | (5.25), α | α = 2/(5π²) by the defect route | `subject/literature/repro_bittleston_alpha.py; explore/line-defects/chain.py:138–143` · [lit_bitt] PASS · [ld_chain] PASS · (5.22)+(5.24)=0 ⇒ α/2 = 1/(5π²) |
| B31 | (5.25), β | β^{2,2}_{5,5} = 7/(5π²) | `subject/literature/repro_bittleston_alpha.py` · [lit_bitt] PASS · (5.22)+(5.24)=0 ⇒ β = 7/(5π²) |
| B32 | §5.3 text | β₄₄ = 3/(8π²), from (C.15) l.1 | `subject/literature/repro_bittleston_alpha.py` · [lit_bitt] PASS · β₄₄ = −(C.15 l.1 residue) = 3/(8π²); text "w[3,0], w̃[0,3]" should read w[0,3] |
| B33 | §5.3 text | χ ~ (v¹)⁴ gives β^{2,2}_{5,5} matching (5.25) | `subject/literature/repro_bittleston_alpha.py` · [lit_bitt] PASS · χ~(v¹)⁴: w̃[0,0] coefficient 0, β = 7/(5π²) |
| B34 | (6.5a–d)=(D.8),(D.15) | tree OPEs we, wf (with (p+q)/(r+s+2) terms), ef, ff | not reproduced · classical; (D.15) prints e[p+q,r+s] vs (6.5b) e[p+r,q+s] |
| B35 | (6.6a–c)=(D.23),(D.28) | counterterm OPEs ∝ μR₂, μR₃ | not reproduced |
| B36 | (D.5), (D.10), (D.14), (D.20), (D.24)–(D.25) | intermediate classical and counterterm variations | not reproduced |
| B37 | (6.13)–(6.22) | Prop. 2 coefficients: 9, 18μ, −36μ, −24μ, 2, −288μ, 12μ, 9(e[2,2]−4μw̃), 108μ−432μ², 6, 4μ, 72μ, −9, 36μ, 396μ+144μ² | not reproduced |
| B38 | (6.12)=(6.23)=(6.25) | α+γ = −384μ² = 4/(5π²) | not reproduced |
| B39 | (6.26) | β^{2,2}_{5,5} + δ^{2,2}_{5,5} = 2(α+γ) + 6/(5π²) = 14/(5π²) | not reproduced |
| B40 | (6.27) | μ₁² = (3/2)μ² | not reproduced |
| B41 | (6.28)–(6.30) | α+2γ = −384μ₁² = 6/(5π²) ⇒ α = γ = 2/(5π²); β^{2,2} = δ^{2,2} = 7/(5π²) | not reproduced |
| B42 | (6.31) | dim R_s − 2 dim R_f + 2 dim g + 2 = 0 | not reproduced |
| B43 | (6.32) | tr_{R_s}X^k − 2tr_{R_f}X^k + 2tr_g X^k = 0, k = 4, 2 | not reproduced |
| B44 | (6.33) | Split(½) = (dim R_s − 2 dim R_f + 2 dim g + 2)[12]⁴/(360(4π)²⟨12⟩²) | inapplicable (4d amplitude) |
| B45 | (A.2) | $\mathcal M_4^{\rm tree}=-i\frac{\langle12\rangle^6[34]}{\langle13\rangle\langle14\rangle\langle23\rangle\langle24\rangle\langle34\rangle}$ | inapplicable () |
| B46 | (A.3)–(A.8) | 5-point 1-loop mostly-plus amplitude: R^{(1)} with 1/180, R^{(2)} with 1/60, Δ with 6, 7 | inapplicable () |
| B47 | (A.9)–(A.12) and text | holomorphic collinear limit; double pole only from the constant in (A.8); σ = (345), (354) non-singular | inapplicable () |
| B48 | (C.1)–(C.2) | Feynman trick; $\int\prod dr\,r^{\alpha-1}(1+\sum r)^{-\sum\alpha}=\prod\Gamma(\alpha_i)/\Gamma(\sum\alpha_i)$ | inapplicable (standard identities) |
| B49 | (C.4) | $\frac{7!}{2!4!}\int t^2(1-t)^4\int d^6\tilde Y\ldots(\|\tilde Y\|^2+t(1-t)\|X-Z\|^2)^{-8}$ | not reproduced |
| B50 | (C.5)–(C.6) | invariant piece $=3x^2(\bar x^1)^2t^2\|\tilde y^2\|^2(\|\tilde y^2\|^2+t^2\|x^2\|^2)$ | not reproduced · (C.5) left side misprinted (should be (y²)³ȳ¹ȳ²) |
| B51 | (C.7)–(C.8) | Y-integral $=\frac{(-2\pi i)^3x^2(\bar x^1)^2}{4!}(\|X-Z\|^{-6}+3\|x^2\|^2\|X-Z\|^{-8})$ | not reproduced |
| B52 | (C.9) | X Feynman form with $\frac{7!}{2!(4!)^2}$, $\frac{8!\,3}{3!(4!)^2}$ | not reproduced |
| B53 | (C.10) | $=\frac{(-2\pi i)^6}{\|w-z\|^2}\int s^3(1-s)(sw+(1-s)z)(\ldots)=-\frac{\pi^6(22w+13z)}{1260\|w-z\|^2}$ | reproduced (implicitly) · `chain.py:138 (integral/(−2πi)⁶ = (22w+13z)/80640); subject/literature/repro_bittleston_alpha.py` · [ld_chain] PASS · [lit_bitt] PASS |
| B54 | (C.11) | $\mathcal I_{1,0,0,1}(w,z;x^0(x^1)^4,(y^2)^4)=-\frac{22w+13z}{35\pi^2(w-z)}$ | `chain.py:138,141–143; README.md:27–33; subject/literature/repro_bittleston_alpha.py` · [ld_chain] PASS · [lit_bitt] PASS |
| B55 | (C.12)–(C.13) | integrand of $\mathcal I_{0110}$; invariant piece $3t^2(x^2)^2(\bar x^1)^3\|\tilde y^2\|^2$ | not reproduced · (C.12) has (y¹)², should be (ȳ¹)²; direct expansion gives 3t⁴, not 3t² |
| B56 | (C.14) | $\mathcal I_{0,1,1,0}=-\frac{2(4w+3z)}{35\pi^2(w-z)}$ | `chain.py:139,141–143; README.md:27–33; subject/literature/repro_bittleston_alpha.py` · [ld_chain] PASS · [lit_bitt] PASS · printed intermediate prefactor 2³3² contradicts (C.12) and the final value; REPO's 36 = 2²3² gives both −π⁶(4w+3z)/630 and the final |
| B57 | (C.15) l.1 | $\mathcal I_{0,0,0,0}(w,z;(x^1)^3,(y^2)^3)=-\frac{3}{16\pi^2(w-z)}$ | `chain.py:140–143; README.md:27–33; subject/literature/repro_bittleston_alpha.py` · [ld_chain] PASS · [lit_bitt] PASS · REPO built the integrand itself: hol (2,0,0,2), bar (0,1,1,0), den (4,3,4), prefactor 81/64 |
| B58 | (C.15) l.2 | $\mathcal I_{1,0,0,1}(w,z;(x^1)^4,(y^2)^4)=-\frac{1}{\pi^2(w-z)}$ | `subject/literature/repro_bittleston_alpha.py (chain.integrated: hol (3,0,0,3), bar (1,1,1,1), den (5,3,5), no linear x, pref 36)` · [lit_bitt] PASS |
| B59 | (C.15) l.3 | $\mathcal I_{0,1,1,0}(w,z;(x^1)^3,(y^2)^3)=-\frac{2}{5\pi^2(w-z)}$ | `subject/literature/repro_bittleston_alpha.py (bar (0,2,2,0), otherwise as l.2)` · [lit_bitt] PASS · value −2/(5π²(w−z)) with (x¹)⁴,(y²)⁴; printed powers ³ inconsistent |

## arXiv:2201.02595 Costello–Paquette

| id | number | statement | REPO reproduction |
|---|---|---|---|
| 1 | (1.1.1) | $\mathrm{tr}(BF_-)-\frac12(\Delta\rho)^2-\frac{\sqrt{10}h^\vee}{8\pi\sqrt3\sqrt{\dim\mathfrak g+2}}\rho\,\mathrm{tr}F^2$; coefficient $=\lambda_{\mathfrak g}/(8\pi\sqrt3)$ | not reproduced |
| 2 | (1.2.1)=(4.1.8),(4.1.16),(6.4.6),(6.4.7),(7.0.2),(7.0.3) | $J^a[r,s](0)J^b[t,u](z)\sim\frac1zf^{ab}{}_cJ^c[r{+}t,s{+}u]$; same with $\widetilde J^b\to\widetilde J^c$ | not reproduced · Sign opposite to (4.1.8). Normalization is the constant of (6.4.5), "absorbed". README.md:48: C is unchanged under a common sign flip of the tree pole. |
| 3 | (6.4.2) | $A_a[l,k]=\frac{3}{16\pi i}\frac{\bar z\,ds-\frac12s\,d\bar z}{(\|z\|^2+s^2)^{3/2}}$ (typo-corrected [11] (5.7)) | reproduced (partial: numerator) · `explore/physics/3dN2-supercharge/REPORT.md:46–57` · [n2_norm] PASS · REPO: CDG (5.7) as printed is not d′-closed; closure forces $2\bar z\,dt-t\,d\bar z\propto\bar z\,ds-\frac12s\,d\bar z$. REPO constant is $\frac1{8\pi i}(2\bar zdt-td\bar z)dz/\|x\|^3$ (bulk, GKW); paper has $\frac3{32\p |
| 4 | (6.4.3)–(6.4.5) | $\int_{z',s>0}\frac{s\,ds\,dz\,d\bar z'}{(\|z'\|^2+s^2)^{3/2}(\|z-z'\|^2+s^2)^{3/2}}=c/\|z\|^2$, $c\ne0$ not stated | not reproduced |
| 5 | (1.2.2)=(7.3.5), line 1 | $J_a[1,0](0)J_b[0,1](z)\sim\frac CzK^{fe}f^c_{ae}f^d_{bf}(\widetilde J_cJ_d+J_c\widetilde J_d)$, $[t_a,t_b]=0$, "C not determined" | reproduced; repo finds $C=-\frac{1}{8(2\pi i)^3}$ · `explore/line-defects/README.md:39–55; PLAN.md:276` · [ld_cartan] PASS · 2201 OPE normalization. $C=-3\hat\lambda^2/(2\lambda^2)$. $(2\pi i)C=\frac1{32\pi^2}=\alpha_{\rm Fern}$ (README:57; chain.py:145 `gauge_box(...,0,0)==(1/32,)`). Equals $-C_{2204\,(21)}$. |
| 6 | (1.2.2)=(7.3.5), line 2 | $J_a[1,0](0)\widetilde J_b[0,1](z)\sim\frac CzK^{fe}f^c_{ae}f^d_{bf}\widetilde J_c\widetilde J_d$ | reproduced (common C) · `explore/line-defects/README.md:57` · [ld_cartan] PASS · REPO: "the residue fixes the common C in both lines". The $J\widetilde J$ line is not computed separately. |
| 7 | (7.3.1)–(7.3.2) | hCS: anomaly $\hbar\int_{w=0}\epsilon_{ij}\partial_{w_i}A^a\partial_{w_j}c^bK^{fe}f^c_{ae}f^d_{bf}J_cJ_d$, cancelled by $J_a[1,0]J_b[0,1]\simeq\frac1zfJ[1,1]+\hbar\frac1zKffJ_cJ_d$ | not reproduced |
| 8 | (1.2.3)=(3.0.4) | $\mathrm{Tr}_{ad}X^4=\lambda_{\mathfrak g}^2\mathrm{tr}(X^2)^2$ (minimal trace); stated for SU(2), SU(3), SO(8), exceptional | reproduced (partial) · `explore/physics/anomalies/q2-insertion/README.md:126–135; explore/physics/anomalies/REPORT.md:81–82, 88–90; explore/taxonomy/one-loop/casimirs.log:18, 22` · [sl23] PASS · [assemble_cl] PASS · [jacobi_ward] PASS · [casimirs] PASS · [ward8d] PASS · G2, F4, E6–E8: $2(\dim+2)\sum\alpha^4=5(\sum\alpha^2)^2$ on polarized root components. $\mathfrak{sl}_N$: $2(Np_4+3p_2^2)$. $\mathfrak{so}_N$: $T_1=\frac{N-8}{48}\mathrm{tr}x^4+\frac1{16}(\mathrm{tr}x^2)^2$. The "only th |
| 9 | (1.2.4) | $\lambda_{\mathfrak g}=\sqrt{10}h^\vee/\sqrt{\dim\mathfrak g+2}$ | reproduced (partial, by conversion) · `q2-insertion/README.md:135; anomalies/REPORT.md:88–90` · [sl23] PASS · [assemble_cl] PASS · [jacobi_ward] PASS · [casimirs] PASS · [ward8d] PASS · Conversion (not stated in REPO): $T_1=\mathrm{Tr}_{ad}X^4/48$ and $C_A=2h^\vee$, so $\lambda^2=48T_1/(\mathrm{tr}X^2)^2$. Values: sl2 8, sl3 9, so8 3·4=12 ($\mathrm{tr}_{\min}=\mathrm{tr}_{\rm vec}/2$); exceptional $48c= |
| 10 | (1.2.6) line 1=(4.3.11) | $J^a[r,s](0)E[t,u](z)\sim\frac{\hat\lambda}z\frac{ts-ur}{t+u}\widetilde J^a[t{+}r{-}1,s{+}u{-}1]$ | not reproduced · Sign is opposite in (7.2.16). |
| 11 | (1.2.6) line 2=(4.3.11) | $J^aF[t,u]\sim-\frac{\hat\lambda}z\partial\widetilde J^a_{r+t,s+u}-\frac{\hat\lambda}{z^2}(1+\frac{r+s}{t+u+2})\widetilde J^a_{r+t,s+u}$ | not reproduced |
| 12 | (1.2.6) line 3=(4.3.8) | $J^aJ^b\sim\frac{\hat\lambda}zK^{ab}(ru{-}st)F_{r+t-1,s+u-1}-\frac{\hat\lambda}zK^{ab}(t{+}u)\partial E_{r+t,s+u}-\frac{\hat\lambda}{z^2}K^{ab}(r{+}s{+}t{+}u)E_{r+t,s+u}$ | not reproduced · (1.2.6) omits λ̂ on the last term; (4.3.8) and the REPO include it. |
| 13 | (4.3.5) | $[J^a_{r,s,k},J^b_{t,u,l}]\supset K^{ab}(k(u{+}t)-l(r{+}s))E_{r+t,s+u,k+l-1}+K^{ab}(ru{-}st)F_{r+t-1,s+u-1,k+l}$ | not reproduced |
| 14 | (4.3.6) | $[J^a_{r,s,k},E_{t,u,l}]=\frac{ts-ur}{t+u}\widetilde J^a_{t+r-1,s+u-1,k+l}$ | not reproduced |
| 15 | (4.3.7) | $[J^a_{r,s,k},F_{t,u,l}]=\frac{k(t+u+2)-l(r+s)}{t+u+2}\widetilde J^a_{r+t,u+s,k+l-1}$ | not reproduced |
| 16 | (7.2.15)–(7.2.16) | $\bar\partial(J^a_{r,s}e_z[k,l])=\delta\,(lr{-}ks)\widetilde J_a[k{+}r{-}1,l{+}s{-}1]$; $J^a[r,s](0)E[k,l](z)=\frac{\hat\lambda}z\frac{lr-ks}{k+l}\widetilde J_a$ | not reproduced · Sign opposite to (4.3.11). |
| 17 | (7.2.3), (7.2.5) | $re^1[r{-}1,s]+se^2[r,s{-}1]=\partial_ze_z[r,s]$; $E=-\frac{e_z}{r+s}$, $F=\frac{e_2[r+1,s]-e_1[r,s+1]}{r+s+2}$ | not reproduced |
| 18 | (4.1.1) | $\mathcal O^a_{\Delta_1}\mathcal O^b_{\Delta_2}\sim\frac{-if^{ab}_c}{z_{12}}\sum_nB(\Delta_1{-}1{+}n,\Delta_2{-}1)\frac{\bar z_{12}^n}{n!}\bar\partial^n\mathcal O^c_{\Delta_1+\Delta_2-1}$ | not reproduced |
| 19 | (4.1.4)–(4.1.6) | $[R^a_{k,n},R^b_{l,m}]=-if\binom{k'-n+l'-m}{k'-n}\binom{k'+n+l'+m}{k'+n}R^c_{k+l-1,m+n}$; $\hat R=(k'{-}m)!(k'{+}m)!R$ gives $[\hat R,\hat R]=-if\hat R_{k'+l',m+n}$ | not reproduced |
| 20 | (4.2.6), (4.2.9), (4.2.11), (6.5.2), (6.5.4), (7.0.4) | $w[m,n](0)w[r,s](z)\sim\frac1z(ms{-}nr)w[m{+}r{-}1,n{+}s{-}1]$; $w\widetilde w$ likewise; $\widetilde w\widetilde w\sim0$ | not reproduced · Index typos in (4.2.9) and (4.2.11) line 2; (7.0.4) writes $(rl-ks)$. |
| 21 | (5.2.6) | $L_k=-z^{k+1}\partial_z-\frac{k+1}2z^kv_i\partial_{v_i}$ | not reproduced |
| 22 | Table 1 | spin: $J$ $1-\frac{m+n}2$, $\widetilde J$ $-1-\frac{m+n}2$, $E,F$ $-\frac{m+n}2$; weight $\frac{m-n}2$; dim: $J,E$ $-m-n$, $\widetilde J,F$ $-m-n-2$ | not reproduced |
| 23 | (8.2.5)–(8.2.7) | $\partial_{v_1}J[k,l]=-kJ[k{-}1,l]$; $\langle\partial_{\bar u_1}O\|J[0,1]\rangle=-z$, $\langle\partial_{\bar u_2}O\|J[1,0]\rangle=z$; $J[1,1]$ pair $-z,+z$ | not reproduced |
| 24 | (8.3.6) | $H^0(\mathbb{PT},\mathfrak g\otimes\mathcal O\oplus\mathfrak g\otimes\mathcal O(-4))=\mathfrak g$ | not reproduced |
| 25 | text of §9, §10, §11 | $J[k,l]$ correlators: pole order ≤ $k{+}l$ at ∞; $\widetilde J[k,l]$: ≤ $2{+}k{+}l$ | not reproduced |
| 26 | (1.4.1)=(9.0.6) | $\langle\mathrm{tr}B^2\|\widetilde J_a[0,0]\widetilde J_b[0,0]\rangle=K^{ab}z_{12}^2$; insertions with $i{+}j>0$, or ≥3 $\widetilde J$, give 0 | not reproduced |
| 27 | (1.4.2) | $\langle\mathrm{tr}B^2\|\widetilde J^a\widetilde J^bJ^c\rangle=\frac{z_{12}^3}{z_{13}z_{23}}f^{abc}$ | not reproduced |
| 28 | (1.4.3)=(9.0.8), (9.0.1) | $\langle\mathrm{tr}B^2\|J\cdots\widetilde J_i\cdots\widetilde J_j\cdots J\rangle=\frac{z_{ij}^4}{z_{12}\cdots z_{n1}}\mathrm{tr}(t_{a_1}\cdots t_{a_n})$ | not reproduced · (1.4.3) omits the color trace. |
| 29 | (9.0.10) | inserting $J(z_{n+1})$ between $z_n$ and $z_1$ multiplies by $\frac{z_{n1}}{z_{n,n+1}z_{n+1,1}}$ | not reproduced |
| 30 | (1.5.1)=(10.0.2) | $\mathrm{tr}B^2(0)\mathrm{tr}B^2(x)\sim C\|x\|^{-2}\mathrm{tr}B^3$ | not reproduced |
| 31 | (1.5.2)=(10.0.3) | $\langle\mathrm{tr}B^3\|\widetilde J^a\widetilde J^b\widetilde J^c\rangle=f^{abc}z_{12}z_{13}z_{23}$ | not reproduced |
| 32 | (1.5.3)=(10.0.4) | $\langle\mathrm{tr}B^3\|V_1..V_n\rangle=-\frac16\sum\langle\mathrm{tr}B^2\|V_I\widetilde J^a(z)\rangle\langle\mathrm{tr}B^2\|J_a(z)V_J\rangle$ | not reproduced |
| 33 | (10.0.7)–(10.0.9) | n=3: $\sum_{\rm cyc}\langle\widetilde J\widetilde J^b(z)\rangle\langle J_b(z)\widetilde J\widetilde J\rangle=-3f^{a_1a_2a_3}z_{12}z_{13}z_{23}$ | not reproduced |
| 34 | (10.0.10)–(10.0.11) | $-3z_{12}z_{13}z_{23}\prod(z-z_i)=\sum_{\rm cyc}(z-z_1)^3z_{23}^3$, from $\sum_{\rm cyc}(z-z_1)z_{23}=0$ | not reproduced |
| 35 | (1.6.1), (1.6.5) | all-plus 4-point one-loop amplitude $\propto\frac{[12][34]}{\langle12\rangle\langle34\rangle}\mathrm{Tr}(t^{a_1}..t^{a_4})$+perms | not reproduced |
| 36 | (1.6.2)–(1.6.3), fn 4 | $\frac{[12]^2[34]^2}{q^4}$, $q^2=2p_1{\cdot}p_2$, $=\frac{[12][34]}{\langle12\rangle\langle34\rangle}\mathrm{tr}\,\mathrm{tr}$; $[12][34]\langle13\rangle\langle24\rangle=[13][24]\langle12\rangle\langle34\rangle$ | not reproduced |
| 37 | (1.6.4) | $\mathrm{tr}(t_{(a_1}t_{a_2})\mathrm{tr}(t_{a_3}t_{a_4)})=\lambda^2\mathrm{Tr}(t_{(a_1}..t_{a_4)})$ | not reproduced |
| 38 | (1.6.8), (1.6.10)=(11.0.14) | $J^a[1](z_1,\mu_1)J^b[1](z_2,\mu_2)\sim\frac{[12]}{\langle12\rangle}F[0,0]\mathrm{tr}(t^at^b)\hat\lambda$ | not reproduced |
| 39 | (1.6.11)–(1.6.12) | $\hat\lambda^2\frac{[12][34]}{\langle12\rangle\langle34\rangle}\mathrm{tr}\,\mathrm{tr}$+perms $=\frac{1}{(2\pi i)^312}\frac{[12][34]}{\langle12\rangle\langle34\rangle}\mathrm{Tr}(t^{(a_1}..t^{a_4)})$ | not reproduced |
| 40 | (1.6.14)=(11.0.3), (11.0.7); (11.0.2), (11.0.4) | $\langle(\Delta\rho)^2\|J_{a_1}..J_{a_n}\rangle=\frac1n\sum_{S_n}\frac{H_n(\sigma)\mathrm{Tr}(t_{a_{\sigma_1}}..)}{\langle\sigma_1\sigma_2\rangle..\langle\sigma_n\sigma_1\rangle}$ | not reproduced |
| 41 | (11.0.11)–(11.0.12) | n=4: $\sum_{S_4}\to4!\,\mathrm{Tr}(t_{(a_1}..t_{a_4)})\frac{[12][34]}{\langle12\rangle\langle34\rangle}$ | not reproduced |
| 42 | (11.1.1)–(11.1.4) | $F[0,0]=2\pi i\,\partial(\delta\,\epsilon^{ij}v_idv_j)$; $\langle\rho\|F[0,0]\rangle/2\pi i=-\|u\|^2$; $\langle\Delta\rho\|F[0,0]\rangle=-16\pi i$ | not reproduced |
| 43 | (1.7.3) | $\langle J^{a_1}..J^{a_n}\rangle_{WZW_k}=-k\,\mathrm{tr}(t^{a_1}..t^{a_n})/(z_{12}..z_{n1})+\dots$ | not reproduced |
| 44 | (3.0.3)=(3.0.7)=(12.0.1) | $\frac{\lambda}{4(2\pi i)^{3/2}\sqrt3}\int\eta\mathcal A\partial\mathcal A$ ($=\hat\lambda/2$), kinetic $\frac12\int\bar\partial\eta\,\partial^{-1}\eta$, cancels the twistor anomaly | not reproduced |
| 45 | (3.0.5)–(3.0.6) | $\frac12\int(\Delta\rho)^2+\frac{\lambda}{8\pi\sqrt3}\int d\rho\,CS(A)$; $\rho=\frac{i}{\sqrt{8\pi i}}\int_{\mathbb{CP}^1_x}\partial^{-1}\eta$ | not reproduced · Kinetic sign opposite to (1.1.1). |
| 46 | (3.0.8)–(3.0.10) | $\delta_\gamma\mathcal B$, $[\gamma,\chi]$, $[\chi_1,\chi_2]$ with coefficient $\frac{\lambda}{2(2\pi i)^{3/2}\sqrt3}=\hat\lambda$ | not reproduced |
| 47 | (12.0.2)–(12.0.5) | $\bar\partial\eta=C\delta_{v=0}$ ⇒ $J^aJ^b=\mathrm{tr}(t^at^b)\frac{1}{2\pi i}\frac{1}{z^2}\frac{C\lambda}{4(2\pi i)^{3/2}\sqrt3}$ | not reproduced |
| 48 | (12.0.6)–(12.0.9) | $\rho=\frac C{2\pi i}\log\|x\|^2$; coupling $\frac{\lambda}{8(2\pi i)^{3/2}\sqrt3}\rho F^2$; level $\frac C{2\pi i}$; $\log\|x\|^kF^2$ gives level $k$ | not reproduced |
| 49 | (1.2.5)=(4.3.4) | $\hat\lambda=\lambda/((2\pi i)^{3/2}\sqrt{12})$ | inapplicable (normalization definition) |
| 50 | (1.6.6)–(1.6.7) | $\langle\Delta\rho\|F[0,0]\rangle=C$, $\langle(\Delta\rho)^2\|FF\rangle=1$ | inapplicable (block normalization choice) |

## arXiv:2204.05301 Costello–Paquette

| id | number | statement | REPO reproduction |
|---|---|---|---|
| 1 | (1) | $-\frac{\sqrt5\,2h^\vee}{\sqrt{2(\dim\mathfrak g+2)}8\pi\sqrt3}\int\rho\,\mathrm{tr}F\wedge F$, $-\frac12\int(\square\rho)^2$ | not reproduced |
| 2 | (3), (S3), (S4) | $\langle ij\rangle=2\pi iz_{ij}$, $[ij]=-2\epsilon\tilde\lambda_i\tilde\lambda_j$; text has $\langle ij\rangle[ij]=2p_i{\cdot}p_j$, (S3) has $\langle12\rangle[12]=p_1{\cdot}p_2$ | inapplicable (conventions) |
| 3 | (4), (S2) | $J_a[\tilde\lambda_1](z_1)J_b[\tilde\lambda_2](z_2)\sim\frac{f^c_{ab}}{\langle12\rangle}J_c[\tilde\lambda_1{+}\tilde\lambda_2](z_1)$, same for $J\widetilde J$; $J_a(0)J_b(z)=-\frac{f^c_{ab}J_c}{2\pi iz}$ | not reproduced |
| 4 | (5) | $\mathrm{Split}^{[1]}_+(a^+,b^+)=-\frac{N_c}{96\pi^2}\frac{[ab]}{\langle ab\rangle^2}$ | not reproduced |
| 5 | (6)–(7) | $JJ\sim-\frac{N_c}{96\pi^2}\frac{[12]}{\langle12\rangle^2}f\widetilde J(\frac{z_1+z_2}2)=..+\frac{N_c}{192\pi^2}\frac{[12]}{\langle12\rangle}f\frac{\partial\widetilde J(z_1)}{2\pi i}$ | not reproduced |
| 6 | (8) | $J_a[1,0](z_1)J_b[0,1](z_2)\sim\frac{N_c}{48\pi^2}\frac{f\widetilde J_c}{\langle12\rangle^2}-\frac{N_c}{96\pi^2}\frac{f}{\langle12\rangle}\frac{\partial\widetilde J_c}{2\pi i}$ | reproduced (partial: double pole) · `explore/line-defects/README.md:25; PLAN.md:211` · [ld_gauge] PASS · [ld_chain] PASS · REPO $\beta=h^\vee/48\pi^2$ (Fernández normalization) = coefficient of $f\widetilde J/\langle12\rangle^2$ = $(2\pi i)D$, via Fernández (44) and fn 8. This conversion is not in the REPO. Derivative term not compared. |
| 7 | (10)–(11) | without axion: LHS of (9) $=0$, RHS $=-\frac{1}{2\pi i}\frac{N_c}{48\pi^2}\widetilde J_eK^{ab}f^e_{ad}f^d_{bc}\ne0$ | not reproduced |
| 8 | §VII text, fn 3 | one-loop corrections: no axion; one extra $\widetilde J$; OPEs with $J[0,0]$, $\widetilde J[0,0]$ undeformed (by dimension) | not reproduced |
| 9 | (12) | $J^a[r,s](0)E[t,u](z)\sim\frac{\hat\lambda}{2\pi iz}\frac{ts-ur}{t+u}\widetilde J^a[t{+}r{-}1,s{+}u{-}1]$ | not reproduced |
| 10 | (13) | $J^aF\sim-\frac{\hat\lambda}{2\pi iz}\partial\widetilde J^a_{r+t,s+u}-\frac{\hat\lambda}{2\pi iz^2}(1+\frac{r+s}{t+u+2})\widetilde J^a_{r+t,s+u}$ | not reproduced |
| 11 | (14) | $J^aJ^b\sim\frac{\hat\lambda K^{ab}}{2\pi iz}[(ru{-}st)F_{r+t-1,s+u-1}-(t{+}u)\partial E]-\frac{\hat\lambda K^{ab}}{2\pi iz^2}(r{+}s{+}t{+}u)E$ | not reproduced |
| 12 | (15) | $\lambda^2=10h^{\vee2}/(\dim\mathfrak g+2)$ (Okubo) | reproduced (partial) · `as (a) #8–9` · [sl23] PASS · [assemble_cl] PASS · [jacobi_ward] PASS · [casimirs] PASS · [ward8d] PASS · conversion as (a) #9 |
| 13 | (17) | $J_a[1,0](0)J_b[0,1](z)=-\frac{C}{2\pi iz}K^{fe}(f^c_{ae}f^d_{bf}+f^d_{ae}f^c_{bf}){:}J_c\widetilde J_d{:}+\frac{D}{2\pi iz}\frac12f\partial\widetilde J+\frac{D}{2\pi iz^2}f\widetilde J$ | not reproduced |
| 14 | (18) | $J_a[1,0](0)\widetilde J_b[0,1](z)\simeq\frac CzK^{fe}f^c_{ae}f^d_{bf}{:}\widetilde J_c\widetilde J_d{:}$; $J_a[0,1]\widetilde J_b[1,0]\simeq-\frac Cz(\cdot)$ | not reproduced · (18) lacks the $-1/2\pi i$ of (17). |
| 15 | (20)–(21)=(S49), C | $C=\frac{3}{2(2\pi i)^312}=\frac{1}{8(2\pi i)^3}$ | reproduced (sign by convention) · `explore/line-defects/README.md:50–57; PLAN.md:276` · [ld_cartan] PASS · [ld_chain] PASS · 2204 OPE = 2201 OPE/(2πi), so the (17) C-term in 2201 normalization is $-C=-\frac1{8(2\pi i)^3}$ = REPO value. Also $\alpha_{\rm Fern}=\frac1{32\pi^2}=-(2\pi i)C$ (Fernández (44)); chain.py:145. |
| 16 | (21)=(S49), D | $D=-\frac{h^\vee}{(2\pi i)^312}$ | reproduced (by conversion) · `explore/line-defects/README.md:25; PLAN.md:211` · [ld_gauge] PASS · $(2\pi i)D=h^\vee/48\pi^2=\beta_{\rm Fern}$ (Fernández (44)). The Cartan probe cannot fix D because $f^d_{bc}=0$. |
| 17 | Prop. 1 | (19) holds iff $\mathrm{Tr}X^4=\lambda^2\mathrm{tr}(X^2)^2$ (with C, D as in (21)) | not reproduced |
| 18 | (22) | $\frac{[ij]}{\langle ij\rangle^2}\frac{h^\vee}{(2\pi i)^224}=-\frac{h^\vee}{96\pi^2}\frac{[ij]}{\langle ij\rangle^2}$; equals (5) at $h^\vee=N_c$ | not reproduced |
| 19 | (23) | $\langle\frac12\mathrm{tr}B^2\|1^-2^+..n^+\rangle=\frac{1}{192\pi^2}\sum_{i<j}\frac{[ij]\langle1i\rangle^2\langle1j\rangle^2}{\langle ij\rangle\langle12\rangle..\langle n1\rangle}\mathrm{Tr}_{\mathfrak g}(t_1..t_n)+S_{n-1}$ | not reproduced |
| 20 | after (23) | same formula with matter instead of axion, e.g. SU(2), $N_f=8$; Tr = adjoint − matter | not reproduced |
| 21 | (S6) | $J_a[1,0](0)J_c[0,0](w)\sim-\frac{\hat\lambda}{2\pi iw^2}K_{ac}E[1,0]+O(1/w)$ | not reproduced |
| 22 | (S8)–(S9), (S12)–(S17) | RHS of (19): $\hat\lambda^2K_{ac}\widetilde J_b+\hat\lambda^2K_{bc}\widetilde J_a+2\hat\lambda K_{ad}f^d_{bc}E[1,1]-f^g_{ad}f^d_{bc}D\widetilde J_g$ | reproduced (partial: λ̂² terms, Cartan colors) · `explore/line-defects/README.md:48` · [ld_cartan] PASS · REPO: "+λ̂² tr(X²)²" via each of E[1,0] and E[0,1] |
| 23 | (S21), (S25) | $F[0,0](0)J_c(w)\sim-\frac{\hat\lambda}{2\pi iw^2}\widetilde J_c$; LHS $\supset2\hat\lambda E[1,1]f^d_{ab}K_{cd}-\hat\lambda^2\widetilde J_cK_{ab}-\frac12Dff\widetilde J$ | reproduced (partial: λ̂² term, Cartan) · `README.md:48` · [ld_cartan] PASS · REPO: F[0,0] channel gives −λ̂² tr(X²)² |
| 24 | (S23)–(S24) | $\partial\widetilde J_d(0)J_c(w)\sim-\frac{f^e_{dc}\widetilde J_e}{2\pi iw^2}$; contributes $-\frac12Df^d_{ab}f^e_{dc}\widetilde J_e$ | not reproduced |
| 25 | (S26)–(S35) | C-term of LHS $=C\widetilde J_g(\mathrm{Tr}(t_at_bt_ct_g)+\mathrm{Tr}(t_bt_at_ct_g))$, adjoint traces | reproduced (partial: Cartan colors) · `explore/line-defects/README.md:41–46` · [ld_cartan] PASS · REPO: $K^{ij}\mathrm{tr}(X[[X,t_i],[[X,t_j],X]])=-\mathrm{Tr}_{ad}X^4$ (cartan_residue.py:30) |
| 26 | (S36)–(S41) | assembled (19); $\mathrm{tr}([t_a,[t_b,t_c]]t_g)=\frac1{2h^\vee}\mathrm{Tr}(\cdot)$; $\frac12D\,\mathrm{tr}=\frac D{4h^\vee}\mathrm{Tr}$ | not reproduced |
| 27 | (S42) | $C(\mathrm{Tr}_{abcd}{+}\mathrm{Tr}_{bacd})-\frac D{4h^\vee}\mathrm{Tr}([a,b][c,d])-\frac D{2h^\vee}\mathrm{Tr}([b,c][a,d])=\hat\lambda^2(K_{ac}K_{bd}{+}K_{ab}K_{cd}{+}K_{ad}K_{bc})$ | reproduced (partial: Cartan restriction $2C\mathrm{Tr}X^4=3\hat\lambda^2\mathrm{tr}(X^2)^2$) · `explore/line-defects/README.md:50–55` · [ld_cartan] PASS · REPO writes $-2C$ because $C_{2201}=-C_{2204}$. |
| 28 | (S43)–(S44) | $\mathrm{Tr}_{abcd}+\mathrm{Tr}_{acdb}+\mathrm{Tr}_{adbc}=\lambda^2(K_{ac}K_{bd}+K_{ab}K_{cd}+K_{ad}K_{bc})$ | reproduced (partial) · `explore/physics/anomalies/q2-insertion/README.md:126–133` · [jacobi_ward] PASS · [ward8d] PASS · exceptional algebras, polarized root components |
| 29 | (S45)–(S48) | $\frac32(\mathrm{Tr}_{abcd}{+}\mathrm{Tr}_{bacd})-\lambda^2K_3=-\frac12\mathrm{Tr}([a,d][b,c])-\frac14\mathrm{Tr}([b,a][c,d])$ | not reproduced · sign error; see problems |
| 30 | (S50) | $\langle\frac12\mathrm{tr}B^2\|\widetilde J^{a_1}..\widetilde J^{a_i}..J\rangle=\sum_{S_{n-1}}\frac{\langle1i\rangle^4}{\langle\sigma_1\sigma_2\rangle..\langle\sigma_n\sigma_1\rangle}(\cdot)$ | not reproduced |
| 31 | (S51)–(S52) | $-\frac{h^\vee}{96\pi^2}\sum_{i<j}\frac{[ij]\langle1i\rangle^2\langle1j\rangle^2}{\langle ij\rangle\langle12\rangle..\langle n1\rangle}\mathrm{Tr}_{\mathfrak g}(t_1..t_n)$; (S52) $=-\frac1n\sum_{S_n}..$ | not reproduced · Prefactor differs from (23) by a factor $-2h^\vee$. |
| 32 | (S53), (S55) | $\langle\frac12\mathrm{tr}B^2\|\widetilde J[1]J[1]J..J\rangle=0$ | not reproduced |
| 33 | (S54) | one-loop term $\widetilde J[1]J[1]\supset\frac{[12]}{\langle12\rangle}{:}\widetilde J\widetilde J{:}(z_1)$ | not reproduced |
| 34 | (S57)–(S59) | $J_{a_2}[1]J_{a_3}[1]=-\frac{[23]h^\vee}{\langle23\rangle^296\pi^2}f\widetilde J$; 3-point $=\frac{h^\vee}{96\pi^2}\frac{[23]\langle12\rangle^2\langle13\rangle^2}{\langle23\rangle\langle12\rangle\langle23\rangle\langle31\rangle}f_{a_1a_2a_3}$ | not reproduced |
| 35 | (S60)–(S61) | $\frac{1}{192\pi^2}\frac1n\frac{[23]\langle12\rangle^2\langle13\rangle^2}{\langle23\rangle}\sum_{S_n}\frac{\mathrm{Tr}_{\mathfrak g}(t_{a_{\sigma_1}}..)}{\langle\sigma_1\sigma_2\rangle..\langle\sigma_n\sigma_1\rangle}$ | not reproduced |
| 36 | §III text | SDYM at one loop: only $-\to++$ of [15] contributes; new $-+\to++$ and $--\to-+$ terms | not reproduced |

## arXiv:2306.01039 Budzik–Gaiotto–Kulp–Williams–Wu–Yu (semi-chiral)

| id | number | statement | REPO reproduction |
|---|---|---|---|
| 1 | (4)–(5), §2.1 | $\{Q_{\dot\alpha},S_{\dot\beta}\}=(\Delta+\frac32R)\epsilon_{\dot\alpha\dot\beta}-M_{\dot\alpha\dot\beta}$; shortening at $\Delta=M-\frac32R$; degrees $A_1:-2j-1$, $A_2:-1$, $B_1:0$; $H(Q)$ in degree $\le0$, killed by $M_{++}$ | inapplicable (superconformal representation theory) |
| 2 | (9), (10), (12) | $Q\mathcal O^{(k)}+\bar\partial\mathcal O^{(k-1)}=(Q\mathcal O)^{(k)}$ | not reproduced |
| 3 | §2.2 after (17) | $H^{n,\bullet}(\mathbb C^n\setminus0)$ in degrees $0,n-1$; $H^\bullet(\mathbb R^d\setminus0)$ in degrees $0,d-1$ | inapplicable (sheaf-cohomology fact) |
| 4 | (17), (63), (67), (68) | $P=\frac1{4\pi^2}(\bar x^2d\bar x^1-\bar x^1d\bar x^2)/\lvert x\rvert^4$, $\bar\partial P=d\bar x^1d\bar x^2\delta^4(x)$; $\omega_{BM}d^nz=[S^{2n-1}]$ | not reproduced · REPO derivation only (sources/LLC_main.tex:3212–3225); no replay |
| 5 | (25), (26) | $S_\alpha=\beta\partial_\alpha\gamma-\Delta\partial_\alpha(\beta\gamma)$, $\partial_\alpha S^\alpha=\partial_\alpha\beta\partial^\alpha\gamma$ | inapplicable (free-field identity) |
| 6 | (27), (28) | $(Q+\bar\partial)\beta=\partial_\gamma W$; $(Q+\bar\partial)S_\alpha=\partial_\alpha[W-\Delta\gamma\partial_\gamma W]$ | inapplicable (classical identity) |
| 7 | §3.1 after (29) | on curved $Y$: one-loop anomaly $\propto c_1(T_Y)\,C_2(\mathrm{adj})$; for semisimple $G$ it vanishes iff $c_1(T_Y)=0$ | inapplicable (curved background; htk is flat) |
| 8 | §3.1 after (32) | translation-invariant quantizations of holomorphic BF on $\mathbb C^2$ form an $H^4(\mathfrak g[[z_1,z_2]])$-torsor; (32) is a total derivative | inapplicable (deformation-theory classification) |
| 9 | (39), (42)–(48) | $A_n=\mathrm{Tr}\,b^n$; $\xi B_{a-1,\alpha}=\partial_\alpha A_a$, $\xi C_{a-2}=2\partial_\alpha B^\alpha_{a-1}$, $\partial_\alpha B^\alpha_{a-1}=\tilde\xi^\alpha\partial_\alpha A_a$ | inapplicable (tree-level CE algebra) |
| 10 | (49), (127), (151), (152) | large-$N$ tree single-trace cohomology: $A_n$ ($n\ge1$; $SU(N)$: $n\ge2$), $B_{n,\alpha}$ ($n\ge1$), $C_n$ ($n\ge0$), their derivatives, $\partial\,\mathrm{Tr}\,c$ | inapplicable (tree-level LQT) |
| 11 | (51), (52), (54) | $\mathrm{Tr}\,t^At^B=-\frac12\delta^{AB}\Rightarrow\sum f^{ABC}f^{ABD}=N\delta^{CD}$; $b_Ab^A=-2\mathrm{Tr}\,b^2$ | reproduced ((52)) · `explore/taxonomy/one-loop/REPORT.md:74` · [casimirs] PASS · REPO: $\mathrm{Tr}_{\rm ad}x^2=2N\,\mathrm{tr}_{\rm fund}x^2$ for $\mathfrak{sl}_{2..5}$, equivalent to (52) under (51) |
| 12 | (55), (56) | $(Q+\bar\partial)S_\alpha\sim\partial_\alpha\mathrm{Tr}(\partial_\beta c\partial^\beta c)$ (triangle); $\delta S\propto\int v^\alpha\partial_\alpha\mathrm{Tr}(\partial c\partial c)$, which vanishes iff $\partial_\alpha v^\alpha=0$ | not reproduced |
| 13 | (37), (62), (70) | $Q_0\mathcal O=\{\mathcal I,\mathcal O\}$: $Q_0b=[c,b]$, $Q_0c=\frac12[c,c]$, $\mathcal I=-\frac12\mathrm{Tr}\,b[c,c]$ | inapplicable (tree level, no loop kernel) |
| 14 | (64), (184) | $Q_n\mathcal O=\frac1{(n+1)!}\{\mathcal I,\dots,\mathcal I,\mathcal O\}$; $Q_1\mathcal O=\frac12\{\mathcal I,\mathcal I,\mathcal O\}$ | not reproduced |
| 15 | (65) | MC $\frac12\{\mathcal I,\mathcal I\}+\frac16\{\mathcal I,\mathcal I,\mathcal I\}+\dots=0$ holds for pure holomorphic BF on $\mathbb C^2$ | `explore/taxonomy/one-loop/REPORT.md:56; sources/LLC_main.tex:330–338` · [supertrace] PASS · REPO: one-loop class $\mathcal S_2=\mathrm{Tr}_R$ (matter only), $=0$ for pure gauge. LLC: $Q_1\mathcal I=\frac{ig^3}{128\pi^2}\mathrm{Tr}_R(t_A\{t_B,t_C\})c\partial c\partial c$, $Q_{n\ge2}\mathcal I=0$ |
| 16 | (69) | $Q_n$: $2n+2$ antiholomorphic integration variables, $2n+1$ propagators | `deepen/normalization/verify/VERIFY.txt:133; code/htk/CONVENTIONS.md:35` · [v5_assembly] PASS · at $D=2$: $\lvert I\rvert=2n+1$, $\lvert V\rvert=n+2$ |
| 17 | (74)–(76), (185); $U(1)_b$ | $Q_nV(N_b,N_c,J)=0$ if $N_b+N_c<n+1$; $V(n+1,0,J)\to V(1,1,J+n)$, $V(n,1,J)\to V(0,2,J+n)$; sum over $(n+1)$-subsets | not reproduced · REPO derivation only (sources/LLC_main.tex:208, 2147); no replay |
| 18 | (71), (186) | $Q_1(b_Ab_B)=\partial_\alpha b_A\partial^\alpha c^B+\partial_\alpha b_B\partial^\alpha c^A-2\delta_{AB}\partial_\alpha b_C\partial^\alpha c^C$; $Q_1\mathrm{Tr}\,b^2\propto\partial_\alpha(\mathrm{Tr}\,b\partial^\alpha c)$ | not reproduced |
| 19 | (187) | $Q_1(b_Ac^B)=-(\partial_\alpha c^A\partial^\alpha c^B-\delta^B_A\partial_\alpha c_D\partial^\alpha c^D)$ | not reproduced |
| 20 | (188)–(190) | $Q_1(\partial^nb_A\partial^mc_B)=-C_2\mathcal F+C_1\frac{2\epsilon_{ADE}\epsilon_{BCE}}{m_1+m_2+2}\mathcal G$, $\mathcal G=\sum_{k,l}\binom{m_1}k\binom{m_2}l\frac{[\dots]}{k+l+1}$; $C_2=0$, $C_1=-2$ | not reproduced |
| 21 | §3.2.3, (191), (192) | $Q_1^2\ne0\Rightarrow Q_2\ne0$; $Q_2(b_Ab^Ab_Bb^B)=\frac{20C_1^2}3\epsilon_{ABC}b^A\partial_\alpha\partial_\beta b^B\partial^\alpha\partial^\beta c^C$; $Q_2(b^2\partial c\cdot\partial c)=-\frac{10C_1^2}9\epsilon_{ABC}\partial_\alpha c^A\partial^\alpha[\dots]$ | not reproduced |
| 22 | §3.2.3 | $\{Q_0,Q_1\}=0$ fixes $Q_1$ up to 2 coefficients; (72)/(73) solved uniquely through 3 loops for $SU(2)$ | not reproduced |
| 23 | (79), §4.1 | SQCD flavour symmetry enhanced to $SU(N_f\lvert N_f)$, or $P(2N_f-1)$ for $SU(2)$; $\mathrm{Tr}\,b^2$ not closed | inapplicable (symmetry algebra) |
| 24 | (80)–(82) | $C=c+\varepsilon_i\gamma^i-\frac12\epsilon^{ijk}\varepsilon_i\varepsilon_j\beta_k-\varepsilon_1\varepsilon_2\varepsilon_3b$, $Q_0C=\frac12[C,C]$ | inapplicable (tree-level superfield) |
| 25 | (83)–(105) | brane $A_\infty$ presentations; KW $W=x_1y_1x_2y_2-x_1y_2x_2y_1$; $\mathcal N=2$ algebra $T^*[2]\mathfrak g\oplus\Pi R$ | inapplicable (algebraic presentations) |
| 26 | (112)–(117) | $\mathrm{Tr}[dC]^n=d\varepsilon^nA_n+dz_\alpha d\varepsilon^{n-1}B_{n-1,\alpha}+dz^1dz^2d\varepsilon^{n-2}C_{n-2}+\dots\frac1n\partial A_n+\dots\frac1{n-1}\partial B$ | inapplicable (tree-level algebra) |
| 27 | (118)–(125) | LQT $H(\mathfrak{gl}_\infty(A'))\cong\mathrm{Sym}(HC^\vee[-1])$; relative large-$N$ cohomology $=\mathrm{Sym}^\bullet(V^\vee[-1])$, $V$ as in (125) | inapplicable (cyclic homology) |
| 28 | (128), (129) | $Q_1A_n\sim n\,\mathrm{Tr}\,b^{n-2}\partial_\alpha b\partial^\alpha c$; planar $Q_1A_n=\frac{2n}{n-1}\partial_\alpha B^\alpha_{n-1}$ | not reproduced |
| 29 | §5.2 | planar $SU(N)$: $Q_1C_n=0$; only $C_n$ survive; derivatives of $C_n$ exact | not reproduced |
| 30 | (130)–(139) | $\pi_{br}=N\,w^{-1}\partial_{z_1}\wedge\partial_{z_2}$; couplings $\frac N{n!}\mathrm{Tr}\,b^n\partial_w^{n-1}\beta$, $\frac1{(n-1)!}B_{n,\alpha}\partial_w^{n-1}\mu_\alpha$, $\frac1{(n-1)!}C_n\partial_w^{n-1}\pi$ | inapplicable (bulk KS couplings, no boundary kernel) |
| 31 | (141)–(143) | $b$: $\prod_{n,m\ge0}(1-p^{m+1}q^{n+1}z)^{-1}$; $c$: $\prod_{(n,m)\ne0}(1-p^mq^nz)$; product $\prod_{m\ge1}(1-p^mz)\prod_{n\ge1}(1-q^nz)$ | inapplicable (index combinatorics) |
| 32 | (144)–(146) | $I^G_{\rm pert}=\sum_{\lambda\in\Lambda^+_G}(pq)^{(\lambda,\lambda+2\rho)/2h_G}$; for $SU(2)$, $\sum_{\ell\ge0}(pq)^{\ell(\ell+1)/2}$ | inapplicable (representation theory) |
| 33 | (147)–(150) | $1-f=\frac{1-x}{(1-p)(1-q)}$; $I^\infty=\prod_n\frac{(1-p^n)(1-q^n)}{1-x^n}$; $I_{\rm single}=\frac x{1-x}-\frac p{1-p}-\frac q{1-q}$; primaries $\frac{x-px-qx+pq}{1-x}$ | inapplicable (plethystic combinatorics) |
| 34 | §7.1 end | one-loop $U(N)$ large-$N$ classes $=\{C_n\}\cup\{\partial\,\mathrm{Tr}\,c\}$, one per term of (149) at $x=pq$ | not reproduced |
| 35 | Table 1 | charges $(R,M_{\dot+\dot-},M_R,C_R,C)$: $Q(-1,-1,0,1,1)$, $b(0,2,2,0,-2)$, $c(-1,-1,0,1,1)$, $\partial_\alpha(0,1,1,0,-1)$ | inapplicable (charge assignment) |
| 36 | (153), (156), (157) | for $SU(2)$ to $M_R=14$ and $SU(3)$ to $M_R=8$: $Q_{n\ge2}=0$ on $H(H(Q_0),Q_1)$, so the result is exact to all orders | not reproduced |
| 37 | (158) | $Q_{1\text{-inst}}:H^i(n_1,n_2)\to H^{i+1}(n_1-N,n_2-N)$ | inapplicable (non-perturbative) |
| 38 | (159), fn 50, Table 2 | tree level: $H_{SU(\infty)}\twoheadrightarrow H_{SU(N)}$ for $N=2,3$; no non-multitrace tree classes; $SU(2)$: $C_{\rm odd}=0$; tree characters for $M_R\le6$ | inapplicable (tree-level CE / trace relations) |
| 39 | Table 3, (160)–(163) | $\chi^{SU(2)}_1=1+pqu^2+p^3q^3u^2+p^5q^5(u^2-u^5)+p^6q^6u^4+p^7q^7(u^2-u^5)+\dots$; $\chi^{SU(3)}_1=1+pqu^2+p^2q^2(u^2+u^4)+\dots$; $\chi^\infty_1=\prod(1-p^nq^nu^2)^{-1}$ | not reproduced |
| 40 | (164)–(167) | $v$-graded $\chi^{SU(2)}$; conjectured pairing of $p^{2n+1}q^{2n+1}v^{-4n}$ ($C_{2n}$) with $-p^{2n+3}q^{2n+3}v^{-4n-1}$ | inapplicable (non-perturbative conjecture) |
| 41 | (168)–(170), App A | λ-bracket axioms | inapplicable (algebraic axioms) |
| 42 | (171)–(181) | $\{b^A,c^B\}=\delta^{AB}$; $\{f_{m,n},f_{m',n'}\}=[(m+1)(n'+1)-(m'+1)(n+1)]f_{m+m',n+n'}$ (same for $g_{m,n}$); $\partial_\alpha S^\alpha=2\mathrm{Tr}\,\partial b\partial c=-\partial b_A\partial c^A$ | inapplicable (tree-level / Poisson algebra) |
| 43 | (182), (183) | tree λ-brackets of $A_n=\frac{(2i)^n}n\mathrm{Tr}\,b^n$, $B$, $C$; e.g. $\{A_n{}_\lambda B_{m\alpha}\}=2((n-1)\partial_\alpha+(m+n-1)\lambda_\alpha)A_{n+m-1}$ | inapplicable (tree-level Wick algebra) |
| 44 | App D–E (193)–(217) | homotopy transfer $\tilde Q=\pi_0Q\Delta^{-1}\iota_0$, $\Delta=1-\{h_0,\delta\}$, … | inapplicable (homological algebra) |
| 45 | App F (218)–(228) | Killing spinor equations; $\mathcal I=\mathrm{Tr}(-1)^Fp^{j_\ell+j_r-R/2}q^{j_\ell-j_r-R/2}\zeta^J$; $\mathcal Z=e^{-\mathcal F}\mathcal I$ | inapplicable (rigid SUSY / index definitions) |
