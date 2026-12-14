# Extract: number-theoretic and BV structure

REPO `2987c5f`. Replays: copy of the REPO working tree, `python3` = 3.13 with sympy, networkx, numpy, python-flint 0.9.0; per process ≤ 3000 MB RSS, ≤ 1200 s. Tags: [chk] exact check, [drv] derived, [lit] imported. $q$: pole order of $U_G^{-q}$, $d=2q$; kernels: $q=n+H+m$ ($T=0$), $q=n+H+m-\tfrac12$ ($T=1$), $m$ = number of current insertions.

## P1 Fixed-core finite span and stabilization (integer poles)

(a) $G=(V,E)$ connected, $N=|E|\ge2$, $h_G=|E|-|V|+1$, $U_G=\sum_T\prod_{e\notin T}t_e$,
$I_q(G;\alpha)=\int_{\mathbb{RP}^{N-1}_{>0}}\prod_et_e^{\alpha_e-1}U_G^{-q}\,\Omega_G$, $\sum_e\alpha_e=qh_G$, $q,\alpha_e\in\mathbb Z_{>0}$ (no division by $\prod\Gamma(\alpha_e)$); $\mathcal P_q(G)=\operatorname{span}_{\mathbb Q}\{I_q\ \text{conv.}\}$.

- conv. $\iff\sum_{e\in S}\alpha_e>q\,h(S)$, $\varnothing\ne S\subsetneq E$; signed $P$: every surviving monomial.
- $U_G(t(x))=\prod_{j}x_j^{h(S_j)}U_\sigma(x)$, $1\le U_\sigma\le\#\{T\}$; $H^{N-1}_{dR}(X_\sigma,B_\sigma;\mathbb Q)=A_\sigma/\sum_i\partial_{x_i}(x_i(1-x_i)A_\sigma)$, $\dim<\infty$.
- $I_q(G;\alpha)=\sum_TI_{q+1}(G;\alpha+\mathbf1_{E\setminus T})$; $\mathcal P_q\subseteq\mathcal P_{q+1}\subseteq\mathcal P_\infty\subseteq\operatorname{Per}(\mathrm{mot}_G)$, $\dim_{\mathbb Q}\mathcal P_\infty<\infty$, $\exists q_*$: $\mathcal P_q=\mathcal P_\infty$ ($q\ge q_*$).
- $I_{q-1}(G/e;\beta)=(q-1)\sum_{C\ni e}I_q(G;\beta\oplus0_e+\mathbf1_C)$, $I_{q-1}(G\setminus e;\beta)=(q-1)\sum_{T\ni e}I_q(G;\beta\oplus(q-1)_e+\mathbf1_{E\setminus T})$; $\mathcal P_q(G')\subseteq\mathcal P_{q+|E(G)|-|E(G')|}(G)$ for 2-connected minors.
- $C_E$: $I_q=\prod_e(\alpha_e-1)!/(q-1)!$, $\mathcal P_q=0$ ($q<E$), $\mathbb Q$ ($q\ge E$).

Hyp.: fixed graph; integer $q$; abs. conv.; fixed divisor $U_G$; normalizations separated. Kernel use ($T=0$): $q=n+H+m$ [cores/REPORT.md §0].

(b) proved: every fixed connected graph, all integer $q$, all convergent rational numerators; $q_*$ existential. checked: 8 graphs, 908 sectors, 12,700 factorizations, 667/501 conv./div. weights, 2,082 shifts, 720 signed sectors ($K_4$), 490 cycle weights, 319 relative identities; rank table $\mathcal P_q(G)$, 29 cores, $q\le9$.

(c) core-period-stabilization/DERIVATION.md §§2–6 (eqs 7–9, 12, 17–19); Paper I periods.tex §3.2 Lemma periods:greedy, Prop periods:integer-convergence; §3.3 Lemma periods:relative-presentation; §3.4 Thm periods:finite-span (BEK motive, Brown 1512.06409 Lemma 6.12), Prop periods:minor-monotone. Arbitrary size: yes.

(d) [drv][lit][chk]

(e) `python3 explore/circuit-general/core-period-stabilization/run_checks.py` → PASS (cert sha256 cca9766c…), 1.0 s; `python3 explore/circuit-general/core-sector-reduction/run_checks.py` → PASS (10 tests; sha256 b3a91847… = CHECKS.log), 1.6 s.

(f) $q_*$ not effective at integer $q$ (cycle plateaux); weight bound $\le\min(2h_G-3,2|V_G|-5)$ conjectural; $\mathcal P_q=\mathcal P_4$ ($q\ge4$, $h\le5$) proved only for $K_4,W_4,W_5$, prism, $K_{3,3}$, $K_5\!-\!e$, 2-sums, observed for $Z_5$, $K_{3,3}\!+\!e$, $V_7^{(0,2,3)}$, $V_8^{(1..4)}$; sector space can exceed graph span ($1,\log2$ vs $\mathbb Q$); relation-bank completeness unproved; $\mathcal P_2(K_4)\not\subseteq\mathcal P_2(\text{prism})$; non-integer $q$, logs, moving divisors excluded.

(g) $I_q$ (Paper I eq periods:scalar, undivided) vs $p_q=I_q/\prod_e\Gamma(\alpha_e)$ (cores/REPORT.md §0): equal spans at integer $\alpha$, differ by $\pi^{k/2}$ at half-integer $\alpha$.

## P2 Wheel spans and sharp threshold

(a) $W_n$, spokes $a_i$, rims $\rho_i$, $\sum(a_i+\rho_i)=nq$; $V_n=\mathbb Q+\sum_{j=2}^{n-1}\mathbb Q\zeta(2j-1)$.

- conv. $\iff a_i\le q-1,\ \rho_i\le q-1,\ \sum_i\rho_i>q,\ L\le q-2$.
- $I_q(W_n;\alpha)=\prod_i(b_i-1)!d_i!\big[\sum_{u\,\mathrm{odd}=3}^{2n-3}(\sum_hB_{h,u})\zeta(u)-\sum_{h,u}B_{h,u}H^{(u)}_{q-2-h}\big]\in V_n$, all integer $q\ge2$.
- $I_{q'}(W_n;q'-1,..;1,..)=\binom{2n-2}{n-1}\sum_{s\ge1}\frac{2s^2\prod_{j=1}^{q'-2}(s^2-j^2)}{(2q'-2)!\,s^{2n-1}}$, $2\le q'<n$.
- $\mathcal P_2(W_n)=\mathbb Q\zeta(2n-3)$, $I_2(W_n;\mathbf1)=\binom{2n-2}{n-1}\zeta(2n-3)$; $\mathcal P_q(W_n)=V_n$ ($q\ge3$, $n\ge3$); $\mathcal P_2\subsetneq\mathcal P_3$ (Apéry).
- $q=3$: $T_n=\{1\le N_0,N_1\le n,\ N_0+N_1\ge n+1\}$; $\Phi(N_0,N_1)=[x^{N_0-1}y^{N_1-1}](g_0+\sum_{w\,\mathrm{odd}=3}^{2N-5}g_w\zeta(w))+\tfrac1{12}\binom{2N-2}{N-1}\zeta(2N-5)$, $\sigma=\sqrt{(1+x+y)^2-4xy}$, $g_0=-\tfrac{(2\sigma-1)(\sigma+1)}{12}$, $g_w=\tfrac{\sigma(\sigma^2-1)}6[(\sigma-1)^{w-1}-\sigma^{w-1}]$.
- Kernels, $T=0$, any $H$, any loop order, finite current words, core $W_k$: coefficients $\in V_k$.
- Earlier sufficient thresholds: $q\ge n+2$ (full_ward); $q\ge\max(3,n-1)$ (core-period-closure; $I_q(K_4;q-1,1,1;1,q-1,q-1)=R_q+\tfrac{12((q-2)!)^2}{(2q-2)!}\zeta(3)$, $R_3=-\tfrac16$, $R_q>0$ for $q\ge4$).

Hyp.: $n\ge3$, integer $q$, positive integer powers, abs. conv., Paper I normalization; no zeta independence assumed.

(b) proved: all $n\ge3$, all integer $q$ (sharp $q=3$). checked: closed form 292 cases; histograms $n\le12$; formal rank $n-1$, $n\le24$; cotree sums $n\le8$ ($q=3$), $n\le5$ ($q=4$); nesting to $q=6$; criterion $n\le6,q\le4$; $R_q$, $q=3..20$; 1,421 four-loop cut periods; $W_5$ 16 orbits at $q=3$.

(c) Paper I periods.tex §3.5 Prop periods:wheel-upper-proposition; §3.6 Prop periods:ws-criterion, Thm periods:ws-integer-index; §3.7 eq periods:radial-master; §3.9 eq periods:classical-level; §3.10 Lemma periods:ws-histograms, Thm periods:ws-phi-closed, Lemma periods:ws-even, Thm periods:ws-span; wheel-sharp/wheel_sharp.tex, REPORT.md §1; period-theorem-audit/README.md §3–4; core-period-closure/README.md §§3–6; nonSP/verify/full_ward/README.md §“Arbitrary integer powers on an n-spoke wheel”. Arbitrary size: yes.

(d) [drv][chk]; $I_2(W_n)$ also [lit] (Broadhurst 1985, not read).

(e) core-period-closure/verify.py PASS 1.6 s; wheel-sharp 6 checks PASS, logs identical up to timing, 76.5 s; notes/methods-paper/checks/classical_wheels.py PASS 5.7 s; period-theorem-audit/verify.py PASS (controls) / stale hash guard (rc=1 at receipt assertion only: input sha256 of papers/I_circuits/sections/periods.tex changed, commit 639ee7b; all four control blocks equal checks.json), 2.6 s.

(f) $\dim V_n$ unknown; restricted kernel families may be proper subspaces; half-integer $q$ separate (P3); only wheels have self-contained all-$q$ span; audit receipt stale.

(g) $q\ge\max(3,n-1)$ “sufficient” (core-period-closure README, certificate.json; PLAN.md l.145; README.md l.101,159,212; STATUS.md l.25; SCORE.md l.39; notes/methods-paper) vs $q\ge3$ sharp (Paper I Thm periods:ws-span; wheel-sharp §1; audit §4): compatible. notes/lecture-monograph/sec6_schwinger_periods_k5.tex l.304: “sharp threshold $q=\max(3,n-1)$” — false for $n\ge5$. period-tower/paper_I_replacements.tex l.263: “conjecturally 3” — superseded. Brief's “audit §2” = Fourier local limit; wheels are §§3–4.

## P3 Half-integer poles ($T=1$): wheels, prism, $K_{3,3}$, three-terminal families

Normalization: $I_q(G;\alpha)=\int_{\mathbb{RP}^{|E|-1}_{>0}}\prod_et_e^{\alpha_e-1}U_G^{-q}\,\Omega$, $U_G=\sum_T\prod_{e\notin T}t_e$; $d=2q$, $d^{2q}x/\pi^q$, $\beta_e=q-\alpha_e$; kernel pole $q=n+H+m$ ($T=0$), $q=n+H+m-\tfrac12$ ($T=1$; $(1,1)$, $n=4$: $U^{-9/2}$).

**(a)**
- (i) $q\in\tfrac12+\mathbb Z$, $\sum_e\alpha_e=nq\Rightarrow n\in2\mathbb Z$, $q\ge\tfrac52$. Convergent $\iff0<\alpha_e<q,\ R=\sum_ir_i>q,\ W<q-1$.
  $I_q(W_n;\alpha)\in\pi^{n/2}\operatorname{span}_{\mathbb Q}\{1,\pi^2,\dots,\pi^{n-2}\}$; span equality for $q\ge n-\tfrac12$.
- (ii) $G\in\{\mathrm{prism},K_{3,3}\}$, $\sum\alpha_e=4q$: $I_q\in\mathbb Q\pi^2+\mathbb Q\pi^4$; equality for $q\ge\tfrac72$ (minors $-353/38880$, $2599/291600$; $U/U$ lift).
- (iii) $m\ge2$ trivalent vertices on 3 terminals, $t$ terminal edges, $n=2m+t-2$: $I_q\in\pi^{n/2}(\mathbb Q+\mathbb Q\pi^2)$.
- (iv) four-loop $T=1$ bulk kernels, any finite current word: cores $W_4$, prism, $K_{3,3}$ ($\pi^2,\pi^4$), $K_4$ with half-integer edge ($\pi\cdot(\pi,\pi^3)$), SP ($\pi^{n/2+2E}$) $\Rightarrow\ \mathbb Q\pi^2+\mathbb Q\pi^4$ (assembled here).
- $\int D\,y_{51}y_{12}=-\tfrac{463}{166320}\pi^2+\tfrac{11}{53760}\pi^4$ ($q=\tfrac{13}2$); $I_{5/2}(W_6;1,2,1,2,1,2;1^6)=64\pi^3-\tfrac{64}3\pi^5+\tfrac{68}{45}\pi^7$; $K_{K_{3,3}}=0$, $\int D\,y_{03}=\tfrac{2243}{4725}\pi^2-\tfrac{121}{2520}\pi^4$.

**(b)** proved: (i) all even $n$, all half-integer $q$; (ii) all half-integer $q$; (iii) all $m,t$; (iv) $n=4$, all $H$. Checked: 5,723 + 22,065 prism/$K_{3,3}$ orbits ($q\le\tfrac{13}2$), $W_n$ construction $n\le16$, 55,074 relation rows, 785 dimension shifts, complete $(1,1)$ prism/$K_{3,3}$ source and first-current polynomials. Scratch check (this extraction): $W_n$ full span at $q=\tfrac52$, $n=4,\dots,14$; prism, $K_{3,3}$ at $q=\tfrac52$: span 1-dim (9/9 labelled inputs proportional).

**(c)** `half-integer-wheels/README.md` §§ convergence, two summation lattices, sharpness, four-loop kernel; `three-point-periods/README.md` §§ three-point integrations, last position integral, sharpness, three terminals; Paper I `periods.tex` Thm periods:ws-half. Arbitrary size: yes.

**(d)** [drv]+[chk].

**(e)** `PYTHONPATH=code python3 explore/circuit-general/half-integer-wheels/checks.py` PASS 59.2 s (identical to `checks.log`); `.../three-point-periods/checks.py` PASS 118.1 s (identical); `topological-completion/verify_complete.py` PASS 266.7 s; `verify_source_convergence.py` PASS 31.3 s; `code/tests/test_bulk_kernels.py` PASS 1.1 s (12 tests).

**(f)**
- $W_n$ threshold $q\ge n-\tfrac12$ sufficient only (full at $q=\tfrac52$ checked $n\le14$).
- prism/$K_{3,3}$ threshold $\tfrac72$ sharp (checked, not stated in sources).
- no half-integer theorem for other cores ($n\ge6$ besides $W_n$, $K_{3,m}$-type); $K_5$, $K_5\!-\!e$ at half-integer $q$ absent.
- (iv) not written as one theorem; $T=1$ $q$-map only via examples; defects, topological momenta excluded.

**(g)**
- $K_{3,3}$ half-integer: `cores/REPORT.md` §5 "not built [open]" vs `topological-completion/README.md` tables $q=\tfrac72,\tfrac92,\tfrac{11}2$, `three-point-periods` all $q$.
- uniformity: `cores/REPORT.md` §1.5 "uniform in $q$ [open]" vs `three-point-periods`, `k5-boundary/four_dimensions.md`.
- $T=1$ monomial convergence: `cores/REPORT.md` §5 "individual numerator monomials can diverge" vs `topological-completion` (all original monomials converge), `half-integer-wheels` §four-loop kernel.
- notation only: Paper I ($\alpha_e\le q-\tfrac12$, $\rho_i$, $L$) vs README ($\alpha_e<q$, $r_i$, $W$); equivalent.

## P4 $K_5$, generic $K_5$ (with prism, $K_5\!-\!e$, $K_{3,3}$ at integer poles)

**(a)**
- $G\in\{\mathrm{prism},K_5\!-\!e,K_{3,3},K_5\}$, $h_G=4,5,4,6$, $q\in\mathbb Z_{\ge1}$, $\alpha\in\mathbb Z^E_{>0}$, $\sum\alpha_e=h_Gq$, $\sum_{e\in S}\alpha_e>q\,h(S)$:
  $\mathcal P_q(G)\subseteq\mathbb Q+\mathbb Q\zeta(3)+\mathbb Q\zeta(5)$; equality $q\ge3,3,4,4$; $\mathcal P_q=0$ ($q\le2$); $\mathcal P_3(K_{3,3})=\mathcal P_3(K_5)=\mathbb Q\zeta(3)+\mathbb Q\zeta(5)$.
- Chain: $I_q=\tfrac{\prod_e\Gamma(\beta_e)}{\Gamma(q)}\int(\cdot)$, $d=2q-2\epsilon$; $\int_{d+2}F=\tfrac{8}{(d-1)(d-2)(d-3)}\int_d(\det S)F\Rightarrow(\det S)^{q-2}$ at $d=4-2\epsilon$; first deletion divisor $4-2\epsilon-2a-\sum_jb_j\le-1$; planar three-loop cuts; depths $(N_0,L_1,P_1,P_2,P_3,P_4)=(0,2,3,3,4,2)$; $[\epsilon^{-1}\zeta_4]=\tfrac32[\epsilon^{-2}\zeta_3]$, $[\epsilon^0\zeta_4]=\tfrac32[\epsilon^{-1}\zeta_3]$ for all 31 free coefficients; $N_0(0)=20\zeta(5)$; $\zeta(3)\notin\mathbb Q$.
- Minors: $5/36$ (prism, $q=3$), $-67/38880$ ($K_{3,3}$, $q=4$), $-1/3240$ ($K_5$, $q=4$); $K_5\!-\!e$: $I_q(G^*;\alpha)=I_q(G;q-\alpha)$.
- Tower: $J_q(\beta)=\tfrac{\Gamma(q)I_q(K_6-c;q-\beta)}{\prod\Gamma(\beta_e)}$, $I_q(K_5;\alpha)=\tfrac{\prod\Gamma(q-\alpha_e)}{\Gamma(q)}J_q(\hat\beta)$; (X), (DS) $J_{q-1}(\beta)=\tfrac1{q-1}\sum_T\prod_{e\in T}\beta_eJ_q(\beta+1_T)$; four inputs $J_2=20\zeta(5)$, $1$, $\zeta(3)-\tfrac13$, $-4\zeta(3)+5\zeta(5)$ (three constants); extra relation $J_2=4J_3^{(14)}+16J_3^{(6)}+\tfrac{16}3J_3^{(5)}$.
- Kernels ($q=n+2+m$): SP reduction ending in banana / $K_4$ / $W_4$, prism, $K_{3,3}$, $K_5\!-\!e$, $K_5$ $\Rightarrow\ \mathbb Q$ / $\mathbb Q+\mathbb Q\zeta(3)$ / $\mathbb Q+\mathbb Q\zeta(3)+\mathbb Q\zeta(5)$.
- $I_3(K_5;1,1,2^8)=\tfrac53(\zeta(3)-\zeta(5))$; $I_{10}(K_5;6^{10})=-\tfrac{1417432087}{5602076992512000}-\tfrac{3886573}{8645180544000}\zeta(3)+\tfrac5{6534528}\zeta(5)$.

**(b)** proved: every integer $q$, conditional on (E1) Chetyrkin–Tkachov, (E2) Baikov–Chetyrkin depth bounds (eq. (28)) and glue-and-cut, (E3) Apéry. Checked: complete $K_5$ tables $q=3..9$ (136,940 orbits at $q=9$; 5,178,500 dimension terms), 66 orbits $q=10$; prism/$K_{3,3}$ tables $q\le9$; tower closure $q\le8$ only.

**(c)** `k5-boundary/four_dimensions.md`; `k5-boundary/uniform-certificate/README.md` §1–§4; Paper I `periods.tex` § "The prism, $K_{3,3}$ and $K_5$ at every pole order", Thm periods:three-constant (imported), Cor periods:three-constant-kernels; `k5-uniform/DERIVATION.md` §2, §3, §6. Arbitrary $q$: yes ([lit]-conditional).

**(d)** [drv]+[lit]+[chk].

**(e)**
- `uniform-certificate/verify.py` PASS 1.6 s (three symbolic lines).
- `k5-uniform/verify.py` PASS (controls) / stale hash guard, 2.6 s: rc=1 at "certificate or bound input digest changed" only; `source_sha256[notes/methods-paper/sections/periods.tex]` `a752315d…`→`727b2ff7…` (commit 63be615); values, witness, controls, 54,391-orbit scan identical.
- `verify_guarded.py` PASS 8.3 s; `verify_q9.py --enumerate` PASS 40.4 s; `odd_auxiliary.py` PASS 0.5 s; `period-dispatch/test_k5_bridge.py` PASS 10.5 s; `k5/test_q3.py` PASS 9.4 s; `k5/check_ref.py` PASS 0.5 s (9/9).
- `verify_four_dimensions.py`, `verify_ibp.py`, `--form/--forcer`: not replayed (dependency).

**(f)**
- E1–E2 cited, not formally verified.
- $1,\zeta(3),\zeta(5)$ independence not proved: $\dim\mathcal P_q\le3$ only.
- half-integer $q$ for $K_5$, $K_5\!-\!e$ absent.
- (X)+(DS) completeness all $q$ open; guard fails termwise ($q=5$, $\alpha=(2,2,3,4,2,3,3,4,3,4)$).
- core-specific: $W_5\ni\zeta(7)$; $Z_5$, $K_{3,3}\!+\!e$, $V_7$, $V_8\ni\zeta(3)^2$.
- kernel corollary stated at $H=2$; general $H$ only $n\le4$.

**(g)**
- all-$q$ status: `PLAN.md` "Generic K5" and `k5/REPORT.md` §6 "open" vs `four_dimensions.md`, `uniform-certificate`, `PLAN.md` l.3, `SCORE.md` C2.
- extra-input origin: `k5/REPORT.md` §3 "origin open" vs `k5-uniform/DERIVATION.md` §6.
- "all-q closure open": `k5-uniform/README.md`, `RUN.log` (tower iteration) vs `k5-boundary/README.md` (span theorem).
- "K5-cored": `graphical/REPORT.md` §6 (7-vertex skeletons, weight $\le9$) vs Paper I Cor (SP reduction ends in $K_5$).
- digest: `k5-uniform/certificate.json` `a752315d…` vs current `periods.tex` `727b2ff7…`.
- `SCORE.md` C2 audit 2026-12-07 (half credit) vs 2026-12-09 (complete).

## P5 Rational-pole closure (effective finite reduction)

(a) $G$ connected, $N=|E|>1$, loop number $h$, chart $t_N=1$, $V$ = cotree indicators (last coord. deleted), $P=\operatorname{conv}V$, $U=\sum_{v}t^v$,
$I(q,a)=\int_{(0,\infty)^{N-1}}t^aU^{-q}\prod_i dt_i/t_i$, last power $hq-\sum_ia_i$, $q,a_i\in\mathbb Q_{>0}$.

- conv. $\iff a\in\operatorname{int}(qP)$.
- $I(q,a)=\sum_{v\in V}I(q+1,a+v)$.
- $F_s=\sum_vs^{w_v}t^v$: $\sum_vL(v)s^{w_v}I_s(q,b+v)=L(b/(q-1))I_s(q-1,b)$.
- Fixed residues mod 1: $\dim_{\mathbb Q}\le(N-1)!\operatorname{vol}_{N-1}P$ (README: $\le R$); terminating $\mathbb Q$-algorithm: stopping level $\le N+K$, $K=\max$ nonneg. integer root of $B(k)=\sum_{i-j=h}d_{ij}k^{\underline i}$; every member reduced to original-graph convergent periods (undeformed $U$); any fixed common denominator.
- $f_k=\sum_{\ell=0}^k\binom{-q}{\ell}\sum_{v_1..v_\ell}[z^k]\prod_j((1+z)^{w_{v_j}}-1)\,I(q+\ell,a+\sum v_j)$.
- Series/parallel extensions of the 2-cycle: each residue class 1-dim; first nonzero level = stable level (binary search, $\le N$ levels).

Hyp.: fixed graph; fixed common denominator; abs. conv.; fixed $U$; gamma/heat normalization outside. $T=1$: Gaussian numerator at half-integer pole, current words shift by integers.

(b) proved: every fixed graph, every fixed denominator (half-integer poles, mixed powers). checked: 3-cycle $q\le9$ (165); doubled triangle, 4 residue classes, $R=6,10,6,20$, $E+K=5,6,5,6$, 938 reductions; six-loop 5d CS cores: $K_{3,3}$ $R=5{,}032{,}318$, vol $8{,}923$; prism $R=3{,}097{,}900/3{,}191{,}437$, vol $6{,}418$ (counts only).

(c) rational-pole-closure/README.md §§1–4; notes/reviews/2026-12-13-rational-poles.md; Paper I sections/effective.tex Thm periods:effective, eq periods:lower, Cor periods:first-level. Arbitrary size: yes.

(d) [drv][chk]

(e) `OPENBLAS_NUM_THREADS=1 python3 -B checks.py | cmp - checks.json` PASS 3.7 s; `... mixed.py | cmp - mixed.json` PASS 0.5 s (byte-identical).

(f) no stopping level/system computed for any physical core; bounds $8{,}923$/$6{,}418$ vs three-constant integer spans; no basis or named constants; cost unknown beyond small graphs; unbounded/moving denominators, logs excluded.

(g) $d\le R$ (README §4) vs $d\le(N-1)!\operatorname{vol}P$ (Paper I, review): refinement. Stopping level $E+K$ (README) vs boxes $\le N$ + exceptional indices (Paper I): both sufficient. $\Gamma$-normalization outside (README §5) vs $p_q=I_q/\prod\Gamma(\alpha_e)$ (cores/REPORT §0): $\pi^{k/2}$ factors at half-integer $\alpha$.

## P6. First irrational loop order; rationality of SP and $Y$–$\Delta$-reducible kernels; twistor $\zeta(7)$

**(a) Statement.** Admissible $\Gamma$, $(D-1)|I|=D|V|-D-1$, $D=H+T$; project orientation (`code/htk/CONVENTIONS.md`); $z=0$, $\kappa=0$; rational sources.

(i) $T=0$, $\Gamma$ SP or class B (moves S, P, Y0, star centre $\lambda_v=0$):
$$g(\xi)=D(t(\xi))\,|\det[t;\partial_\xi t]|=P(\xi;\lambda)\in\mathbb Q[\xi,\lambda]\ \text{on}\ \textstyle\prod\Delta\ \Longrightarrow\ K_\Gamma(\lambda;0)\Big[\prod_e y_e^{m_e}\Big]\in\mathbb Q[\lambda].$$
Sourced star Y1: $\lambda_a^{\rm red}=\lambda_a+g_a\lambda_v$, $(g_u,g_w,g_x)=(R_{wx},R_{ux},R_{uw})/P_\Delta$: rational, non-polynomial transfer; $R_1$ $K_4$ subdivisions $\in\mathbb Q+\mathbb Q\zeta(3)$.

(ii) $T=1$:
$$n\ \text{odd}\Rightarrow K_\Gamma\equiv0;\qquad n\ \text{even},\ \Gamma\ \text{SP}:\ K_\Gamma(\lambda;0)\in\pi^{n/2+2E}\,\mathbb Q[\lambda],\quad E=\sum_{\text{series nodes}}\Big\lfloor\tfrac{\#\{\text{odd-loop children}\}}2\Big\rfloor .$$
$E$ reduction-independent for connected cycle matroid; split cycle matroid $\Rightarrow K\equiv0$; $H=1$, $E>0\Rightarrow K\equiv0$ (all displacements, all polynomial insertions).

(iii) $T=1$, $n=4$, $E=1$, $H=2+k$, $k\ge0$:
$$K=\frac{(-1)^{k+1}p\pi}{(k!)^4(k+1)^3(k+2)}\frac{\Gamma(\frac32)^2\Gamma(k+\frac32)}{\Gamma(k+\frac92)}\Big(\frac{\Gamma(\frac32)\Gamma(k+\frac32)}{2\Gamma(k+3)}\Big)^2;\quad p=1:\ -\tfrac{\pi^4}{26880},\ \tfrac{\pi^4}{3870720},\ -\tfrac{25\pi^4}{39239811072}\ (H=2,3,4).$$

(iv)
$$K_\Gamma=(-1)^{n(H+T+1)}\sum_{I\ \rm cotree}\det(C_I)\,K_{\Gamma_I},\qquad H!\sum_{e\ni v}B_{ev}\varepsilon_e[s^{H-1}]K_{\Gamma_e}(s)=\det(\lambda_v,P_1,\ldots,P_{H-1})\,K_\Gamma(\lambda;0),$$
$m$-current periods at $n$ loops $\subset\mathrm{span}_{\mathbb Q}$ bare $(n+m)$-loop periods (same $H\ge2$); repeated insertion divisor $(H+k)(H-1)!$.

(v) $T=0$, integral sources:

| $H$ | bare: loop orders with an irrational kernel | with $\ge1$ current insertion | field |
|---|---|---|---|
| $1$ | none | none | $\mathbb Q$ |
| $2$ | every $n\ge4$ (base $K_{3,3}$: $-\frac{789}{640}+\frac{59}{80}\zeta(3)$; prism $-\frac{43}{20160}+\frac{\zeta(3)}{560}$) | every $n\ge3$ ($-\partial_{z^1_{01}}K=\frac{17}{9450}-\frac{\zeta(3)}{700}$) | $n\ge4$: $\supseteq\mathbb Q(\zeta(3),\zeta(5))$ |
| $\ge3$ | every $n\ge3$ (base $\frac{39-32\zeta(3)}{67200}$) | every $n\ge3$ | $n=3$: $=\mathbb Q(\zeta(3))$; $n\ge4$: $\supseteq\mathbb Q(\zeta(3),\zeta(5))$ |

(vi) $T=1$, $K$:

| $H$ | $n$ odd | $n=2$ | $n=4$ | $n=6$ |
|---|---|---|---|---|
| $1$ | $0$ | $\pi\mathbb Q[\lambda]$ | SP: $\pi^2\mathbb Q[\lambda]$; non-SP: $\mathbb Q\pi^2+\mathbb Q\pi^4$, prism $-\frac{808}{63}\pi^2+\frac{2041}{1680}\pi^4$ | subdivided $K_{3,4}$: $\mathbb Q\pi^3+\mathbb Q\pi^5$ |
| $\ge2$ | $0$ | $\pi\mathbb Q[\lambda]$ | $E=1$ SP: $\pi^4\mathbb Q$ by (iii); $(2,1)$ 5d CS: $\mathbb Q\pi^2+\mathbb Q\pi^4$ | not stated |

First $\pi^{n/2}$-irrational order: $n=4$ for every $H\ge1$.

(vii) $(H,T,n)=(3,0,5)$ twistor BF, 555 graphs, every finite current word:
$$\text{SP}\subset\mathbb Q,\quad K_4\subset\mathbb Q+\mathbb Q\zeta(3),\quad W_4\subset\ldots+\mathbb Q\zeta(5),\quad W_5\subset\ldots+\mathbb Q\zeta(7);$$
$$K_{437}=-\tfrac{35207591492811229695197}{469314271641600000}-\tfrac{264403706627479063}{1357969536000}\zeta(3)+\tfrac{35287401822265}{150885504}\zeta(5)+\tfrac{52698132517}{798336}\zeta(7)\in\big[\tfrac{106274823}{10^9},\tfrac{198047389}{10^9}\big].$$

**(b) Scope.** Proved: (ii) all $n,H$, all SP, all polynomial insertions; (iii) all $H\ge2$; (iv) all $n,H$; (v) existence for all $n,H$ by induction from base values; $n=3$ upper bound $\mathbb Q+\mathbb Q\zeta(3)$ all $H$, all insertions; (vii) upper inclusion on the whole census. (i): written proof at $H=2$ (Paper I Cor periods:three-constant-kernels, banana $\Rightarrow\mathbb Q$, $q=n+2+m$); $H\ne2$, class B: [drv] only. Checked: base values; SP $T=1$ identity on 25 decompositions per graph, $(D,n)\le(2,6),(3,3),(4,2)$; $(1,1)$ $n=4$ prism and 10 forests; graph 437 and all 555 twistor values ($\zeta(7)\ne0$ on 61 $W_5$ graphs).

**(c) Proof location.** `explore/ht-families/README.md` §1, §2, "Raising the loop order…", "First irrational bare period", "Eliminating current insertions…"; `positive_period.md`; `odd_triangle.md`; `h2_odd_triangle.md`; `dimension_raise.md`; `explore/circuit-general/period-theorem-audit/README.md` §1; `explore/nonSP/verify/k4_periods/README.md`; `code/htk/CONVENTIONS.md` §5; `explore/circuit-general/atlas/REPORT.md` §1.4; `explore/circuit-general/twistor-wheel-periods/README.md`. Arbitrary size: yes for (ii)–(v), (vii) inclusion.

**(d) Status.** [drv] (ii)–(v), (vii) inclusion; [drv] only (i); [chk] base values, $T=1$ non-SP values, graph 437.

**(e) Replay.** `cd explore/ht-families/verify && for s in sector_regularity dimension_raise loop_raise h2_odd_triangle odd_triangle positive_period current_polygon odd_triangle_h2_edgecheck; do python3 -u $s.py; done`; `python3 explore/circuit-general/twistor-wheel-periods/checks.py`; `… marked_core.py`; `cd explore/circuit-general/twistor-wheel-periods && python3 historical.py 437`; `cd explore/nonSP && python3 verify/three_loop_current.py`. PASS, 12/12, 58.6 s; peak RSS 361 MB. `historical.py 437` checks the archived certificate (no `--recompute`).

**(f) Gaps.**
- (i) no theorem write-up.
- Y1 (sourced star) kernels not rational: $R_1$ $K_4$; five-loop forest $\frac{1187-816\zeta(3)}{435456000}$.
- $T=1$ Y0 polynomiality open; non-SP $T=1$ in $\mathbb Q\pi^2+\mathbb Q\pi^4$, no single-power theorem.
- $T=1$, $n\ge6$, $H\ge2$ not stated.
- Existence rests on finitely many [chk] base values plus Apéry.
- Geometric kernels only; physical sums cancel ($\omega_3$: $\zeta(3)$ cancels; universal quartic product rational).
- Twistor inclusion is proved only for marked deletions that are trees or unicyclic.
- The full recompute of graph 437 was not replayed.

**(g) Conflicts.**
- Theta sign at $T=1$:
  - `PLAN.md` §10 $(H,1)$: $\frac{D_\theta}2\prod_P\frac{\Gamma(H+\frac32-n_P)}{(n_P-1)!\,\Gamma(H+\frac32)}$, with no sign factor.
  - `explore/ht-families/VERIFY.md` §2 a5 and `CONVENTIONS.md`: sign $s=(-1)^{\lceil H/2\rceil+(H+1)(q+1)}$; $K=-F$ for $\theta(1,2,2)$ ($H=1$) and $\theta(1,4,4)$ ($H=3$).
- Status of the SP $T=1$ theorem:
  - `VERIFY.md` c2, c3: conditional; $E$-independence observed only.
  - `README.md` §1–2 and `positive_period.md`: proved.
- First irrational order at $(2,0)$:
  - `subject/PROBLEMS.md` A5: $\mathcal P_{H,T}(n)$ is defined with current words; it states $n=4$.
  - With insertions the order is $n=3$ (`explore/nonSP/README.md`); $n=4$ holds for bare kernels only.
- Twistor census coverage:
  - `PLAN.md` l.5: 256/555.
  - `twistor-completion/README.md`: 555/555.

## P7. Graphical functions in $d=2q$; level $q=2$ = classical four-dimensional periods

**(a) Statement.**
$$I_q(G;\alpha)=\int_{\mathbb{RP}^{N-1}_{>0}}\frac{\prod_et_e^{\alpha_e-1}}{U_G^{\,q}}\,\Omega_G=\frac{\prod_e\Gamma(q-\alpha_e)}{\Gamma(q)}\,A_G,\qquad A_G=\int\prod_{v\ne h_0,h_1}\frac{d^{2q}x_v}{\pi^q}\prod_e|x_e|^{-2\beta_e},$$
$x_{h_0}=0$, $|x_{h_1}|=1$, $\beta_e=q-\alpha_e$, $\lambda=q-1$.

Edge append, pole-free representation:
$$M_\lambda f_{G_1}=-\tfrac1{\Gamma(\lambda)}f_G,\quad M_\lambda=\partial\bar\partial-\lambda T,\quad T=w^{-1}(\partial-\bar\partial),\quad w=z-\bar z,\qquad f=\sum_{k=0}^{\lambda-1}T^k\big(w^{-1}\Phi_k\big),$$
$$X_k=M_1^{-1}\Big[(\lambda-k)X_{k-1}-\tfrac{A_k}{\Gamma(\lambda)}\Big],\qquad M_1^{-1}(w^{-1}\Psi)=w^{-1}(\partial\bar\partial)^{-1}_{\rm sv}\Psi,\qquad \Phi_k\ \text{single-valued, letters}\ \{0,1\}.$$
$$\int\frac{d^dz}{\pi^{d/2}}f=(-1)^\lambda\frac{\lambda!}{(2\lambda)!}\int_{\mathbb C}w^{2\lambda}f\frac{d^2z}{\pi},\qquad \int_{\mathbb C}\Phi\frac{d^2z}{\pi}=c_\infty-c_0-c_1,\qquad \beta_{v\infty}=2q-\sum_{e\ni v}\beta_e,\ \ A_{\hat G-c}=A_G .$$
MZV basis through weight $11$: $\zeta_2,\zeta_3,\zeta_5,\zeta_7,\zeta_9,\zeta_{11},\zeta(5,3),\zeta(7,3),\zeta(5,3,3)$.

$K_5$ reach: sequential plan $\iff\exists v:\sum_{e\ni v}\alpha_e=2q$.

Six-loop $K_5$-cored, $q=3$:
$$\mathrm{span}_{\mathbb Q}\{1,\zeta_3,\zeta_5,\zeta_7,\zeta_9,\zeta_3^2,\zeta_3\zeta_5,\zeta_3^3\},\qquad \text{weight 9}\in\mathbb Q\,(1063\zeta_9+72\zeta_3^3)=\mathbb Q\,9P_{6,2}.$$
Level $q=2$ ($D=4$, $|E|=2h_G$, $\alpha=\mathbf1$ forced):
$$I_2(W_n;\mathbf1)=\tbinom{2n-2}{n-1}\zeta(2n-3),\qquad I_2(Z_n;\mathbf1)=\frac{4(2n-2)!}{n!(n-1)!}\Big(1-\frac{1-(-1)^n}{2^{2n-3}}\Big)\zeta(2n-3),$$
$$I_2(Z_5;\mathbf1)=\tfrac{441}8\zeta(7),\qquad I_2(K_{3,3}+e;\mathbf1)=I_2(K_4\oplus_2K_4;\mathbf1)=36\zeta(3)^2,$$
$$I_q(G;\alpha)=\sum_T I_{q+1}(G;\alpha+\mathbf1_{E\setminus T})\ \Rightarrow\ \mathcal P_2(W_n)=\mathbb Q\zeta(2n-3)\subseteq\mathcal P_q(W_n)\ (q\ge2),$$
$$\sum_TI_3(W_5;\mathbf1+\mathbf1_{E\setminus T})=70\zeta(7),\qquad \sum_TI_3(Z_5;\mathbf1+\mathbf1_{E\setminus T})=\tfrac{441}8\zeta(7).$$

**(b) Scope.**
- Proved: the dictionary and the nesting identity for all $G,q$; $\mathcal P_2(W_n)\subseteq\mathcal P_q(W_n)$ for all $n\ge3$, $q\ge2$.
- Literature: the classical values of $W_n$ and $Z_n$.
- Checked only, nothing about the graphical route is proved:
  - $q=2$: $W_3$–$W_6$, $Z_5$.
  - $K_4$: $q=3,4,5$.
  - $W_4$, $W_5$: $q=3,4$.
  - $Z_5$: $q=3$ (74/74), $q=4$ (16), $q=7$ (1 orbit).
  - Five-loop cores $V_7$, $V_8$, $K_{3,3}+e$, $K_5-e$, $K_4\oplus K_4$: tables at $q=3,4$.
  - Six-loop $K_5$-cored, $q=3$: 259 orbits, 2 plans each.
  - $K_5$ reach: $q=3..6$.
  - 0 mismatches.

**(c) Proof location.**
- `explore/circuit-general/graphical/REPORT.md` §0, §2.1–2.4 [drv], §3, §7.
- `papers/I_circuits/sections/periods.tex`:
  - §"Classical four-dimensional periods as the level $q=2$";
  - eq. `periods:dimension-shift`;
  - Conjecture `periods:weight-bound`.
- No proof holds at arbitrary size for the graphical route.

**(d) Status.**
- [drv] the method.
- [chk] all values.
- [lit] $W_n$, $Z_n$.
- Paper I proof for the $q=2$ nesting.

**(e) Replay.** `cd explore/circuit-general/graphical && python3 check_basic.py`; `python3 notes/methods-paper/checks/classical_wheels.py`. PASS, 2/2, 13.5 s; peak RSS 47 MB.

**(f) Gaps.**
- Coverage:
  - no termination or coverage theorem;
  - non-sequential cores ($K_{3,3}$, $K_{3,3}+e$, cube, Möbius, most six-loop skeletons) are only partly reached;
  - generic $K_5$ needs a two-variable function ($\bar K_6$ is not constructible).
- Method limits:
  - no products of graphical functions or $1\leftrightarrow z$ relabelings (these need the letter $\bar z$);
  - no half-integer $q$.
- Weight reach: SV runs used $\mathrm{SV\_WMAX}\le10$; $x_1'$ at weight 11 was not completed.
- Conjectures:
  - weight bound $\min(2h_G-3,2|V_G|-5)$;
  - non-MZV periods expected from 8-loop cores.
- At $T=0$, $q=2$ is not a kernel level ($q=n+H+m\ge3$, `cores/REPORT.md` §0).

**(g) Conflicts.**
- Level of $\frac{441}8\zeta(7)$:
  - `PLAN.md` §10 "Graphical functions": "($Z_5$ at $q=7$, $P(Z_5)=\tfrac{441}8\zeta_7$)" (juxtaposed; reads as $q=7$).
  - `graphical/REPORT.md` §4, §6 and Paper I eq. `periods:classical-values`: $\frac{441}8\zeta(7)=I_2(Z_5;\mathbf1)$. At $q=7$: $I_7(Z_5;4,3,3,4,3,4,3,3,4,4)=\frac{109885461859}{1385683200}-\frac{687732763}{997920}\zeta_3-\frac{11385931}{18480}\zeta_5+\frac{550599}{400}\zeta_7$.
- Normalization:
  - Paper I and `graphical/REPORT.md` §0: $I_q$, with no division by $\prod_e\Gamma(\alpha_e)$.
  - `cores/REPORT.md` §0: $p_q=I_q/\prod_e\Gamma(\alpha_e)$. The two agree only at $\alpha=\mathbf1$.
- Weight reach:
  - `PLAN.md` §10: "MZV $w\le11$".
  - `graphical/REPORT.md` §8, §10: single-valued weight $\le10$.

## P8 Global value-ring statement

(a) Notation: $\Gamma$ admissible, $(D-1)|I|=D|V|-D-1$, $D=H+T$; word $w$ of $m$ currents; $\lambda\in\mathbb Q$; $z=0$; $\kappa=0$; $\mathcal R_{H,T,n}:=\operatorname{span}_{\mathbb Q}\{[\lambda^\mu]K_\Gamma[w]\}$; $V_k=\mathbb Q+\sum_{j=2}^{k-1}\mathbb Q\zeta(2j-1)$.

Strongest proved:
- (G1) $T\ge2,\ n\ge1:\ \mathcal R_{H,T,n}=0$; $T=1,\ n$ odd: $\mathcal R_{H,1,n}=0$ [drv, all $H,n$].
- (G2) $\forall\Gamma$: $\dim_{\mathbb Q}\operatorname{span}_w\{K_\Gamma[w]\}<\infty$; $T=0$: $\subseteq\mathcal P_\infty(\Gamma)\subseteq\mathrm{Per}(\mathrm{mot}_\Gamma)$ [drv+lit]; $T=1$: $\le(N-1)!\,\mathrm{vol}\,P$ per residue class [drv].
- (G3) $T=0$: $\mathcal R_{1,0,n}=\mathcal R_{H,0,1}=\mathcal R_{H,0,2}=\mathbb Q$; $\mathcal R_{H,0,3}=\mathbb Q+\mathbb Q\zeta(3)$ ($H\ge2$; bare $H=2$: $\mathbb Q$); $\mathcal R_{H,0,4}\subseteq\mathbb Q+\mathbb Q\zeta(3)+\mathbb Q\zeta(5)$ [E1–E3], equality $H=2,3$; $H\ge2,\ n\ge4$: $\mathbb Q(\mathcal R_{H,0,n})\supseteq\mathbb Q(\zeta(3),\zeta(5))$.
- (G4) $T=1$: $\mathcal R_{H,1,2}=\pi\mathbb Q$; $\mathcal R_{H,1,4}\subseteq\mathbb Q\pi^2+\mathbb Q\pi^4$ (assembled); SP: $K\in\pi^{n/2+2E}\mathbb Q[\lambda]$.
- (G5) $T=0$, SP reduction ends in $C$: $K\in\mathbb Q$ ($C$ banana), $V_k$ ($C=W_k$), $\mathbb Q+\mathbb Q\zeta(3)+\mathbb Q\zeta(5)$ ($C\in\{\text{prism},K_{3,3},K_5\!-\!e,K_5\}$) [Paper I Cor periods:three-constant-kernels, $H=2$; $q=n+H+m$ otherwise].

Weakest open:
- (O1) $\mathcal R_{H,0,5}\subseteq\langle1,\zeta(3),\zeta(5),\zeta(7),\zeta(3)^2\rangle$ ($H\ge2$); core form $\mathcal P_q(G)\subseteq\langle1,\zeta(3),\zeta(5),\zeta(7),\zeta(3)^2\rangle\ \forall q$, $G\in\{Z_5,K_{3,3}\!+\!e,V_7^{(0,2,3)},V_8^{(1..4)}\}$ (checked $q\le5$ resp. $q\le4$).
- (O2) $\mathcal R_{H,1,6}\subseteq\pi^3(\mathbb Q+\mathbb Q\pi^2)$ ($H\ge1$; checked only subdivided $K_{3,4}$, $H=1$).
- Candidate: $\mathcal R_{H,1,n}\subseteq\pi^{n/2}\mathbb Q[\pi^2]$; $\mathcal R_{H,0,n}\subseteq\mathrm{MZV}_{\le2n-3}$ for $n\le7$ (weight bound: Paper I Conj periods:weight-bound; non-MZV expected from 8-loop $\phi^4$-type cores).

Table:

| $H$ | $T$ | $n$ | graph / family | value ring | sharp | scope | source |
|---|---|---|---|---|---|---|---|
| any | $\ge$2 | $\ge$1 | all graphs, all current words (also real Fourier momenta) | $\{0\}$ | yes | proved, all n | `explore/circuit-general/period-theorem-audit/README.md §1–2` |
| any | 1 | odd | all graphs, all words, $\kappa=0$ | $\{0\}$ | yes | proved, all n | `explore/circuit-general/period-theorem-audit/README.md §1` |
| 0 | 1 | even | bananas, $N=n+1$ | $\pi^{n/2}\mathbb Q$ | yes | checked $N\le7$ | `explore/circuit-general/topological/REPORT.md §5` |
| $\ge$1 | 1 | 2 | thetas | $\pi\mathbb Q[\lambda]$ | yes | proved | `explore/ht-families/README.md §1–2` |
| $\ge$1 | 1 | even | SP, any word | $\pi^{n/2+2E}\mathbb Q[\lambda]$ | yes | proved | `explore/ht-families/README.md §1–2; positive_period.md` |
| 1 | 1 | even | SP, $E>0$ | $\{0\}$ | yes | proved | `explore/ht-families/odd_triangle.md` |
| 1 | 1 | even | fans | $\pi^{n/2}\mathbb Q,\ C_n=\tfrac{(4\pi)^{n/2}}{(n+1)(n!)^2}$ | yes | drv; checked $n\le6$ | `explore/fans-ht/VERIFY.md` |
| $\ge$2 | 1 | 4 | SP, $E=1$ odd triangle | $\pi^4\mathbb Q\ (H=2:\ -p\pi^4/26880)$ | yes | proved, all $H\ge2$ | `explore/ht-families/h2_odd_triangle.md` |
| any | 1 | 4 | all kernels, any word | $\mathbb Q\pi^2+\mathbb Q\pi^4$ | yes ($\pi^4$ attained) | proved (assembled from per-core theorems; not one written theorem) | `explore/circuit-general/three-point-periods/README.md#sharpness-and-original-currents; explore/circuit-general/half-integer-wheels/README.md` |
| 1 | 1 | 4 | prism, product forests, tadpole$(5,0)=\tfrac{\pi^2}{630}\lambda^4$ | $\mathbb Q\pi^2+\mathbb Q\pi^4$ | yes | checked | `explore/circuit-general/cores/REPORT.md §3; explore/circuit-general/topological-completion/README.md` |
| 2 | 1 | 2 | 5d CS thetas $K_{133}=-\tfrac{\pi}{20}$, $K_{223}=\tfrac{\pi}{30}$ ($\times[p_1p_2][p_3p_4]$) | $\pi\mathbb Q$ | yes | checked | `PLAN.md §4 T6a` |
| 2 | 1 | 4 | 5d MSYM cone(3,4), 15 SP | $\pi^2\mathbb Q$ | yes | checked | `explore/circuit-general/atlas/REPORT.md §5` |
| 2 | 1 | 4 | 5d CS, 50 bare kernels | $\mathbb Q\pi^2+\mathbb Q\pi^4$ | yes | checked | `deepen/o3/higher_orders/four_loop_reduction/README.md` |
| 5 | 1 | 2 | 11d, five theta shapes | $\pi\mathbb Q\ (\textstyle\sum=1008\pi)$ | yes | checked | `explore/sugra-11d-qme/collaboration/current_complex/README.md` |
| 1 | 1 | 6 | subdivided $K_{3,4}$ | $\mathbb Q\pi^3+\mathbb Q\pi^5$ | yes | checked | `explore/circuit-general/subdivided-bipartite/README.md` |
| 2 | 1 | 6 | 5d CS cores $K_{3,3}$ (59), prism (286, 383) | $\dim\le8923,\ \le6418\ \text{per residue class}$ | no (bound) | bound proved; counts checked | `explore/circuit-general/rational-pole-closure/README.md §Mixed six-loop inputs` |
| $\ge$2 | 1 | $\ge$6 | general | not stated | — | open | — |
| any | 1 | even $k$ | core $W_k$, $q\in\tfrac12+\mathbb Z$, $q\ge\tfrac52$ | $\pi^{k/2}(\mathbb Q+\mathbb Q\pi^2+\dots+\mathbb Q\pi^{k-2})$ | equality proved $q\ge k-\tfrac12$; checked at $q=\tfrac52$, $k\le14$ | proved | `explore/circuit-general/half-integer-wheels/README.md; papers/I_circuits/sections/periods.tex Thm periods:ws-half` |
| any | 1 | 4 | cores prism, $K_{3,3}$ | $\mathbb Q\pi^2+\mathbb Q\pi^4$ | equality $q\ge\tfrac72$ (1-dim at $q=\tfrac52$, checked) | proved | `explore/circuit-general/three-point-periods/README.md` |
| any | 1 | $2m+t-2$ | three-terminal $K_{3,m}$-type cores | $\pi^{n/2}(\mathbb Q+\mathbb Q\pi^2)$ | unknown | inclusion proved; $K_{3,4},K_{3,5}$ checked | `explore/circuit-general/three-point-periods/README.md#higher-loops-with-three-terminals` |
| any | 1 | any | any fixed core, fixed pole denominator | $\dim_{\mathbb Q}\le(N-1)!\,\mathrm{vol}\,P\ \text{per residue class}$ | n/a | proved | `explore/circuit-general/rational-pole-closure/README.md §§1–4; papers/I_circuits/sections/periods.tex (effective.tex) Thm periods:effective` |
| any | 0 | any | any fixed core, integer $q$ | $\mathcal P_q\subseteq\mathcal P_{q+1}\subseteq\mathcal P_\infty\subseteq\mathrm{Per}(\mathrm{mot}_G),\ \dim<\infty$ | n/a ($q_*$ existential) | proved [lit BEK, Brown] | `explore/circuit-general/core-period-stabilization/DERIVATION.md §§2–6; papers/I_circuits/sections/periods.tex Thm periods:finite-span` |
| 1 | 0 | all | bananas, all words | $\mathbb Q$ | yes | proved | `explore/ht-families/README.md#first-irrational-bare-period` |
| $\ge$1 | 0 | 1, 2 | all graphs (polygons, thetas) | $\mathbb Q[\lambda]$ | yes | proved | `explore/ht-families/README.md; code/htk/CONVENTIONS.md §5` |
| $\ge$1 | 0 | any | SP, any word | $\mathbb Q[\lambda]$ | yes | proved $H=2$ (Paper I Cor); drv other $H$ | `papers/I_circuits/sections/periods.tex Cor periods:three-constant-kernels; code/htk/CONVENTIONS.md §5` |
| $\ge$2 | 0 | any | class B (S, P, Y0) | $\mathbb Q[\lambda]$ | yes | drv; checked (symbolic densities) | `explore/circuit-general/atlas/REPORT.md §1.4` |
| $\ge$2 | 0 | any | class $R_k$ (sourced star Y1) | $\not\subseteq\mathbb Q\ (R_1\ K_4:\ \mathbb Q+\mathbb Q\zeta(3))$ | n/a | checked | `explore/circuit-general/atlas/REPORT.md §1.4, §5` |
| 2 | 0 | 3 | bare (2 SP + 1 $K_4$ subdivision) | $\mathbb Q$ | yes | checked (exact) | `explore/nonSP/README.md#the-three-loop-graph-on-c2` |
| 2 | 0 | 3 | $\ge1$ current insertion | $\mathbb Q+\mathbb Q\zeta(3)\ (\tfrac{17}{9450}-\tfrac{\zeta(3)}{700})$ | yes | upper proved; $\zeta(3)$ checked | `explore/nonSP/verify/k4_periods/README.md` |
| $\ge$3 | 0 | 3 | all words | $\mathbb Q+\mathbb Q\zeta(3)$ | yes | proved (base $\tfrac{39-32\zeta(3)}{67200}$ checked) | `explore/nonSP/verify/k4_periods/README.md; explore/ht-families/dimension_raise.md` |
| 3 | 0 | 3 | twistor BF $Q_3$, 23 graphs | $\mathbb Q\ (11),\ \mathbb Q+\mathbb Q\zeta(3)\ (12)$ | yes | checked | `explore/circuit-general/assembly/REPORT.md` |
| 4 | 0 | 3 | 8d $Q_3$ cone(4,3), 12 SP | $\mathbb Q$ | yes (family) | checked | `explore/circuit-general/atlas/REPORT.md §5` |
| 5 | 0 | 3 | bulk3(5,3) 83, cone(5,3) 28; BCOV genus 3 | $\mathbb Q\ (59),\ \mathbb Q+\mathbb Q\zeta(3)\ (52)$ | yes | checked | `explore/circuit-general/assembly/REPORT.md; explore/iib-bcov/README.md` |
| any | 0 | $\le$4 | all kernels, all words (cores $K_4,W_4$, prism, $K_{3,3}$) | $\mathbb Q+\mathbb Q\zeta(3)+\mathbb Q\zeta(5)$ | yes at $H=2,3$ | proved [lit E1–E3] | `explore/circuit-general/k5-boundary/four_dimensions.md#the-four-loop-cores-and-sharpness` |
| 2 | 0 | 4 | 13 graphs | $\mathbb Q(\zeta(3),\zeta(5))$ | yes | checked (Ward reconstruction) | `explore/nonSP/README.md` |
| 3 | 0 | 4 | hCS/KS 50, twistor $Q_4$ 110 | $\mathbb Q+\mathbb Q\zeta(3)+\mathbb Q\zeta(5)$ | yes | checked | `explore/circuit-general/assembly/REPORT.md` |
| 5 | 0 | 4 | BCOV genus 4 | $\mathbb Q+\mathbb Q\zeta(3)+\mathbb Q\zeta(5)$ | unknown | checked | `explore/circuit-general/atlas/REPORT.md; explore/iib-bcov/README.md` |
| $\ge$2 | 0 | $\ge$4 | bare, integral sources | $\text{field}\supseteq\mathbb Q(\zeta(3),\zeta(5))$ | lower bound | proved (identities + Apéry; base values checked) | `explore/ht-families/README.md#first-irrational-bare-period` |
| 2 | 0 | 5 | 70 graphs | $\langle1,\zeta(3),\zeta(5),\zeta(7),\zeta(3)^2\rangle$ | yes ($\zeta(7)$, $\zeta(3)^2$ attained) | checked | `explore/circuit-general/fiveloop/REPORT.md §4.1` |
| 2 | 0 | 5 | $W_5$, subdivided spoke | $\ni\zeta(7)\ (\text{coeff.}\ -\tfrac{1257}5)$ | — | checked | `explore/nonSP/verify/full_ward/README.md#an-exact-five-loop-holomorphic-kernel` |
| 2 | 0 | 5 | physical quartic product forest | $\tfrac{1187-816\zeta(3)}{435456000}$ | — | checked | `explore/circuit-general/forest-finite-target/README.md` |
| 3 | 0 | 5 | twistor BF, 555 graphs, all words | $\mathbb Q+\mathbb Q\zeta(3)+\mathbb Q\zeta(5)+\mathbb Q\zeta(7)$ | yes ($\zeta(7)$ on 61) | inclusion proved; values checked | `explore/circuit-general/twistor-wheel-periods/README.md` |
| 2 | 0 | 6 | three $K_5$ subdivisions | $\mathbb Q+\mathbb Q\zeta(3)+\mathbb Q\zeta(5)$ | unknown | checked | `explore/circuit-general/series-fibres/CORE_RESULTS.md` |
| 3 | 0 | 6 | 19-edge $K_5$ subdivision | $\mathbb Q+\mathbb Q\zeta(3)+\mathbb Q\zeta(5)$ | yes | checked | `explore/circuit-general/six-loop-three-dimensions/README.md` |
| $\ge$2 | 0 | $\ge$5 | general | $\text{upper bound: none beyond }\dim<\infty\text{ per graph}$ | — | open | — |
| any | 0 | $\ge$8 | $\phi^4$-type cores | non-MZV expected | unknown | open (conjecture) | `explore/circuit-general/cores/REPORT.md §3` |
| any | 0 | $\ge$k | core $W_k$, $k\ge3$ | $\mathbb Q+\sum_{j=2}^{k-1}\mathbb Q\zeta(2j-1)\ (q\ge3);\ \mathbb Q\zeta(2k-3)\ (q=2)$ | yes, $q_*=3$ | proved | `papers/I_circuits/sections/periods.tex Thm periods:ws-span` |
| any | 0 | $\ge$4 | cores prism, $K_5\!-\!e$ ($n\ge5$) | $\mathbb Q+\mathbb Q\zeta(3)+\mathbb Q\zeta(5)$ | yes, $q_*=3$ | proved [lit E1–E3] | `papers/I_circuits/sections/periods.tex Thm periods:three-constant` |
| any | 0 | $\ge$4 | cores $K_{3,3}$, $K_5$ ($n\ge6$) | $\mathbb Q+\mathbb Q\zeta(3)+\mathbb Q\zeta(5);\ \mathcal P_3=\mathbb Q\zeta(3)+\mathbb Q\zeta(5)$ | yes, $q_*=4$ | proved [lit E1–E3] | `papers/I_circuits/sections/periods.tex Thm periods:three-constant` |
| any | 0 | $\ge$5 | 2-sums $K_4\oplus_2K_4$, $V_7^{(1)}$, $V_8^{(0)}$ | $\langle1,\zeta(3),\zeta(3)^2\rangle$ | yes | proved | `papers/I_circuits/sections/periods.tex Table periods:tower-table` |
| any | 0 | $\ge$5 | $Z_5$ | $\langle1,\zeta(3),\zeta(5),\zeta(3)^2,\zeta(7)\rangle$ | unknown | checked $q\le5$ | `papers/I_circuits/sections/periods.tex Table periods:tower-table` |
| any | 0 | $\ge$5 | $K_{3,3}\!+\!e$ | $\langle1,\zeta(3),\zeta(5),\zeta(3)^2\rangle$ | unknown | checked $q\le5$ | `papers/I_circuits/sections/periods.tex Table periods:tower-table` |
| any | 0 | $\ge$5 | $V_7^{(0,2,3)}$, $V_8^{(1..4)}$ | $\langle1,\zeta(3),\zeta(5),\zeta(3)^2,\zeta(7)\rangle$ | unknown | checked $q\le4$ | `papers/I_circuits/sections/periods.tex Table periods:tower-table` |
| any | 0 | $\ge$6 | six-loop $K_5$-cored 7-vertex skeletons, $q=3$ | $\langle1,\zeta(3),\zeta(5),\zeta(7),\zeta(9),\zeta(3)^2,\zeta(3)\zeta(5),\zeta(3)^3\rangle$ | no (partial) | checked (259 orbits) | `explore/circuit-general/graphical/REPORT.md §6` |
| 3 | 0 | 3 | hCS $\mathbb C^3$, $\omega_3=-\tfrac{3}{64\pi^9}\Delta^3T_3$ | $T_3\in\mathbb Q\ (\zeta(3)\ \text{cancels})$ | n/a | checked | `explore/physics/anomalies/REPORT.md` |
| 3 | 0 | 4 | hCS $\mathbb C^3$, $\omega_4$ | $\{0\}$ | n/a | checked (50 graphs) | `explore/physics/anomalies/REPORT.md` |
| 2 | 0 | all | universal quartic product (fixed input family) | $\mathbb Q$ | n/a | proved for the family | `explore/circuit-general/universal-quartic-product/README.md` |
| — | — | $q=2$ | $W_n$; $Z_n$; $K_{3,3}\!+\!e$, $K_4\oplus_2K_4$ | $\mathbb Q\zeta(2n-3);\ \mathbb Q\zeta(2n-3);\ 36\zeta(3)^2$ | yes | lit ($W_n$, $Z_n$) + checked | `papers/I_circuits/sections/periods.tex §3.9; explore/circuit-general/missing-core-scalar-20261209/README.md` |

(b) proved: G1–G5 as stated; checked: rows marked checked. (c) see table sources and P1–P7. (d) [drv]+[lit]+[chk]; O1, O2, candidate open. (e) aggregate of P1–P7 replays: PASS (two stale hash guards: period-theorem-audit, k5-uniform; FORM/FORCER verifiers not replayed).

(f) Gaps:
- $T=0$, $n\ge5$, $H\ge2$: no upper bound beyond $\dim<\infty$ per graph.
- $T=1$, $n\ge6$, $H\ge2$: not stated.
- G4 at $n=4$ assembled from per-core theorems ($W_4$, prism, $K_{3,3}$, $K_4$ with half-integer edge, SP); no single written theorem.
- SP rationality at $T=0$ written only at $H=2$; class B only [drv].
- independence of $1,\zeta(3),\zeta(5),\zeta(7),\dots$ not proved; spans only bounded above, $\zeta(3)\notin\mathbb Q$ only.
- kernel-level sharpness only where witnesses were computed.
- physical assemblies can be strictly smaller ($\omega_3$: $\zeta(3)$ cancels; universal quartic product $\in\mathbb Q$).

(g) Conflicts:
- normalization: $I_q$ (Paper I eq periods:scalar, `graphical/REPORT.md` §0) vs $p_q=I_q/\prod_e\Gamma(\alpha_e)$ (`cores/REPORT.md` §0); differ by $\pi^{k/2}$ at half-integer $\alpha$.
- G1 status: proved all $n$ (`period-theorem-audit/README.md` §1, `taxonomy/one-loop/REPORT.md` §5.2–5.3) vs "chk $D\le4$, $n\le3$" / "chk $n\le8$" / "$T=1$ general $H$ open" (`PLAN.md` §10, `TAXONOMY.md` S3, S4).
- first irrational order $(2,0)$: $n=4$ (`subject/PROBLEMS.md` A5, defined with current words) vs $n=3$ with insertions (`explore/nonSP/README.md`).
- wheel threshold: $q\ge\max(3,n-1)$ sufficient (`core-period-closure/README.md`, `PLAN.md` l.145) vs $q\ge3$ sharp (Paper I Thm periods:ws-span); `notes/lecture-monograph/sec6_schwinger_periods_k5.tex` l.304 calls $\max(3,n-1)$ sharp.
- $K_5$ all-$q$: open (`PLAN.md` "Generic K5", `k5/REPORT.md` §6) vs proved [E1–E3] (`k5-boundary/four_dimensions.md`, `SCORE.md` C2).
- `cores/REPORT.md` §1.5, §5 ($K_{3,3}$ half-integer "not built", uniformity "open", $T=1$ monomials "can diverge") vs `topological-completion`, `three-point-periods`, `half-integer-wheels`.
- twistor five-loop coverage: 256/555 (`PLAN.md` l.5) vs 555/555 (`twistor-completion/README.md`).
- weight bound: unrestricted $\mathcal P_\infty(G)\subseteq\mathrm{MZV}_{\le\min(2h_G-3,2|V_G|-5)}$ (Paper I Conj periods:weight-bound) vs non-MZV expected for 8-loop cores (`cores/REPORT.md` §3, `PLAN.md` §10; $\mathcal P_2(G)\subseteq\mathcal P_\infty(G)$ contains $\phi^4$ periods with modular $c_2$, arXiv:1006.4064).
- "$K_5$-cored": 7-vertex skeletons, weight $\le9$ (`graphical/REPORT.md` §6) vs SP reduction ending in $K_5$, $\mathbb Q+\mathbb Q\zeta(3)+\mathbb Q\zeta(5)$ (Paper I Cor).

## B1. Origin formula, quantum supercharge, star product, QME, Leibniz

### (a) Statement (LLC normalization, `sources/LLC_main.tex`, version file `sources/LLC_VERSION.json` = 20261120-231110)

Twisted 4d $\mathcal N=1$ action, $\Omega=2\,dx^{+\dot+}\wedge dx^{+\dot-}$:
$$S_{\rm tw}=\int_{\mathbb C^2}\Omega\wedge\Big[b_A\big(\bar\partial c^A-\tfrac g2C^A{}_{BC}c^Bc^C\big)+\big(\bar\partial\gamma_i-igc^A(t_A)^j{}_i\gamma_j\big)\beta^i+\bar W(\gamma,w)\Big]_{(0,2)}$$
Heat kernel and propagator (eq-C-heat-spatial, eq-C-heat-homotopy):
$$[K_t]_\Omega=-\frac{e^{-|x_1-x_2|_E^2/(2t)}}{32\pi^2t^2}\,d(x_1-x_2)^{-\dot+}\wedge d(x_1-x_2)^{-\dot-},\quad\int\Omega\wedge[K_t]_\Omega=1,\quad P_{\varepsilon,L}=\int_\varepsilon^L(\bar\partial^*\otimes1)K_t\,dt,\quad(\bar\partial\otimes1+1\otimes\bar\partial)P_{\varepsilon,L}=K_\varepsilon-K_L$$
Origin (two-cut) formula (eq-C-two-cuts) and cutoff Ward identity (eq-C-Ward):
$$e^{-I/\hbar}(Q_{\rm BV}+\hbar\Delta_\varepsilon)(\mathcal Oe^{I/\hbar})=(I,\mathcal O)_\varepsilon+\tfrac1{2\hbar}(I,I)_\varepsilon\mathcal O,\qquad Q_{\rm BV}\langle\mathcal O\rangle_\varepsilon=e^{\hbar\partial_{P_\varepsilon}}\Big(\big[(I,\mathcal O)_\varepsilon+\tfrac1{2\hbar}(I,I)_\varepsilon\mathcal O\big]e^{I/\hbar}\Big)$$
Brackets (Def. b-00151, eq-A-28): heat edge $e_j$ with sign $(-1)^{j-1}$, $P_{\varepsilon,L}$ on all other edges, $\varepsilon\downarrow0$, projection to $H(\bar\partial)$.
Quantum supercharge (eq-1-1, eq-2-51):
$$\mathbf Q=\sum_{n\ge0}\hbar^nQ_n,\qquad Q_n\mathcal O=\frac1{(n+1)!}\{\underbrace{\mathcal I,\dots,\mathcal I}_{n+1},\mathcal O\},\qquad \mathbf Q\mathcal O=\sum_{s\ge1}\frac{\hbar^{s-1}}{s!}\{\mathcal I^{s},\mathcal O\}$$
QME and nilpotency (Lemma b-00452, eq-2-40):
$$\sum_{k\ge2}\frac{\hbar^{k-2}}{k!}\{\mathcal I^{k}\}=\sum_{n\ge0}\frac{\hbar^n}{n+2}Q_n\mathcal I=0\ \Rightarrow\ \mathbf Q^2=0,\qquad Q_0^2=0,\ \{Q_0,Q_1\}=0,\ \{Q_0,Q_2\}+Q_1^2=0,\dots$$
Explicit QME (Thm b-00465), $\bar W$ gauge invariant:
$$Q_0\mathcal I=0,\quad Q_1\mathcal I=\frac{ig^3}{128\pi^2}\operatorname{Tr}_R(t_A\{t_B,t_C\})\,c^A(\partial_{+\dot a}c^B)(\partial_+{}^{\dot a}c^C),\quad Q_{n\ge2}\mathcal I=0\ \ (\text{mod holomorphic total derivatives})$$
Star product (eq-sum-star, b-00504):
$$A\star B=\sum_{n\ge0}\frac{\hbar^n}{n!}\{\mathcal I^{n},A,B\}^{\gamma,0}=\{Aa,b_{\rm aux}B\}_{\mathcal I}\big|_{\rm aux=0},\qquad \{X,Y\}_{\mathcal I}=\sum_{r\ge0}\frac{\hbar^r}{r!}\{\mathcal I^{r},X,Y\}$$
Leibniz (Thm local-7173…, eq-2-52, eq-chain):
$$\mathbf Q\{X,Y\}_{\mathcal I}-\{\mathbf QX,Y\}_{\mathcal I}+(-1)^{|X|}\{X,\mathbf QY\}_{\mathcal I}=0,\qquad \mathbf Q(A\star B)=(\mathbf QA)\star B+(-1)^{|A|}A\star(\mathbf QB)$$
One-loop contact defect (eq-2-29): $Q_1(AB)-(Q_1A)B-(-1)^{|A|}A(Q_1B)=-\frac1{64\pi^2}\int d^3\theta\,C_{XRD}C_{YRE}(\partial_{+\dot a}C^D)(\partial_+{}^{\dot a}C^E)\frac{\delta A}{\delta C^X}\frac{\delta B}{\delta C^Y}$.
Ring (Thm b-00513): $\star$ on $H(\mathbf Q)$ associative, graded commutative, strict unit. Finite order (Thm b-00096): $Q_n\mathcal O=0$ for $n>\#(b,\beta\text{ in }\mathcal O)$.
$\mathcal N=4$ all-loop (Thm b-00088): prefactor $\frac{(-1)^ni^{n+1}}{2(32\pi^2)^n}$; no-input-derivative coefficient $c^{(n)}=1/[(n!)^3(n+1)]$ (eq-sum-Qnzero).

Analogues in other $(H,T)$:
$$\text{general kernel (Paper II eq:K)}:\ K_\Gamma(\lambda;z)=\int_{\mathbb{RP}^{|I|-1}_{>0}}e^{-\sum_ey_e\cdot z_e}\,\mathcal U^{-H}\rho_n(M)^T\wedge\prod_{i=1}^H\prod_{r=1}^n\psi^i_r,\quad \rho_n=(\det M)^{-1/2}\operatorname{Pf}(-\tfrac12dM\,M^{-1}dM),\quad |I|=Dn+1$$
$$(3,0),\ \mathbb C^{3|2}:\ I=\tfrac{\mathrm i}6\int\Omega\,V(\mathcal C,\mathcal C,\mathcal C),\ \ Q_n^{\rm heat}=\tfrac1{(2n+1)!}\{I^{2n+1},\cdot\}=-Q_n,\ \ Q_n=\frac{\mathrm i}{(8\pi^3)^n}\sum_{\Gamma\in R_n}\frac{\sigma_\Gamma}{|\mathrm{Aut}(\Gamma,r)|}\widehat Q_\Gamma,\ Q_0=\mathrm i\widehat Q_0$$
$$(4,0),\ \mathbb C^{4|1}:\ Q_n=\sum_{\Gamma\in R^{(8)}_n}\frac{(-1)^{n(n-1)/2}}{|\mathrm{Aut}(\Gamma,r)|}\widehat Q^{(8)}_\Gamma,\quad Q_n^{\rm heat}=A_0\Big(-\frac{A_0^4}{16\pi^4}\Big)^nQ_n,\quad N=3n+1,\ E=4n+1$$
$$(H,0)\text{ engine}:\ Q_n=c^n\sum_\Gamma\kappa_\Gamma\widehat Q_\Gamma,\ \kappa_\Gamma=\sigma_H(n)/|\mathrm{Aut}\,\Gamma|,\ \sigma_2=+1\,(n\le4),\ \sigma_3=+1\,(n=2,3),\ \sigma_4(2)=-1;\ |I|=Hn+1,\ |V|=(H-1)n+2$$
$$(2,1):\ [K_t]_\Omega=\frac{e^{-(\tau^2+|z|^2)/4t}}{4(4\pi t)^{5/2}}d\tau\,d^2\bar z,\ \ G_\Gamma=(-1)^{n(n-1)/2}(8\pi^{5/2})^{-n}K_{\Gamma,\rm htk},\ \ O[L]=QS[L]+\hbar\Delta_LS[L]+\tfrac12\{S[L],S[L]\}_L$$
$$(1,1):\ Q=Q_0+N_2\widehat Q_2+N_4\widehat Q_4\ (\mathrm{mod}\ \hbar^6),\quad N_{2r}=N_2^r=(\hbar^2/16\pi^2)^r,\quad Q_{\rm odd}=0$$
$$(0,1):\ f\star g=\sum_N\frac{I^\star_N}{N!}\hbar^N\eta^{\otimes N}(\partial^Nf,\partial^Ng)=m\circ e^{\frac\hbar2\eta}(f\otimes g),\quad I^\star_N=2^{-N}$$

### (b) Scope
proved: $(2,0)$ 4d $\mathcal N=1$, $\bar W$ gauge invariant of any degree, $\operatorname{Tr}_R(t_A\{t_B,t_C\})=0$: QME at all $n$; $\mathbf Q^2=0$, Leibniz, ring, all $n$ (formal consequence of imported quadratic $L_\infty$ identities). $(3,0)$, $(4,0)$ normalization formulas: all $n$ (B2). $(1,1)$ $N_{2r}=N_2^r$: all $r$ (Paper II Thm 3d-signs). $(2,1)$ multiplier $(-1)^{n(n-1)/2}(8\pi^{5/2})^{-n}$: derivation for tight graphs (Paper II Rem. general-n).
checked: LLC $\mathcal N=4$ ratios $a_2a_0/a_1^2=-\tfrac1{24}$, $b_1/a_1=-1$ (qn-holomorphic); $\kappa_n=\tfrac12$ order 3 (4d $\mathcal N=1$), order 4 (4d $\mathcal N=2$); $(2,1)$ multiplier pointwise at $n=2,4,6$; $(0,1)$ Moyal $I^\star_N=2^{-N}$ for $N\le6$ (PLAN: $N\le7$); star/Leibniz outside $(2,0)$ and $(0,1)$: none.

### (c) Proof location
LLC §3.6 "Heat-edge origin and definition of the higher brackets" (eq-C-two-cuts, Def. b-00151); §6.1 "The Leibniz rule of the quantum supercharge" (Lemma b-00452, Thm b-00465, Thm local-7173…); §6.3 (Thm b-00513); §2.2 (Thm b-00106). Paper II §2.3 "Heat normalization", §9.1 (Lemma 6d-n0, Thm 6d-all), sec9e (Thm 8d-all), sec3_signs (Thm 3d-signs). explore/circuit-general/topological/REPORT.md §5 (Moyal). Arbitrary size: yes for the 4d statements (all loop orders), conditional on imported Wang Thm 7 / operatope §3.2 / GKW (4.19).

### (d) Status
[drv] (LLC written proofs) on [lit] inputs (Wang 2401.08113 Thms 5–7, Prop. 9; operatope §3.2; GKW §§4.3, 4.5); [chk] for numerical cross-checks.

### (e) Replay
`cd explore/taxonomy/qn-holomorphic && python3 n4_llc_check.py` → PASS ($a_2a_0/a_1^2=-1/24$, $b_1/a_1=-1$), 1.0 s, 101 MB.

### (f) Gaps
- $\mathbf Q^2=0$, Leibniz, ring: no in-repo proof of the quadratic $L_\infty$ identities (imported, $T=0$ only).
- $\star$ and Leibniz derived only on $\mathbb C^2$; $(0,1)$ Moyal checked $N\le6$; no $\star$ at $(3,0),(4,0),(1,1),(2,1)$.
- No uniform formula $c_{H,T}(n)$; each normalization derived per $(H,T)$.
- Thm b-00465 uses the 4d antifield count ($\le1$ antifield per monomial of $\mathcal I$).

### (g) Conflicts
1. Heat-time/current normalization: LLC $e^{-|x|^2/(2t)}/(32\pi^2t^2)$, $y_e=(\bar x_{e(0)}-\bar x_{e(1)})/(2t_e)$ (LLC eq-C-heat-spatial; PLAN §2 P4) vs Paper II $(2,1)$: $e^{-(\tau^2+|z|^2)/4t}$, $y_e=(\bar z_{e(0)}-\bar z_{e(1)})/(4t_e)$ (sec2_setup eq:5d-edge) and $(3,0)$: $e^{-|y|^2/4t}$, $\bar y^{\rm cl}=4t\circ y$ (sec9_higher eq:6d-schwinger, Lemma 6d-gauss).
2. Overall sign of $Q_n$ vs heat bracket: LLC $Q_n\mathcal O=+\frac1{(n+1)!}\{\mathcal I^{n+1},\mathcal O\}$ (eq-1-1) vs Paper II $Q^{\rm heat}_n=\frac1{(2n+1)!}\{I^{2n+1},\cdot\}=-Q_n$ (Lemma 6d-n0, eq:6d-common).
3. 6d scalar factor: 6d note `Desktop/6d-holomorphic-twist-note/sec5_graphs.tex` eq-B-norm $(-1/8\pi^3)^n\mathcal I_\Gamma$ vs Paper II sec2_setup.tex eq:6d-norm and explore/six-d-Q3/README.md l.24: $+\mathcal I_\Gamma/(8\pi^3)^n$, coefficient $\mathrm i/(8\pi^3)^n$ ("corrects the scalar sign $(-1)^n$").
4. Kernel sign: LLC fan $c^{(n)}=+1/[(n!)^3(n+1)]$ (eq-sum-Qnzero) vs qn-holomorphic native $I_n=(-1)^{n(n-1)/2}[\lambda_0\lambda_n]^n/((n!)^3(n+1))$, $I_\Gamma=(-1)^{n(n+1)/2}K_\Gamma$ (explore/taxonomy/qn-holomorphic/REPORT.md §1–3).
5. GKW eq. (109) prefactor: GKW HTML v1 $-\pi^2/4$ vs Paper II Rem. gkw109 $+1/(8\pi)$ (misprint; $-\pi^2/4$ would give $N_2=-\pi\hbar^2/8$).
6. LLC version: PLAN.md header [LLC] 20261118-140936 vs sources/LLC_VERSION.json 20261120-231110.

## B2. Nilpotency $\mathbf Q^2=0$: theories, orders, proof type

### (a) Statements
$$(\mathbf Q^2)_{\hbar^n}=\sum_{a+b=n}Q_aQ_b=0$$
(3,0) Paper II Thm 6d-all: for every finite-dimensional complex Lie algebra with nondegenerate invariant form, every polynomial $\mathcal O$ in holomorphic jets of $c,g_1,g_2,b$, every $n\ge0$,
$$\sum_{a+b=n}Q_aQ_b\mathcal O=0,\qquad Q_n=\frac{\mathrm i}{(8\pi^3)^n}\sum_{\Gamma\in R_n}\frac{\sigma_\Gamma}{|\mathrm{Aut}(\Gamma,r)|}\widehat Q_\Gamma,\quad Q_0=\mathrm i\widehat Q_0,$$
$R_n$: rooted, $\Gamma\setminus r$ a tree on $2n+1$ vertices, $n+1$ marked, degrees $2,3$, $2|I_S|\le3|S|-4$; $|R_n|=1,2,5,15,49,180$; $\sum1/|\mathrm{Aut}|=[t^{n-1}](1-t)^{-n-3}(1-t/2)^{-n}/(n(n+1))$.
Chain: Lemma 6d-subgraph $\to$ 6d-graphs $\to$ 6d-wick $\to$ 6d-marked $(-1)^nU^{-3}\mathcal E_j=\sigma_T(-1)^j\det[\partial y_{c,\mu}/\partial t_e]_{e\ne j}$ $\to$ 6d-gauss $\to$ Cor. 6d-facets $\to$ Lemma 6d-n0 $Q^{\rm heat}_n=-A_0(8\pi^3A_1)^nQ_n$ $\to$ Lemma 6d-quadratic (Wang Thm 7, $d=3$) $\to$ Thm.
(4,0) Paper II Thm 8d-all: same hypotheses on $\mathcal C=c+\theta\gamma$,
$$Q_n=\sum_{\Gamma\in R^{(8)}_n}\frac{(-1)^{n(n-1)/2}}{|\mathrm{Aut}(\Gamma,r)|}\widehat Q^{(8)}_\Gamma,\qquad \sum_{a+b=n}Q_aQ_b\mathcal O=0,\qquad \mathcal E_j=U^4\det J^{(\hat\jmath)},\ \ Q^{\rm heat}_n=A_0\Big(-\frac{A_0^4}{16\pi^4}\Big)^nQ_n.$$
(2,0) LLC Lemma b-00452 + Thm b-00465: $\operatorname{Tr}_R(t_A\{t_B,t_C\})=0\Rightarrow$ QME all orders $\Rightarrow\mathbf Q^2=0$.
(2,1) 5d CS, Paper II Thm all-orders: for each root of $a^2=N^2/(256\pi^4)$, $J_1=aF_D$ extends to $S_{\rm cl}+\hbar J_1+\sum_{w\ge2}\hbar^wI_w$, $I_w\in V_{\rm ht}$, solving the QME; unique invariant $I_w$ in the formal trace algebra; specializes to every $N\ge2$; $H^4(C^0_{\mathfrak{sl}_N})^{SL_2}_{\deg=2w}=0$ ($w\ge3$). Classification (5d-cs-all-orders): local equivariant quantization exists iff $\mathfrak g=\bigoplus_i\mathfrak{sl}_{N_i}$.
(2,1) 5d $\mathcal N=2$ minimal twist ($T^*[-1]\mathrm{Map}(\mathbb C^2\times\mathbb R_{\rm dR},\mathfrak g/\mathfrak g)$), Paper II Prop. twist-BF: $L\le1$, one-loop contacts vanish $\Rightarrow I_0$ solves QME to all orders, every $\mathfrak g$.
$(H,T\ge2)$: $\rho_n\wedge\rho_n=(-\tfrac12)^n\det(X\wedge X)=0\Rightarrow Q_{n\ge1}=0\Rightarrow\mathbf Q=Q_0$.

Nilpotency table:

| theory | $(H,T)$ | result | orders | type | location |
|---|---|---|---|---|---|
| 4d $\mathcal N=1$, $\bar W$ gauge-inv., $\operatorname{Tr}_R(t\{t,t\})=0$ | (2,0) | $\mathbf Q^2=0$ | all $n$ | proof, conditional on imported quadratic identities (Wang Thm 7, operatope §3.2) | LLC §6.1 Lemma b-00452, Thm b-00465 |
| same, engine | (2,0) | residual 0, $\kappa_n=\tfrac12$ | $n\le3$ (sl2 pure 1438/5781 eq., sl2+fund, sl3+fund+afund) | finite check mod $2^{31}-1$ | explore/taxonomy/qn-holomorphic/REPORT.md §4 |
| 4d $\mathcal N=1$ sl3+fund (anomalous) | (2,0) | order-2 system inconsistent (rank 1, aug. 2) | $n=2$ | finite check | qn-holomorphic a_nilp_4dN1_sl3_fund_anomalous.log |
| 4d $\mathcal N=2$ sl2+$N_f$ | (2,0) | residual 0 | $n\le4$ ($N_f=1$, 6229 eq.), $n\le3$ ($N_f=2,3,4$, pure, sp4) | finite check | qn-holomorphic §4 |
| 4d $\mathcal N=4$ | (2,0) | $\mathbf Q^2=0$ all $n$ (LLC); residual 0 | engine $n\le3$ su2 | proof (LLC, cond.) + check | LLC Thm b-00088/b-00465; a_nilp_4dN4_su2.log |
| cubic theory on $\mathbb C^{3\|2}$ (6d (1,1)) | (3,0) | $\sum Q_aQ_b\mathcal O=0$, all jets, all metric Lie algebras | all $n$ | proof [drv], imports Wang Thm 7 ($d=3$), Wang Prop. 9 [cited, not re-proved]; $g,b$ components of $\widehat Q_0=\frac12R_0$ not rederived | Paper II sec9_higher Thm 6d-all; explore/six-d-Q3/all-orders/all_orders.tex |
| same, independent | (3,0) | order 2 rank 2/2; order 3 exact $5\times5$ minor ($\det\bmod101=6$), rank 5/5, $\mathfrak{so}_5,\mathfrak{so}_6$; order 4 $\mathfrak{so}_5$ $b^5$, 16 functionals, rank 15/15 mod $p_2$; order 5 all jets, 784 facets, 2058 coefficients, rank 49/49 mod $p$; lemmas through $n=6$ (3420 marks) | $n\le5$ | finite check | Paper II Res. 6d-three, 6d-five; explore/physics/6d-nilpotency/REPORT.md §4; six-d-Q3/all-orders/REPORT.md |
| odd cotangent on $\mathbb C^{4\|1}$ (8d $\mathcal N=1$) | (4,0) | $\sum Q_aQ_b\mathcal O=0$, $\epsilon_n=(-1)^{n(n-1)/2}$ | all $n$ | proof [drv], imports Wang Thm 7 eq. (4.8) + face factorization | Paper II sec9e Thm 8d-all; explore/taxonomy/8d-order-three/all-orders-sign/{REPORT,PROOF}.md |
| same, independent | (4,0) | order 2 corrected rank 3/3, weights $(-\tfrac12,-1,-\tfrac16)$; order 3 twelve rational rows on $\mathfrak{sl}_{13}$, rank 12/12; sign lemmas $n\le4$ (79 classes, 1259 marks, 18210 parity) | $n\le3$ (identity), $n\le4$ (lemmas) | finite check | Paper II Res. 8d; higher-order-completion/SPECTATOR_AUDIT.md |
| hCS on $\mathbb C^5$ (bare 10d) | (5,0) | $\{Q_0,\widehat Q_{\rm hex}\}\ne0$, $\kappa_1=0$ forced; $(\mathbf Q^2)_{\hbar^3}c\ne0$: $\frac{9251460773}{3017710080000}-\frac{60131}{23284800}\zeta(3)<0$ | $n=1,3$ | finite check (failure) | qn-holomorphic §4 10d; Paper II Res. 10d |
| hCS on $\mathbb C^3$ (bulk anomaly $O_1\ne0$) | (3,0) | $Q_2O_1+Q_0O_3=0$ | $\hbar^3$ | finite check ("Result", formal $\mathfrak{gl}_N,\mathfrak{so}_N$) | Paper II Res. hcs |
| 6d (1,0), hypers $U$ | (3,0) | $\{Q_0,\widehat Q_{\rm box}\}=0\iff2\operatorname{tr}_{\rm adj}X^4=\operatorname{tr}_UX^4$; order 2 sl2+16 fund trees rank 2/2 | $n\le2$ | [drv] criterion + finite check; spectator defect affects `gv,gv,u` functional values | qn-holomorphic §4; SPECTATOR_AUDIT.md |
| 2d (0,2),(2,2),(4,4),(8,8) | (1,0) | $\widehat Q_{n\ge2}=0$ [drv]; $\widehat Q_1^2=0$; (0,2): $\{Q_0,\widehat Q_1\}=0\iff T(R)=T(\rm adj)$ | reduces to $n\le2$ | [drv] + finite check (30 functionals) | qn-holomorphic §4 2d |
| 3d $\mathcal N=2$ (8 families) | (1,1) | $\{Q_0,Q_2\}=0$; $\widehat Q_2^2+u\{Q_0,\widehat Q_4^{\rm fan}\}+v\{Q_0,\widehat T_{5,0}\}=0$, $(u,v)=(1,\frac1{630})$; $N_{2r}=N_2^r$ | $\hbar^2,\hbar^4$ | finite check; $N_{2r}$ proof (Thm 3d-signs) | Paper II eq:3d-fourward, Thm 3d-signs; explore/physics/3dN2-supercharge |
| 3d $\mathcal N=4$ SQED $N_f=1,2$, SU(2); 3d $\mathcal N=8$ SU(2) | (1,1) | $\{Q_0,Q_2\}=0$ on 1352–10088 monomials; $(\mathbf Q^2)_{\hbar^4}=0$ at $z=0$, $u=1$ (14–354 eq.) | $\hbar^2,\hbar^4$ | finite check | explore/taxonomy/qn-ht/REPORT.md §2–3 |
| 5d $\mathcal N=1$ (pure, fund, half-hyper), $\mathcal N=2$; 7d $\mathcal N=1$ | (2,1),(3,1) | $\{Q_0,Q_2\}=0$ on 488–9148 monomials | $\hbar^2$ | finite check | qn-ht §4–5 |
| all twists with $T=1$ | $(H,1)$ | $Q_{2k+1}=0$ | all $n$ | [drv] all $H$ (odd Gaussian moments / $\operatorname{Pf}$ of odd order); chk $n\le5$ | taxonomy/one-loop/REPORT.md §5.3; Paper II §2.4 |
| all twists with $T\ge2$ | $(H,\ge2)$ | $Q_{n\ge1}=0$, $\mathbf Q=Q_0$ | all $n$ | [drv] all $H,n$ ($\det(X\wedge X)=0$); chk generic $M$ $n\le8$ | taxonomy/one-loop/REPORT.md §5.2 |
| 5d commutative CS, $\mathfrak g=\bigoplus\mathfrak{sl}_{N_i}$ | (2,1) | QME solvable all orders; obstructed at $\hbar^2$ for simple $\mathfrak g\not\cong\mathfrak{sl}_N$ | all $w$ | proof; imports CostelloBV Prop. 12.0.3, Lemmas 12.0.4, 14.4.2; WW Props. 3.18–3.23 | Paper II sec7 Thm all-orders, sec6 Thm uniform-no-go, local-no-go; notes/5d-cs-all-orders |
| 5d $\mathcal N=2$ minimal twist (BF) | (2,1) | QME all orders, every $\mathfrak g$ | all $n$ | proof (imports WW 3.21, 3.23, ESW Thm 9.4) | Paper II sec4 Prop. twist-BF |
| twisted 11d sugra | (5,1) | one loop anomaly-free [lit RSW Thm 1.4]; two-loop order-$g$ defect not exact among local two-loop counterterms on detector | $\hbar^2$ | finite check | PLAN §10 row (5,1); explore/sugra-11d-qme/collaboration/current_complex |

### (b) Scope
proved (all orders): (3,0) $\mathbb C^{3|2}$; (4,0) $\mathbb C^{4|1}$; (2,0) 4d $\mathcal N=1$ anomaly-free (LLC); QME for 5d $\bigoplus\mathfrak{sl}_N$ CS and 5d $\mathcal N=2$ BF; $T\ge2$ trivial; $T=1$ odd orders vanish. All conditional on cited analytic inputs (Wang Thm 7 / WW / CostelloBV).
checked only: 6d (1,1) $n\le5$; 8d $n\le3$; 4d $\mathcal N=1$ $n\le3$, $\mathcal N=2$ $n\le4$; 3d $\mathcal N=2,4,8$, 5d, 7d through $\hbar^4$ / $\hbar^2$; 2d through $\hbar^2$; 6d (1,0) $n\le2$; 10d fails at $n=1,3$.
SPECTATOR_AUDIT: finite functional tests do not imply universal nilpotency; 8d order 2/3 functional evidence replaced by corrected replay; 6d (1,1) rank-15 calculation unaffected; auxiliary $b^4c$ control resolved.

### (c) Proof location / arbitrary size
Paper II sec9_higher.tex §"All orders on $\mathbb C^{3|2}$" (Lemmas 6d-subgraph … 6d-quadratic, Thm 6d-all): arbitrary $n$, yes. sec9e_eight_sign.tex (Thm 8d-all): arbitrary $n$, yes. LLC §6.1: arbitrary $n$, yes. Paper II sec7 Thm all-orders: arbitrary order $w$, yes. The repository README.md and 8d REPORT keep the 8d all-order step [drv].

### (d) Status
(3,0), (4,0): [drv] with lemma checks [chk] through $n=6$ resp. $n=4$; 6d REPORT: "adversarial check: not refuted". LLC: [drv]+[lit]. Finite rows: [chk].

### (e) Replays (copy of REPO at 2987c5f, limits 3000 MB / 1200 s)
| command | result | s |
|---|---|---|
| `cd explore/six-d-Q3/all-orders && python3 verify_enum_rooted.py 6` | PASS, classes 1,2,5,15,49,180, log equal | 20.3 |
| `cd explore/six-d-Q3/all-orders && python3 verify_marked.py 20261208 6 3` | PASS, 4467 marks $n\le6$ | 47.5 |
| `python3 explore/taxonomy/8d-order-three/all-orders-sign/verify.py` | PASS, "certificate replay: equal" | 5.2 |
| `cd explore/physics/6d-nilpotency && python3 run_nilp.py 3 so5 b,b,b,b c,c,c,c,g1,g2 3 13` | PASS, residual [0,0,0], rank 3/3 | 5.2 |
| `cd explore/physics/6d-nilpotency && python3 run_nilp.py 4 so5 b,b,b,b,b c,c,c,c,c,g1,g2 2 23 --prime 2147483629` | PASS: sum kappa kappa E (must vanish mod P): [0, 0]; kappa_4 system: 2 equations, rank 2, augmented rank 2 (unknowns 15) | 501.6 |
| `cd explore/six-d-Q3/all-orders && python3 exact_rank3.py` | PASS: unique solution [-1/2, 1/2, -1, 1/8, -1/2], det mod 101 = 6, rank 5/5; log equal to stored exact_rank3.log (timing lines aside) | 99.8 |
| `cd explore/taxonomy/qn-ht && python3 test_nilp.py 3d_su2N8 3 1` | PASS, $\{Q_0,Q_2\}\ne0$ on 0 of 10088 | 30.9 |
| `cd explore/taxonomy/qn-ht && python3 check_h1_vs_3dN2.py` | PASS, 0 mismatches, log equal | 74.8 |
| `cd notes/5d-cs-all-orders && python3 verify_lie_classification.py` | PASS | 5.2 |

### (f) Gaps
- Quadratic identity imported (Wang Thm 7, $T=0$); no graph-level quadratic identity proved at $T=1$.
- $\widehat Q_0=\frac12R_0$ rederived on the $c$ component only (Paper II Open problem; all_orders REPORT).
- Wang Prop. 9 dictionary cited, not re-proved.
- No all-order statement for theories with matter loops in the bulk (6d (1,0), 4d $\mathcal N=2$ beyond LLC, 3d, 5d $\mathcal N=1$, 7d): finite orders only.
- 3d $\mathcal N=8$ control "weight of one shape doubled: failures {}" (insensitive control) in both stored and replayed logs.
- 10d bare theory not nilpotent; coupled open–closed square open.

### (g) Conflicts
1. 8d all-order status: README.md ("all-order quadratic identity retains its derived status") and 8d REPORT [drv] vs Paper II Thm 8d-all labelled Theorem (Paper II rule: "proved in the text").
2. $\kappa$ at order 3, $\mathbb C^{3|2}$: Paper II eq:6d-kappa3 $(-\tfrac12,\tfrac12,-1,\tfrac18,-\tfrac12)$, $|\mathrm{Aut}|=2,2,1,8,2$ vs explore/physics/6d-nilpotency/REPORT.md §4 $(\tfrac12,-\tfrac18,1,-\tfrac12,-\tfrac12)$ (other graph order/representatives; both quoted as $\sigma/|\mathrm{Aut}|$).
3. qn-holomorphic REPORT §3: $Q_3=c^3\sum\widehat Q_\Gamma/|\mathrm{Aut}|$ (unsigned, native ordering) vs Paper II $\kappa_\Gamma=\sigma_\Gamma/|\mathrm{Aut}|$ (signed).
4. TAXONOMY.md S4 "$T=1$ odd vanishing … general $H$ open" vs taxonomy/one-loop/REPORT.md §5.3 [drv, all $H$] and PLAN §10 "[drv; chk $n\le5$]".
5. TAXONOMY.md S3 "chk $D\le4$, $n\le3$" vs one-loop REPORT §5.2 "chk generic $M$ $n\le8$".

## B3 Anomaly taxonomy

Replays: copy of REPO at 2987c5f, `limrun.py` (≤3000 MB, ≤1200 s); all peak RSS < 100 MB.

### B3a One-loop $O_1$, all 14 $T=0$ twists

(a)
$$K_{(H+1)\text{-gon}}(\lambda;0)=c_H\Delta,\qquad c_H=\frac{(-1)^H}{H!}:\ -1,\tfrac12,-\tfrac16,\tfrac1{24},-\tfrac1{120}\ (H=1..5),\qquad \Delta=\det(\lambda_0,\dots,\lambda_{H-1})$$
$$\omega_1:=[\theta_0\cdots\theta_H]\,O_1\Big[\textstyle\sum_j\theta_jx_je^{p_j\cdot z}\Big]=(-1)^HN^{(H)}\Delta\,\mathcal S_H(x),\qquad \mathcal S_H=\sum_{\rm pairs}\mathrm{Str}_V\rho_V(x)^{H+1}+\tfrac12\sum_{\rm self}\mathrm{Str}_V\rho_V(x)^{H+1}$$
$$\mathcal S_H=-I_{\rm phys},\qquad I_{\rm phys}=\tfrac12\sum_{\Pi S_\chi\otimes E}\chi\,\mathrm{Tr}_Ex^{H+1},\ \chi(S_\pm)=\pm1;\qquad B^1=0\ \Rightarrow\ [O_1]=0\iff\mathcal S_H\equiv0$$
$$N^{(3)}=\tfrac1{8\pi^3}:\ \omega_1=\tfrac{\Delta\,\mathrm{Str}_{\rm ad}x^4}{16\pi^3};\qquad N^{(5)}c_5=\tfrac1{120(2\pi i)^5}:\ \omega_1=-\tfrac{\Delta\,\mathrm{Tr}_{\rm ad}x^6}{2(2\pi i)^5};\qquad P_{H+1}=\tfrac{\mathcal S_H}{(H+1)!(2\pi i)^H}\ \text{[GW 1810.06534 Prop. 3.9]}$$

| theory | ESW | $H$ | $c_H$ | $\mathcal S_H$ | $I_{\rm phys}$ |
|---|---|---|---|---|---|
| 2d (2,2), $R$ | 12.1 | 1 | $-1$ | $0$ | $0$ |
| 2d (0,2), $R$, Fermi $F$ | 12.16 | 1 | $-1$ | $-\mathrm{Tr}_{\rm ad}+\mathrm{Tr}_R-\mathrm{Tr}_F$ | $\mathrm{Tr}_{\rm ad}-\mathrm{Tr}_R+\mathrm{Tr}_F$ |
| 2d (4,0), $U$ | 12.17 | 1 | $-1$ | $-2\mathrm{Tr}_{\rm ad}+\mathrm{Tr}_U$ | $2\mathrm{Tr}_{\rm ad}-\mathrm{Tr}_U$ |
| 2d (4,4), $U$ | 12.7 | 1 | $-1$ | $0$ | $0$ |
| 2d (8,8) | §12 | 1 | $-1$ | $0$ | $0$ |
| 2d $(\mathcal N_+,0)$ | 12.18 | 1 | $-1$ | $-\tfrac{\mathcal N_+}2\mathrm{Tr}_{\rm ad}$ | $\tfrac{\mathcal N_+}2\mathrm{Tr}_{\rm ad}$ |
| 4d N=1, $R$ | 10.1 | 2 | $\tfrac12$ | $\mathrm{Tr}_R$ | $-\mathrm{Tr}_R$ |
| 4d N=2, $U$ | 10.2 | 2 | $\tfrac12$ | $0$ | $0$ |
| 4d N=4 | 10.9 | 2 | $\tfrac12$ | $0$ | $0$ |
| 6d (1,0), $U/\!/\mathfrak g$ | 8.1 | 3 | $-\tfrac16$ | $-\mathrm{Tr}_{\rm ad}+\tfrac12\mathrm{Tr}_U$ | $\mathrm{Tr}_{\rm ad}-\tfrac12\mathrm{Tr}_U$ |
| 6d (1,0), BF $R/\mathfrak g$ | 8.2 | 3 | $-\tfrac16$ | $-\mathrm{Tr}_{\rm ad}+\mathrm{Tr}_R$ | $\mathrm{Tr}_{\rm ad}-\sum_{\rm hyp}\mathrm{Tr}_R$ |
| 6d (1,1) | 8.3 | 3 | $-\tfrac16$ | $0$ | $0$ |
| 8d N=1 | 6.1 | 4 | $\tfrac1{24}$ | $-\mathrm{Tr}_{\rm ad}x^5\equiv0$ | $0$ |
| 10d (1,0), hCS $\mathbb C^5$ | 4.4 | 5 | $-\tfrac1{120}$ | $-\tfrac12\mathrm{Tr}_{\rm ad}$ | $\tfrac12\mathrm{Tr}_{\rm ad}$ |

$\mathrm{Tr}_X:=\mathrm{Tr}_X\rho(x)^{H+1}$. Classes: $H=3$, $\mathfrak{so}_N$, $n_v$: $\mathcal S_3=(n_v-N+8)p_4-3p_2^2$; $H=5$, $\mathfrak{so}_N$: $\mathcal S_5=-\tfrac12(N-32)p_6-\tfrac{15}2p_2p_4$; $H=4$: $\equiv0$.

(b) proved [drv]: $c_H$ all $H$; $\omega_1$ formula all $H$; $\mathcal S_H=-I_{\rm phys}$ as formal trace identity, 14/14 rows, arbitrary $\mathfrak g$, reps; $B^1=0$. checked: $c_H$, $H\le8$; $\mathcal S_H=-I_{\rm phys}$ at $\mathfrak{sl}_3$, $\mathfrak{sl}_2$, random rational $x$, 40/40; $(\mathcal N_+,0)$, $\mathcal N_+=2..7$.
(c) `explore/taxonomy/one-loop/REPORT.md` §1–§4; `TAXONOMY.md` (S2), Table. Arbitrary size: yes ($H$); twist list finite.
(d) [drv] + [chk] + [src] (ESW, GW).
(e) `cd explore/taxonomy/one-loop && python3 supertrace.py`: PASS, 0.5 s, 40 True/0 False, log identical to REPO.
(f) $N^{(H)}$ fixed only $H=3,5$; matter/$B$-leg components of $O_1$ not computed; 6d GS tensor exchange not computed; Fermi multiplet not in ESW.
(g) $K_{\rm fan(1)}=-\Delta/2$ (`code/htk/CONVENTIONS.md` l.73) vs $I^{S1}=+\Delta/2$ (`sources/LLC_main.tex` eq-1-42): $I^{S1}=(-1)^{n(n+1)/2}K$, convention. Count 38/38 (REPORT §2) vs 40/40 (REPORT §7, log).

### B3b Vanishing theorems

(a)
$$\text{(S1) BF},\ U/\!/\mathfrak g:\ |I|\le V_{BAA}+V_{uAu}=|V|\ \Rightarrow\ L\le1\ \Rightarrow\ O_{n\ge2}\equiv0$$
$$\text{(S3) }T\ge2,\ n\ge1:\quad \rho_n\wedge\rho_n=U^{-1}\mathrm{Pf}(A)^2=U^{-1}\det A=(-\tfrac12)^n\det(X\wedge X),\quad X=M^{-1}dM,\ A=-\tfrac12dM\,M^{-1}dM$$
$$\mathrm{tr}(X\wedge X)^j=\mathrm{tr}X^{2j}=-\mathrm{tr}X^{2j}=0\ \Rightarrow\ e_k(X\wedge X)=0\ \Rightarrow\ \det(X\wedge X)=0\ \Rightarrow\ \Omega_\Gamma=U^{-H}\rho_n^{\wedge T}\wedge\textstyle\prod_r\psi^i_r=0\ \Rightarrow\ Q_{n\ge1}=O_{n\ge1}=0$$
$$\text{(S4) }T=1,\ n\text{ odd}:\quad E\Big[\prod_{f\in S}\delta w_f\Big]=0\ (|S|\text{ odd})\ \Rightarrow\ \rho_n=0\ \Rightarrow\ K_\Gamma=0,\ Q_{\rm odd}=O_{\rm odd}=0;\qquad \tau\to-\tau:\ K=(-1)^nK$$
$$\kappa\ne0:\quad \mathcal T=\sum_j\mathcal T^{(j)},\quad \varphi_c^*\mathcal T^{(j)}=c^{j/2}\mathcal T^{(j)},\quad \mathcal T^{(0)}=\rho_n,\quad j\equiv n\ (2);\ j>0\ \text{vanish in the local limit}$$
Hypotheses: tight graphs ($\ell=0$); $M(t)$ symmetric positive; corner estimate `explore/circuit-general/bulk-fourier/README.md#absolute-convergence-at-every-corner`.
(b) proved [drv]: all $H$, all $n$ (S1, S3, S4); S4 also Paper II §"Odd loop orders", [lit] WW Prop. 3.23. checked: S3 generic $M$ $n=2,4,6,8$, all skeletons $n\le4$ (1, 4, 17), random cubic $n=6,8$; S4 $n=1$ ($H=1..6$), $n=3$ all admissible $D=2..6$ (3, 16, 42, 116, 242), $n=5$ all 70 at $D=2$.
(c) `explore/taxonomy/one-loop/REPORT.md` §5.1–§5.3; `TAXONOMY.md` (S1), (S3), (S4); `papers/II_supercharges/sec2_setup.tex` §sec:odd; `sec4_five_setting.tex` Prop. twist-BF (ii). Arbitrary size: yes.
(d) [drv] + [chk] + [lit].
(e) `python3 -W ignore c4_s3.py`: PASS, 35.0 s (21 True/0 False); `python3 -W ignore c4_s4.py`: PASS, 77.2 s ("all checks: True"); logs identical to REPO except timings.
(f) exhaustive skeletons only $n\le4$; $\kappa\ne0$ step relies on bulk-fourier corner estimate; (S1) excludes CS-class theories.
(g) status: `TAXONOMY.md` (S3) [drv; chk $D\le4$, $n\le3$] vs `one-loop/REPORT.md` §5.2, `PLAN.md` §10 [chk to $n=8$]; `TAXONOMY.md` (S4) "general $H$ open" vs `one-loop/REPORT.md` §5.3 [drv] all $H$.

### B3c 9d $(4,1)$ and 10d $(5,0)$ CS class

(a) 10d:
$$K_{\rm hex}=-\tfrac{\det(p_0..p_4)}{120},\quad \omega_1=-\tfrac{\Delta\,\mathrm{Tr}_{\rm ad}(\mathrm{ad}X)^6}{2(2\pi i)^5},\quad P_6=\textstyle\sum_\alpha\alpha(h)^6\ne0\ \Rightarrow\ [O_1]\propto\big[\int\Omega\,\mathrm{Tr}_{\rm ad}(A(\partial A)^5)\big]\ne0\ \ \forall\,\mathfrak g\ \text{simple}$$
$$P_2\mid P_6\iff\mathfrak g\in\{\mathfrak{sl}_2,\mathfrak{so}_5,\mathfrak{so}_{32},E_8\}\ \text{(checked list)};\qquad \mathfrak{so}_N:\ \mathrm{Tr}_{\rm ad}X^6=(N-32)\mathrm{tr}X^6+15\,\mathrm{tr}X^2\mathrm{tr}X^4$$
$$P_6\supset-\tfrac{p_2p_4}{96(2\pi i)^5}\ \text{cancelled by KS exchange}\ +\tfrac1{96(2\pi i)^5};\qquad \text{residual}\ -\tfrac{(N-32)p_6}{1440(2\pi i)^5}$$
9d:
$$\tfrac K\pi:\ \theta_{155}\ \tfrac{[1234][5678]}{5184},\ \theta_{245}\ -\tfrac{[1234][5678]}{9072},\ \theta_{335}\ \tfrac{[1234][5678]}{10080},\ \theta_{344}\ -\tfrac{[1234][5678]-[1235][4678]+[1245][3678]}{22680};\quad |\mathrm{Aut}|=4,2,4,4$$
$$[F_\Gamma]=r_\Gamma[F_{155}],\ r=(1,-1,1,-\tfrac32);\quad [o']=\tfrac1{6912}[F_{155}];\quad [O_2]=\frac{U'\hbar^2}{7077888\,\pi^8}[F_{155}]\ne0\ (\text{formal }\mathfrak{sl}_N,\ N\ge9),\ H^8_{\rm inv}=4$$
$$[o']=-\tfrac1{32N}[R_{kkkk}]+\tfrac N{1152}[R_{44}]-\tfrac1{144}[Q_{23,23}]-\tfrac N{1440}[Q_{5,23}]$$
$$J_1=a\!\int\!d^4z\,\varepsilon^{ijkl}T(A,\partial_iA,\partial_jA,\partial_kA,\partial_lA),\quad q[j]=-\epsilon U'[o']/(1024\pi^8);\quad \mathfrak{sl}_3:\ o'=-\tfrac1{256}Q_{23,23}+d\eta,\ a=\pm\tfrac1{512\pi^4}$$
$U(4)$-equivariant quantization through $\hbar^2$, simple $\mathfrak g$: only $\mathfrak{sl}_2$ ($J_1=0$), $\mathfrak{sl}_3$.
(b) proved: 10d $[O_1]\ne0$ all simple $\mathfrak g$ (positivity of $\sum_\alpha\alpha(h)^6$ + [lit] GW injectivity); 9d formal $\mathfrak{sl}_N$ all $N\ge9$ [drv, degree bound]. checked: GS list $A_{1..7},B_{2..6},C_{3..6},D_{4..8},D_{16},G_2,F_4,E_{6,7,8}$; 9d $[O_2]$: $\mathfrak{sl}_{2..16}$, $\mathfrak{so}_5$, $G_2$, $\mathfrak{so}_{7..18}$, $\mathfrak{sp}_{6..16}$, $F_4,E_6,E_7,E_8$; so/sp $n\ge4$ by linear fit $n=4..12$; $J_1$: $\mathfrak{sl}_{3..9}$, $E_6$, $\mathfrak{so}_{10}$, formal $\mathfrak{sl}_{N\ge9}$.
(c) `explore/taxonomy/cs-class/REPORT.md` §1, §2.1–§2.7; `one-loop/REPORT.md` §4 row $H=5$. Arbitrary size: no.
(d) [chk] + [drv] + [src].
(e) `cd explore/taxonomy/cs-class && python3 small_N.py 2 3`: PASS, 37.2 s ($\mathfrak{sl}_2$: $o'\in B$; $\mathfrak{sl}_3$: $\mathrm{rk}B=13$, $x_{Q_{23,23}}=-1/256$, residual 0); `python3 o2_9d_slN.py 9`: PASS, 3.1 s ($\mathrm{rk}[B;Q^*]=37$, $\mathrm{rk}[B;Q^*;o']=38$, second prime equal; equals REPO line $N=9$).
(f) $U'$ sign; $\dim H^8_{\rm inv}(\mathfrak{sl}_3)$; non-equivariant $J_1$ no-go in 9d; closed Vogel-type Cartan detector (would give all simple $\mathfrak g$); so/sp polynomiality only fitted; 9d $\hbar^4$; 10d $Q_{(1)}o_1$, $[O_2]$ undefined in pure hCS on $\mathbb C^5$; 10d closed sectors $\mathfrak{sl}_2,\mathfrak{so}_5,E_8$; GS for large-rank families not stated.
(g) `PLAN.md` §10 "$[O_2]\ne0$ for all simple $\mathfrak g\ne\mathfrak{sl}_2$" vs `cs-class/REPORT.md` §2.6 finite list + fits.

### B3d 5d commutative CS, $(H,T)=(2,1)$

(a)
$$K_{133}=-\tfrac\pi{20}[p_0p_1][p_2p_3],\quad K_{223}=\tfrac\pi{30}[p_0p_1][p_2p_3],\quad |\mathrm{Aut}|=4,4$$
$$o_2=\tfrac{\pi\nu}{240}(-3F_{133}+2F_{223})=-\tfrac U{15360\pi^4}(-3F_{133}+2F_{223}),\qquad \nu=-\tfrac U{64\pi^5}$$
$$\mathfrak{sl}_N,\ \kappa=\mathrm{tr}:\ F_{133}+F_{223}=2N^2\beta,\quad [o_2]=-\tfrac U{3072\pi^4}[F_{223}],\quad H^4_{(2,2)}=\mathbb C[F_1],\ [F_{223}]=N[F_1]$$
$$\varpi(F_{223})=2d(8n_4-3d)=-\tfrac{3d^2(t_V+v_1)(t_V+v_2)(t_V+v_3)}{t_V^3}=\tfrac{3d^2(d-3)v_1v_2v_3}{2t_V^3},\qquad \varpi(o_2)=\tfrac{\pi\nu}{24}d(8n_4-3d)\ne0\iff\mathfrak g\ne\mathfrak{sl}_2$$
$$\mathfrak g\ \text{simple}\notin\{\mathfrak{sl}_N\}:\ \nexists\,I_1,I_2\in V^0\ \text{through}\ \hbar^2;\qquad \text{semisimple: quantizable}\iff\mathfrak g=\textstyle\bigoplus_i\mathfrak{sl}_{N_i},\ N_i\ge2$$
$$\mathfrak{sl}_N:\ J_1=aF_D,\ a^2=\epsilon U\tfrac{N^2}{256\pi^4},\ \epsilon U=1;\quad i_2=\tfrac{3N^2+10}{1280\pi^4}[p_0p_1]^2f;\quad [O_3]=0,\ i_3=\tfrac{a(2N^2+5)}{1920\pi^4}[p_0p_1]^3\mathrm{tr}(X_0\{X_1,X_2\})$$
$$H^3(C^0_{\mathfrak{sl}_N})_{\deg2w}=0,\quad H^4(C^0_{\mathfrak{sl}_N})_{\deg2w}\cong\mathrm{Sym}^{2w-4}(\mathbb C^2),\quad (H^4)^{SL_2}=0\ (w\ge3)\ \Rightarrow\ [O_w]=0,\ I_w\ \text{unique}$$
$$i_4=\tfrac1{4096\pi^8}\Big[\tfrac1{24}+N^2\Big(\tfrac{1102559}{5443200}-\tfrac{35701\pi^2}{1935360}\Big)+N^4\Big(\tfrac{4216}{212625}-\tfrac{130727\pi^2}{92897280}\Big)\Big][p_0p_1]^4\mathrm{tr}(X_0[X_1,X_2])$$
$$\mathfrak{so}_5\oplus\mathbb C\mathbf1:\ \chi^2=-\tfrac{\epsilon U\ell}{6912\pi^4},\ \gamma=\ell\chi,\ i_2=\tfrac{13\epsilon U}{30720\pi^4}[p_0p_1]^2\kappa(X_0,[X_1,X_2])$$
Hypotheses: $S_{\rm cl}=\int\Omega\wedge(\tfrac12\kappa(A,\mathcal DA)+\tfrac16\kappa(A,[A,A]))$ (not the ESW minimal twist, which is BF, $L\le1$); flat heat kernel; counterterms in $V_{ht}$ (Thm local-no-go: $V^0$); $U(2)$-equivariance for existence/uniqueness; [lit] WW Props 3.18–3.23, Costello BV Prop. 12.0.3, Lemmas 12.0.4, 14.4.2; Vogel/Landsberg–Manivel/MSV.
(b) proved: two-loop class all simple $\mathfrak g\ne\mathfrak{sl}_2$; no-go all non-type-$A$ simple, any invariant form; semisimple classification; $\mathfrak{sl}_N$ all orders, all $N\ge2$; $i_4$; $\mathfrak{so}_5\oplus\mathbb C$. checked: fixed-rank tables $\mathfrak{gl}_{1..5}$, $\mathfrak{sl}_{2..5}$; $(x,a)$ on 19 algebras; Weyl dims $N\le40$; 32 root systems, 14 Weyl sums; cyclic cohomology degrees 2–5 mod 1000003, 1000033; 50 four-loop graphs.
(c) `papers/II_supercharges/sec5_five_anomaly.tex` (Lemma contacts, eq:o2, eq:sl-theta-boundary, Prop real-sign, Thm bare-anomaly); `sec6_five_classification.tex` (Prop uniform-cubic, Lemma f-channel, Thms uniform-no-go, local-no-go, Cor semisimple); `sec7_five_allorders.tex` (Prop all-order-h4, Thm all-orders, Thm i4); `sec8_central.tex` (Thm central, Cor so5); `notes/flagship/flagship.tex`; `notes/5d-cs-all-orders/sections/{two_loop,lie_classification,all_orders}.tex`. Arbitrary size: yes (all ranks, all orders $w$).
(d) [drv] written proofs + [chk] + [lit].
(e) `cd deepen/o3/higher_orders && python3 order_four.py`: PASS, 1.0 s, $(21221N^4+85304N^2+192480)/3628800$; `cd notes/5d-cs-all-orders && python3 checks/paper_coefficients.py`: PASS, 0.5 s, identical to `verification/paper_coefficients.json`, class $-1/3072$ in units $U/\pi^4$.
(f) reductive non-semisimple (central) case general; $\mathfrak{gl}_N$ with $\kappa\ne\mathrm{tr}$; scheme/field-redefinition independence; convergence in $\hbar$; coefficients beyond order five; dependence on [lit] contact theory.
(g) $\epsilon U=+1$: `PLAN.md` §4 T6a "[derived, unverified]", flagship Derived statement ds-epsU vs Paper II Prop real-sign (proved). H1 (BRST $\cong$ CE): `PLAN.md` §4 T6a "[open]" vs Paper II Thm local-cohomology. No-go scope: flagship Thm nogo (conditional, $N\le40$) vs Paper II Thm uniform-no-go (all ranks). $\mu(F_{223})=\tfrac{3d^2(d-3)\alpha\beta\gamma}{2t^3}$ (`PLAN.md`) $=\varpi(F_{223})$ (Paper II), naming only. `PLAN.md` $[O_2]=\tfrac{\pi N_{\rm norm}}{48}[F_{223}]$, $G_\Gamma=-K_\Gamma/(64\pi^5)$ = Paper II at $U=+1$. Labels $[p_1p_2][p_3p_4]$ (flagship l.487) vs $[p_0p_1][p_2p_3]$ (Paper II).

### B3e hCS on $\mathbb C^3$, multi-loop

(a)
$$|E|=3n+1,\ |V|=2n+2;\qquad \omega_n=N_n\sum_\Gamma\tfrac1{|\mathrm{Aut}\,\Gamma|}\sum_{\sigma\in S_4}\mathrm{sgn}\,\sigma\,K_\Gamma(p_\sigma)W_\Gamma(x_\sigma),\qquad N_n=\tfrac{(-1)^{n+1+n(n+1)/2}\rho_n}{(8\pi^3)^n},\ \rho_n=-1\ (n\le3)$$
$$K_\Gamma=c_\Gamma\Delta^n\Rightarrow\omega_n=24N_n\Delta^nT_n;\qquad \omega_1=\tfrac3{\pi^3}\Delta T_1,\ T_1=\tfrac1{48}\mathrm{Str}_{\rm ad}x^4;\qquad \omega_3=-\tfrac3{64\pi^9}\Delta^3T_3$$
$$\zeta(3):\ \tfrac1{8400}-\tfrac1{16800}-\tfrac2{16800}+\tfrac1{16800}=0\ \Rightarrow\ T_3\in\mathbb Q$$
$$\mathfrak{gl}(t):\ T_3=\tfrac{t(t^2-6)}{103680}p_4-\Big(\tfrac1{5760}+\tfrac{t^2}{34560}\Big)p_2^2+\tfrac{6-t^2}{25920}p_3p_1+\tfrac t{8640}p_2p_1^2-\tfrac1{17280}p_1^4$$
$$\mathfrak{so}(N):\ T_1=\tfrac{N-8}{48}\mathrm{tr}x^4+\tfrac1{16}(\mathrm{tr}x^2)^2,\quad T_3=\tfrac{(N-8)(N-5)(N+4)}{829440}\mathrm{tr}x^4-\tfrac{N^2-11N+36}{276480}(\mathrm{tr}x^2)^2$$
$$T_3/T_1:\ \mathfrak{sl}_2\ -\tfrac1{540},\ \mathfrak{sl}_3\ -\tfrac1{480},\ \mathfrak{so}_8\ -\tfrac1{1440};\qquad E_8:\ T_3=-C_A^2T_1/432000$$
$$Q_2O_1+Q_0O_3=0,\qquad Q_2O_1=\tfrac3{64\pi^9}\sum_{i<j}(-1)^{i+j-1}\det(p_i+p_j,p_k,p_l)^3\,T_3([x_i,x_j],x_k,x_l,x_m)$$
$$\omega_4\equiv0\ (\mathrm{Alt}\,W_\Gamma=0);\qquad T_1^{\rm irr}=0\Rightarrow T_3^{\rm irr}=0;\qquad \mathfrak{gl}(N|N):\ \omega_3\supset\tfrac{\Delta^3\prod_i\mathrm{str}\,x_i}{368640\,\pi^9}$$
(b) proved [drv]: $B^4_{SL_3}=0$, $[O_n]=0\iff\omega_n=0$; $Z^4(\Delta^1)=\mathrm{Sym}^4(\mathfrak g^*)^{\mathfrak g}$; $Q_2O_1+Q_0O_3=0$ for every metric Lie algebra. checked: $n=3$ all 9 graphs, formal $\mathfrak{gl}(t)$, formal $\mathfrak{so}(N)$, $\mathfrak{sp}$ by $N\to-2n$, explicit $\mathfrak{sl}_{2,3}$, $\mathfrak{so}_{5..9}$, $\mathfrak{sp}_{4,6}$; $n=4$ formal $\mathfrak{gl}(t)$ 50 graphs, $\mathfrak{so}_5$, $\mathfrak{sp}_4$ 11 graphs; $c^{(n)}$ non-gradient $n=2..6$.
(c) `explore/physics/anomalies/REPORT.md` §1–§5, §7; `q2-insertion/README.md`. Arbitrary size: no.
(d) [chk] + [drv].
(e) `cd explore/physics/anomalies && python3 zeta3_identity.py; python3 check_sl23.py; python3 assemble_n3.py`: PASS ×3, 0.5 s each, logs identical to REPO.
(f) $n\ge5$; $Z^4(\Delta^{n\ge2})$ uses non-gradient check $n\le6$; $\mathfrak{gl}(N|N)$ KS two-annulus coefficient; coupled KS exchange; four-loop $\mathfrak{so}(N\ge10)$.
(g) loop factor: `Desktop/6d-holomorphic-twist-note/sec5_graphs.tex` eq-B-norm $(-1/8\pi^3)^nI^{S2}$ vs `papers/II_supercharges/sec2_setup.tex` eq:6d-norm $\mathrm i/(8\pi^3)^n$ ("corrects the scalar sign $(-1)^n$"), `code/htk/CONVENTIONS.md` l.77–79. Kernel convention $I^{S2}=(-1)^{n(n+1)/2}K$ (CONVENTIONS l.73).

## B4. Candidate uniform theorem for $\mathbf Q$, $\star$, QME on $\mathbb R^T\times\mathbb C^H$

### (a) Candidate statement (not proved in REPO as stated)
Hypotheses:
- (U1) $D=H+T$, flat $\mathbb R^T\times\mathbb C^H$, heat-kernel gauge $Q^{\rm GF}=D^*$, $P_\varepsilon^L=\int_\varepsilon^LD^*K_t\,dt$.
- (U2) fields $\Omega^{0,\bullet}(\mathbb C^H)\otimes\Omega^\bullet(\mathbb R^T)\otimes\mathfrak g_{\rm tot}[1]$, $\mathfrak g_{\rm tot}$ quadratic Lie superalgebra, pairing parity $p_\omega\equiv H+1$; $\widehat Q_0^2=0$ (graded Jacobi + invariance).
- (U3) interaction $I\in V_{\rm ht}$: constant coefficients, finitely many holomorphic jets, no $\bar\partial$/$\partial_\tau$ jets.
- (U4) quadratic identity of heat brackets (Wang Thm 7 at $T=0$; WW Props. 3.18–3.23 + CostelloBV at $T=1$).
- (U5) QME $\sum_{k\ge2}\frac{\hbar^{k-2}}{k!}\{I^{k}\}=0$.
Claims:
$$Q_n\mathcal O=\frac1{((D-1)n+1)!}\{I^{(D-1)n+1},\mathcal O\},\quad |I_\Gamma|=Dn+1,\ |V_\Gamma|=(D-1)n+2,\ (D-1)|I_S|\le D|V_S|-D-1,\ \text{cycles}\ \ge D+1$$
$$K_\Gamma=\int_{\mathbb{RP}^{|I|-1}_{>0}}e^{-\sum y_e\cdot z_e}\mathcal U^{-H}\rho_n^T\wedge\prod_{i,r}\psi^i_r;\qquad T\ge2:\ \rho_n\wedge\rho_n=(-\tfrac12)^n\det(X\wedge X)=0\Rightarrow Q_{n\ge1}=0;\qquad T=1:\ \rho_{2k+1}=0\Rightarrow Q_{\rm odd}=0$$
$$\text{(U4)+(U5)}\Rightarrow\mathbf Q^2=0,\quad \mathbf Q(A\star B)=(\mathbf QA)\star B+(-1)^{|A|}A\star\mathbf QB\quad(\text{formal; LLC Lemma b-00452, Thm Leibniz})$$
$$Q_n=c_{H,T}(n)\sum_{\Gamma\in R_n}\frac{\epsilon_{H,T}(n)\,\sigma_\Gamma}{|\mathrm{Aut}(\Gamma,r)|}\widehat Q_\Gamma,\qquad Q_n^{\rm heat}=A_0\,\mu_{H,T}^{\,n}\,Q_n\ \ (\text{geometric in }n)$$
Known instances of the last line:
$$\begin{array}{lll}(2,0)&\tfrac{(-1)^ni^{n+1}}{2(32\pi^2)^n}\ \text{(fan, }\kappa_n=\tfrac12)&\text{LLC Thm b-00088}\\(3,0)&\tfrac{\mathrm i}{(8\pi^3)^n},\ \epsilon=+1,\ Q^{\rm heat}_n=-Q_n&\text{Paper II Lemma 6d-n0}\\(4,0)&\epsilon_n=(-1)^{n(n-1)/2},\ \mu=-A_0^4/16\pi^4&\text{Thm 8d-all}\\(1,1)&N_{2r}=(\hbar^2/16\pi^2)^r&\text{Thm 3d-signs}\\(2,1)&(-1)^{n(n-1)/2}(8\pi^{5/2})^{-n}&\text{Rem. general-n}\end{array}$$
One-loop uniform statement (B3 overlap): $(H+1)$-gon $c_H=(-1)^H/H!$, $\omega_1=(-1)^HN^{(H)}\Delta\,\mathcal S_H$, $\mathcal S_H=-I^{\rm phys}_{d+2}$ (14/14 $T=0$ twists).

### Theory-specific steps in existing proofs
| step | (2,0) LLC | (3,0) $\mathbb C^{3\|2}$ | (4,0) $\mathbb C^{4\|1}$ | (2,1) 5d CS | (1,1) 3d |
|---|---|---|---|---|---|
| graph classification | Laman + antifield count: fans (cubic), spiders ($\deg\bar W>3$) | odd delta $\prod_{a=1,2}(\theta_a-\theta'_a)$ kills cycles avoiding root $\Rightarrow R_n$ trees | odd delta $(\theta-\theta')$ $\Rightarrow$ trees, $N=3n+1$ | thetas, contacts in $V_{\rm ht}$ (Lemma contacts) | fan + tadpole thetas |
| pure-interaction faces | $Q_{n\ge2}\mathcal I=0$ by antifield count; $Q_1\mathcal I\propto\operatorname{Tr}_R(t\{t,t\})$ | $k$ odd none; $k=2$ Jacobi; $k\ge4$ cycle | $k\equiv2\ (3)$; $k=2$ Jacobi; $k\ge5$ cycle | obstruction theory, $H^4(C^0_{\mathfrak{sl}_N})^{SL_2}=0$ | not written |
| sign/multiplier | fan $c^{(n)}$ | $(-1)^{3n}(-1)^{\binom{2n+1}2}=+1$, $c_\Omega=8$ | heat-slot $(-1)^j$, $c_\Omega=16$, $\epsilon_n$ non-geometric | $(-1)^{\binom{3n+1}2}(-1)^{2n}$ | oriented heat integral + Ward recurrence |
| marked form | (fan kernel theorem) | $\sigma_T(-1)^j\det J$, $\kappa=\varepsilon_T(\det B_T)^3$ | $\mathcal E_j=U^4\det J$, constant $\varepsilon_T^{16}(\det B_T)^4=1$ | pointwise $n=2,4,6$ | — |
| anomaly condition | $\operatorname{Tr}_R(t\{t,t\})=0$ | none (BF, odd deltas) | none | $\mathfrak g=\bigoplus\mathfrak{sl}_N$, $a^2=N^2/256\pi^4$ | — |
Other one-loop conditions: 2d (0,2) $T(R)=T(\rm adj)$; 6d (1,0) $2\operatorname{tr}_{\rm adj}X^4=\operatorname{tr}_UX^4$; 10d obstruction $\propto\operatorname{tr}_{\rm adj}X^6$; BF / $U/\!/\mathfrak g$ bulk graphs $\le1$ loop (TAXONOMY S1).

### (b) Scope
proved: $T\ge2$ vanishing all $H,n$ [drv]; $T=1$ odd vanishing all $H$ [drv]; formal $\mathbf Q^2=0$ and Leibniz from (U4)+(U5) (LLC, $H=2$ written; argument $H$-independent); normalization + $\mathbf Q^2=0$ at $(3,0)$ and $(4,0)$ all $n$; $(1,1)$ $N_{2r}$.
checked: graph counts $|I|=Hn+1$, $|V|=(H-1)n+2$ (rgraphs.log: $H=3$ trees $1,2,5,15$; $H=4$: $1,3,12$; $H=5$: $1,4$); $\kappa_\Gamma=\sigma_H(n)/|\mathrm{Aut}|$ fitted for $H=2$ ($n\le4$), $H=3$ ($n\le3$), $H=4$ ($n=2$); $T\ge2$ generic $M$ $n\le8$; $T=1$ odd $n\le5$.
not established: the candidate statement for general $(H,T)$.

### (c) Proof locations
explore/taxonomy/one-loop/REPORT.md §5.2–5.3; Paper II sec2_setup.tex (eq:K, Prop. rules, §2.4); LLC §6.1; Paper II sec9_higher.tex, sec9e_eight_sign.tex, sec3_signs.tex, sec7_five_allorders.tex; explore/taxonomy/qn-holomorphic/REPORT.md §1; explore/taxonomy/TAXONOMY.md S1–S5. Arbitrary size: yes for the vanishing theorems and the $(3,0)$, $(4,0)$ cases; no general-$(H,T)$ proof.

### (d) Status
[drv] for the listed all-order pieces (with [lit] imports); candidate uniform theorem: open.

### (e) Replays
| command | result | s |
|---|---|---|
| `cd explore/taxonomy/one-loop && python3 -W ignore c4_s3.py` | PASS, 0 False, log equal to stored (timings aside) | 35.0 |
| `cd explore/taxonomy/one-loop && python3 -W ignore c4_s4.py` | PASS (run B3_c4_s4, shared with B3b): 'all checks: True', log equal to stored c4_s4.log (timings aside) | 77.2 |
| `cd explore/taxonomy/qn-ht && python3 check_h1_vs_3dN2.py` | PASS (0 mismatches, log equal) | 74.8 |

### (f) Gaps
- Marked-form lemma and heat multiplier proved only for $H=3,4$ ($T=0$, cubic, odd-delta superfield); general $H$: constant $\varepsilon_T^{H^2}(\det B_T)^H$ and form-reordering sign not written.
- Odd-delta cycle vanishing needs a $\mathbb C^{H|k}$ superfield with diagonal odd kernel; 4d with matter, 6d (1,0), 5d CS, 3d use other arguments or none.
- No graph-level quadratic identity at $T=1$; 5d all-order uses CostelloBV obstruction theory instead.
- $\kappa_\Gamma$ derived only for rooted trees ($\mathbb C^{3|2}$, $\mathbb C^{4|1}$); unicyclic/tadpole weights fitted (6d (1,0) order 2: $(\tfrac12,\tfrac12,1,\tfrac12,\tfrac12)$, Paper II Res. 6d-unicyclic; $(H,1)$ fan/tadpole $1/|\mathrm{Aut}_O|$).
- QME (U5) theory-specific beyond one loop; no uniform criterion.
- $\star$/Leibniz written only at $(2,0)$; $(0,1)$ Moyal checked $N\le6$.
- Non-cubic vertices (spiders) only at $(2,0)$.

### (g) Conflicts
1. TAXONOMY.md S4 ("general $H$ open") vs taxonomy/one-loop/REPORT.md §5.3 ([drv] all $H$) and Paper II sec2_setup §2.4.
2. TAXONOMY.md S3 ("chk $D\le4$, $n\le3$") vs one-loop REPORT §5.2 (chk $n\le8$) vs PLAN §10 taxonomy paragraph ("chk to $n=8$").
3. $\epsilon U$ (5d): PLAN.md T6a "$\varepsilon U=+1$ [derived, unverified]" vs notes/5d-cs-all-orders/README.md and Paper II sec7 "$\epsilon U=1$" (common component sign).
4. $\sigma_3$: qn-holomorphic REPORT ($\sigma_3=+1$, unsigned native $\widehat Q$) vs Paper II ($\sigma_\Gamma=\pm1$ per graph, eq:6d-wick).
5. Heat-time normalization $e^{-|x|^2/2t}$ (LLC) vs $e^{-|x|^2/4t}$ (Paper II) (see B1 g1).
