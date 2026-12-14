# Analytic theorems: extraction and replay

Replays on a copy of the REPO working tree at commit `2987c5f` (2026-12-14); REPO HEAD at writing `c62b24b`. Command prefix, from the copy root: `PYTHONPATH=code:.:$HOME/Library/Python/3.13/lib/python/site-packages PYTHONDONTWRITEBYTECODE=1 python3 (Python 3.13.2)`; caps 3000 MB RSS (process group), 1200 s. `<scratchpad>` = `/private/tmp/claude-501/s/967021505960/scratchpad` (scripts written for this extraction). Tags: [drv] derived, [chk] exact check, [lit] literature, [LLC] Li–Liu–Chang.

## T1.1 T1 admissibility and counting

**(a)** $\Gamma=(V,I)$ connected, $D=H+T$, $n=|I|-|V|+1$.

(i) $(D-1)|I|=D|V|-D-1\iff |I|=Dn+1,\ |V|=(D-1)n+2\iff |I|-1=nD$.

(ii) admissible: (i) and $(D-1)|I_S|\le D|V_S|-D-1$ for every induced $S$ with $|I_S|\ge1$.

(iii) (ii) $\Rightarrow$ every cycle $C$: $|C|\ge D+1$; every connected edge set $A$ of cycle rank $\ell(A)$: $|A|\ge D\,\ell(A)+1$.

(iv) $\sum_v(\deg v-2)=2n-2$; all vertices cubic: $3|V|-2|I|=(D-3)n+4$.

(v) $D=2$: (ii) $\iff$ Laman $|I_S|\le2|V_S|-3$; $\#\Gamma(n=1..6)=1,1,3,13,70,608$.

(vi) $K_b$ inside a tight graph: $(D-1)\binom b2\le Db-D-1\iff b=2\ (D\ge3),\ b\in\{2,3\}\ (D=2)$.

(vii) $n=2$ thetas $\theta(a,b,c)$: $a\le b\le c\le D$, $a+b+c=2D+1$.

(viii) $D=1$: $|V|=2$, $|I|=n+1$ (bananas, multi-edges).

(ix) counts: $D=3$: $1,2,16,230$ ($n\le4$); $D=4$: $1,3,42$; $D=5$: $1,4,116$; $D=6$: $1,5,242$ ($n\le3$).

Hypotheses: bulk vertices only (all coordinates integrated); simple graphs for D>=2; H,T>=0 integers; no fixed (defect) or boundary vertices

**(b)** proved: (i),(iii),(iv),(vi),(vii),(viii): elementary identities, all n, all D. checked: (v),(ix) enumeration: htk.catalog |V|<=8 (D=2 n<=6, D=3 n<=3, D=4 n<=2, D=5,6 n=1); explore/circuit-general/atlas/graphs_enum.py for (D,n)=(3,4),(4,3),(5,3),(6,3) [census.log]

**(c)** PLAN.md §3.1 (counting), §4 (legs), §10 (D=H+T), E8 (n:=H+T notation); code/htk/catalog.py docstring; code/htk/CONVENTIONS.md §7; explore/circuit-general/atlas/REPORT.md §1.2 (clique bound); LLC Table tab-sum-dictionary (Laman); [lit] Wang 2401.08113 Def.16 (4.3)-(4.4), GKW 2403.13049 (3.10)-(3.12), WW 2407.08667 Def.A.10. arbitrary size: yes

**(d)** [drv] identities; [chk] counts

**(e)**

- `python3 <scratchpad>/t1_counts.py` — PASS: 721 enumerated graphs (D=2 n<=6; D=3 n<=3; D=4 n<=2; D=5,6 n=1): |V|,|I|, sum(deg-2)=2n-2, subgraph bound, girth>=D+1, Laman counts 1,1,3,13,70,608; symbolic identities and clique bound D=2..7 — 2.6 s
- `python3 code/tests/test_engine.py` — PASS 11/11 (tree independence, exterior algebra, sign rules, extraction sign, catalog counts incl. (2,6), SP tight graphs T=0, plan independence, theta T=1 H=0..5, T=1 four loops, moments, oracle T=1); peak RSS 2571 MB — 156.0 s
- `python3 explore/circuit-general/atlas/census.py` — PASS (exit 0, completes): rows D=2 n<=6, D=3 n<=4, D=4,5,6 n<=3 as in T7.1(d) — 17.8 s

**(f)** no admissibility/counting rule with fixed (defect) or boundary vertices (PLAN E7 [open]); D=1 multigraphs outside htk.catalog (simple-graph atlas); htk enumeration only |V|<=8; D=4 n>=4, D=3 n>=5, D>=5 n>=4 not enumerated; role of (ii) for vanishing of non-admissible kernels not proved in REPO (T=0 convergence does not use (ii), T>=1 convergence does)

Conflicts: PLAN.md E8 writes n for H+T (n|V|=(n-1)|I|+n+1) vs n = loop number elsewhere (notation only); PLAN.md §10 row (2,0) 'non-SP from n=4' vs PLAN.md §3.2 / results/graph_counts.txt 'd=2 n=3 nonSP=1' (first non-SP graph at n=3, YD-reducible, rational; first irrational kernel at n=4, explore/ht-families/README.md table)

## T2.1 T2 representation theorem (bulk, kappa=0)

**(a)** $B_{ev}=\delta_{v,e(0)}-\delta_{v,e(1)}\ (v\ne v_*)$, $t=\mathrm{diag}(t_e)$, $t_e>0$ = resistances, $\Lambda=B^{\mathsf T}t^{-1}B$, $\varphi=\Lambda^{-1}\lambda$, $ty=B\varphi$:

$B^{\mathsf T}y=\lambda$ (Kirchhoff current), $Cty=0$ (Kirchhoff voltage), $\lambda_{v_*}=-\sum_{v\ne v_*}\lambda_v$, $\lambda_v\in\mathbb C^H$ = holomorphic momenta = injected currents, $y_e$ = currents.

$C$ positive cycle basis: $\det\binom{B^{\mathsf T}}{C}>0$; $M=CtC^{\mathsf T}$, $U=\det M=\sum_{T}\prod_{e\notin T}t_e$; $Uy_e=\sum_{T'}\big(\prod_{f\notin T'}t_f\big)y^{T'}_e$.

$\psi^i_r=\sum_eC_{re}y^i_e\,dt_e$, $\rho_n(M)=U^{-1/2}\mathrm{Pf}\big(-\tfrac12dM\,M^{-1}dM\big)$ ($n$ even), $\rho_{2k+1}=0$.

$\Omega_\Gamma=U^{-H}\rho_n(M)^{T}\wedge\prod_{i=1}^{H}\prod_{r=1}^{n}\psi^i_r=D(t)\,\iota_E(dt_0\wedge\cdots\wedge dt_{N-1})$, $E=\sum_et_e\partial_{t_e}$, $D(ct)=c^{-N}D(t)$.

$K_\Gamma(\lambda;z)=\int_{\mathbb{RP}^{N-1}_{>0}}e^{-\sum_ey_e\cdot z_e}\,\Omega_\Gamma$, $-\partial/\partial z^i_e\mapsto y^i_e$.

$T=0$: $K_\Gamma=\sigma_T^{H}\epsilon(n,H)\int e^{-\sum y\cdot z}\bigwedge_r d^Hy_{c_r}$, $\epsilon(n,H)=(-1)^{nH+\binom n2\binom H2}$, $\sigma_T=\varepsilon_T\det B_T$; $H=2$: $\Omega_\Gamma=(-1)^{\binom n2}\bigwedge_rd^2y_{c_r}$.

Rules: $C\to AC$: $K\to(\det A)^DK$; reverse $k$ edges with $z_e\to-z_e$: $(-1)^{Dk}$; edge permutation $\pi$: $\mathrm{sgn}(\pi)^{D+1}$; vertex relabelling (root last): $\mathrm{sgn}(\pi)^D$.

Sources: $I^{\rm S1}=(-1)^{n(n+1)/2}K$ $(2,0)$; $I^{\rm S2}=(-1)^{n(n+1)/2}K$ $(3,0)$; $\mathcal K^{\rm S3}=(-1)^{n(n+1)/2}K$ $(5,1)$.

Position space: S1 $(-8\pi^2)^{-n}I^{\rm S1}$; S2 $+(8\pi^3)^{-n}I^{\rm S2}$ (direct; vertex volumes in front); S3 $(-\mathrm i/64\pi^{11/2})^n\mathcal K^{\rm S3}$; $(2,1)$: $G_\Gamma=(-1)^{n(n-1)/2}(8\pi^{5/2})^{-n}K$; $(1,1)$: $\Omega^{\rm GKW}/\Omega=-1/(4\pi)$ ($n=2$), $\alpha_\Gamma=(-1)^n(4\pi)^{-n/2}\rho_n(M_C)$.

$T=1$ theta: $K_{\theta}(\lambda;0)=s\frac{D_\theta}{2}\frac{\prod_P\Gamma(H+\frac32-n_P)}{\Gamma(H+\frac32)\prod_P(n_P-1)!}$, $s=(-1)^{\lceil H/2\rceil+(H+1)(q+1)}$ (positive basis) $=(-1)^{H(H+1)/2}(\det A)^D$ (basis $C_3$).

Hypotheses: connected, tight N-1=nD, oriented ordered edges, root v_*, balanced lambda, kappa=0, bulk vertices; position-space factors per theory (S1 4d N=1 (2,0); S2 hCS C^{3|2} (3,0); S3 11d sugra (5,1); 5d CS (2,1); 3d N=2 (1,1))

**(b)** proved: definition; transformation rules (one-line, all sizes: Paper II prop:rules, CONVENTIONS §2.1-2.2); current-area identity all n (Paper I eq. networks:current-area for H=2; CONVENTIONS §2.3 all H); position->Schwinger derivation all n at (2,0) (LLC eq-C-current-delta-integral -> eq-operatope, Prop b-00169), at (5,1) (S3 thm-master, external file), general-D extraction identity CONVENTIONS §4 [drv]; (2,1) constant (8 pi^{5/2})^{-n} all n (Paper II Rem rem:general-n, [drv]). checked: S1 fans n=1..4, S2 box/A/B, S3 heptagon/thetas, S4 polygons d=2..5 and ladder n<=4 (test_known); tree independence, sign rules, extraction-sign formula (test_engine); (2,1) heat-mark identity n=2 (4 graphs), n=4 (50 graphs, 1911 values), n=6 (one graph) (Paper II Rem rem:general-n); (3,0) 68 marked facets n<=3 (Paper II eq:6d-norm)

**(c)** code/htk/CONVENTIONS.md §§1-4; papers/II_supercharges/sec2_setup.tex §sec:kernel (eq:K, prop:rules), §sec:normalization (prop:raw, rem:general-n, eq:N2, eq:6d-norm); papers/I_circuits/sections/networks.tex §networks:conventions; sources/LLC_main.tex eq-sum-operatope-def, eq-sum-kirchhoff-laws, Table tab-sum-dictionary, Remark b-00176 (circuit dictionary), eq-operatope; PLAN.md §2 P4, §3.3 E8. arbitrary size: yes

**(d)** [drv] definition/rules/current-area; [LLC] (2,0) derivation; [chk] normalizations (test_known, test_engine)

**(e)**

- `python3 code/tests/test_known.py` — PASS 16/16 (S1 fans, S1 general sources, S1 triangle, S4 polygons/chain/ladder, S2 box/A/B, S3 extraction/heptagon/thetas/currents, rho_odd, S3 H=0, oracle) — 117.7 s
- `python3 code/tests/test_engine.py` — PASS 11/11 (tree independence, exterior algebra, sign rules, extraction sign, catalog counts incl. (2,6), SP tight graphs T=0, plan independence, theta T=1 H=0..5, T=1 four loops, moments, oracle T=1); peak RSS 2571 MB — 156.0 s
- `python3 <scratchpad>/theta_sign.py` — PASS: Paper II eq:T1 sign (-1)^{H(H+1)/2} in basis C_3 times (det A)^D equals CONVENTIONS s=(-1)^{ceil(H/2)+(H+1)(q+1)} on all 16 thetas D<=6 — 0.5 s

**(f)** no single proof of the position-space constant for all (H,T) (constants derived per space: (2,0),(3,0),(2,1),(1,1),(5,1)); GKW holomorphic factor rho_Gamma[lambda;z] (3.52) not compared with U^{-1}prod psi (topological/REPORT.md §7); (3,0) normalization relies on external S2 note; kernels at non-tight N-1 != nD not defined (degree mismatch)

Conflicts: (a) Schwinger normalization of y: LLC/PLAN P4 y_e=(xbar_{e(0)}-xbar_{e(1)})/(2t_e) (node potential xbar/2); Paper II eq:5d-edge y_e=(zbar_{e(0)}-zbar_{e(1)})/(4t_e), eta_e=tau_e/(2 sqrt t_e); PLAN E8 (GKW) y_e=xbar_e/t_e, s_e=x^R_e/t_e^{1/2}; topological/REPORT.md §0 w_e=tau_e/(2t_e); line-defects/README.md Gaussian exp(-|Z_e|^2/t_e): t differs by factors 1,2,4 between files (projective K unchanged by uniform t->ct). (b) PLAN.md §2 row P4 (general d): I_Gamma = eps_T det B_T int wedge_{e notin T} d^d y_e = eps(n,d) sigma_T^{d+1} K by CONVENTIONS §3 (int wedge d^d y_c = eps(n,d) sigma_T^d K): tree-independent only for odd d (= S2 eq-kernel-def); at d=2 it differs from LLC eq-sum-operatope-def (no eps_T det B_T factor) by sigma_T. (c) S2 eq-B-norm printed (-1/8pi^3)^n vs direct +(8pi^3)^{-n} (CONVENTIONS §3 note; Paper II eq:6d-norm 'corrects the scalar sign (-1)^n'). (d) GKW HTML v1 eq.(109) (=Higher.tex (3.59)) bitriangle prefactor -pi^2/4: misprint for +1/(8pi) (Paper II rem:gkw109); ht-d2/REPORT.md §1.6 omega^{(3.59)}=+-(pi^2/2) Omega_htk consistent with it. (e) theta sign: Paper II eq:T1 (basis C_3) vs CONVENTIONS §3 (positive basis): consistent (theta_sign replay)

## T2.2 T2 external topological momenta kappa

**(a)** $\kappa_v\in\mathbb R^T$, $\sum_v\kappa_v=0$; $\bar w=t^{-1}B\Lambda^{-1}\kappa$ (same circuit as $y$), $P(t)=\sum_et_e|\bar w_e|^2=\mathrm{tr}(\kappa^{\mathsf T}\Lambda^{-1}\kappa)$.

Fourier convention (source $\mathrm i\kappa$): per real direction Gaussian edge field, mean $\mathrm i\bar w$, covariance $\tfrac12\big(t^{-1}-C^{\mathsf T}M^{-1}C\big)$, directions independent; block on ordered $S$ ($|S|=n$): $\det C_{[:,S]}\times$ Wick moment.

$\Omega_\Gamma[\kappa]=e^{-P}U^{-H-T/2}\Big[\bigwedge_{a=1}^{T}\big\langle\textstyle\prod_r\psi^{\tau_a}_r\big\rangle\Big]\wedge\prod_{i,r}\psi^i_r$; after removing $\mathrm i^{nT}$: unpaired edge $\to\bar w_e$, pair $e\ne f\to+\tfrac12(C^{\mathsf T}M^{-1}C)_{ef}$; $\langle\delta\psi\,\delta\psi\rangle=-\tfrac12dM\,M^{-1}dM$; $\iota_E\Omega_\Gamma[\kappa]=0$.

Laplace convention (CONVENTIONS §2, topological/REPORT.md §0, S3): $D_\kappa\,\iota_E\mathrm{vol}=U^{-H-1/2}e^{+\sum_et_e\bar w_e^2}\big\langle\prod_r(\bar\psi^\tau_r+\delta\psi^\tau_r)\big\rangle\wedge\prod_{i,r}\psi^i_r$; $\mathcal T_\Gamma[1;0]=\rho_n$.

Hypotheses: T>=1, real kappa (Fourier) or real Laplace source; positive times; bulk vertices

**(b)** proved: Gaussian moment identity and horizontality, all sizes (bulk-fourier/README.md §'Fourier continuation on a marked face'; sourced-locality/README.md §1, §4). checked: bulk-fourier checks (bigon, tetrahedron subdivision, K33 at kappa!=0); sourced-locality 1680 Wick words

**(c)** explore/circuit-general/bulk-fourier/README.md §1; explore/circuit-general/sourced-locality/README.md §§1,4; code/htk/CONVENTIONS.md §2 (brute layer); explore/circuit-general/topological/REPORT.md §0-1. arbitrary size: yes

**(d)** [drv]+[chk]

**(e)**

- `python3 explore/circuit-general/bulk-fourier/checks.py` — PASS: bigon interval (-496769616816,-496769616815)e-12; tetrahedron finite integral enclosure, 126 proper subsets; K33 radial coefficients, 510 proper subsets; 50 archived outputs agree — 1.0 s
- `python3 explore/circuit-general/sourced-locality/verify.py` — PASS: 261 orders, 1905 Gaussian entries, 189 form coefficients, 420 words, 1680 Wick words; 4 negative controls rejected; certificate equal — 2.1 s
- `python3 explore/circuit-general/topological/t1_normalization.py` — PASS: 88 graphs, 0 failures; Phi_GKW = det(G)^{-1} Pf; bitriangle (3.56) True — 3.6 s

**(f)** for kappa!=0 the form is not basic: finite-cutoff integrals depend on the slice (topological/REPORT.md §5, §7); only the local limit is defined (T3.1); kappa at fixed/boundary vertices not treated

Conflicts: sign of P: Fourier e^{-P} (bulk-fourier, sourced-locality) vs Laplace e^{+P} (CONVENTIONS §2, topological/REPORT.md §0 with int e^{kappa.tau}); kappa_Laplace = i kappa_Fourier; the same symbol kappa_v is used for both

## T2.3 T2 defect (fixed) vertices

**(a)** Per complex coordinate: $B=(B_I,B_D)$ (integrated, fixed), scalar Gaussian $\exp(-|Z_{e(0)}-Z_{e(1)}|^2/t_e)$, $L=B^{\mathsf T}t^{-1}B$.

$\langle Z_I\rangle=-L_{II}^{-1}L_{ID}Z_D$, $\langle(Z_I-\langle Z_I\rangle)(\bar Z_I-\langle\bar Z_I\rangle)^{\mathsf T}\rangle=L_{II}^{-1}$, boundary Gaussian matrix $L_{DD}-L_{DI}L_{II}^{-1}L_{ID}$, mean currents $t^{-1}(B_DZ_D+B_I\langle Z_I\rangle)$; each integrated complex coordinate: factor $(\det L_{II})^{-1}\times$ scalar measure factor.

Straight complex line: normal coordinates of defect vertices $=0$; tangent coordinate fixed or integrated. Each integrated component meets a fixed vertex (else remove a translation mode).

Example $\mathbb C^3$ one-loop box: $u+v+s=1$, means $(v+s)w+uz$, $sw+(u+v)z$; normal covariance/$R$: $\begin{pmatrix}u(v+s)&us\\us&s(u+v)\end{pmatrix}$, $\det=uvs$; $\mathcal M_{0000}=(2w+z)d\bar z_0/[96\pi^2(w-z)]$.

Hypotheses: finite Schwinger integrand before small-time extension; straight lines/planes; each integrated component attached to a fixed vertex

**(b)** proved: Gaussian completion of squares (elementary, all sizes). checked: Fernandez (C.10) 3,696 coefficients through transverse order 8; 25 tangent-power choices; Bittleston (C.11),(C.14),(C.15) values (line-defects/README.md)

**(c)** explore/line-defects/README.md (first section; chain.py, check_gauge.py); PLAN.md §3.3 E7; explore/line-defects/higher_f/README.md (ordered interval integrals). arbitrary size: yes

**(d)** [drv] Gaussian formulas; [chk] literature coefficients

**(e)**

- `python3 explore/line-defects/chain.py` — PASS: grounded covariance, gauge box, three gravity boxes — 0.5 s

**(f)** no projective kernel K_Gamma with defect vertices (no Omega_Gamma normalization, no counting/admissibility, no convergence or local-limit theorem, no vanishing rules); PLAN E7 [open]; boundary (half-plane) vertices only numerically (topological/REPORT.md §6, [chk-num]) and in boundary-four

Conflicts: defect Gaussian exp(-|Z|^2/t) (covariance L_II^{-1}) vs bulk real Gaussian exp(-x^T Lambda x) (covariance (1/2)Lambda^{-1}) and heat kernels exp(-|x|^2/4t): t rescaled by 4

## T3.1 T3 convergence: T>=1, real external momenta, local limit

**(a)** $\Gamma$ admissible, $n\ge1$, $H\ge0$, $T\ge1$, $\kappa$ real, $W$ finite word of original currents $y^i_e$, $\partial_{\rm UV}[\varepsilon,L]=\{\min_et_e=\varepsilon,\ \max_et_e\le L\}$, $L\in(0,\infty]$:

$$\lim_{\varepsilon\downarrow0}\int_{\partial_{\rm UV}[\varepsilon,L]}W\,D_\kappa(t)\,\iota_E\!\textstyle\bigwedge_edt_e=\int_{\mathbb{RP}^{N-1}_{>0}}W\,\Omega_\Gamma\big|_{\kappa=0}.$$

Chart $s_{e_1}\le\cdots\le s_{e_N}=1$, $x_k=s_{e_k}/s_{e_{k+1}}$, $A_k=\{e_1..e_k\}$, $t=rs$:

$U(s)\ge\prod_kx_k^{\ell(A_k)}$, $|\partial s/\partial x|=\prod_kx_k^{k-1}$, $|y^i_e|\le\sum_{v\ne v_*}|\lambda^i_v|$, $|\bar w_e|\le\sum_{v\ne v_*}|\kappa_v|$, $\big|\tfrac12(C^{\mathsf T}M^{-1}C)_{ef}\big|\le\frac1{2\sqrt{s_es_f}}$,

$j$ unpaired means: scale $r^{j/2}e^{-rP(s)}$, $r^{j/2}e^{-rP}\prod|\bar w_e|\le\lceil j/2\rceil!\prod s_e^{-1/2}$;

exponent of $x_k$ plus one $\ge k-(H+\tfrac T2)\ell(A_k)-\tfrac12(k-H\ell(A_k))=\tfrac12(k-D\ell(A_k))\ge\tfrac12$ $\Rightarrow$ majorant $c\prod_{k=1}^{N-1}x_k^{-1/2}$ on all $N!$ charts;

tail: $\int_{\prod x_k<\varepsilon/L}\prod x_k^{-1/2}\le4^{N-1}(\varepsilon/L)^{1/4}$; $c$ explicit ($(N-1)!/(n!)^{H+T}$, partial matchings$^T$, $\lceil nT/2\rceil!$, tree bounds).

Corollary: local kernel $=0$ for $T\ge2$ and for $T=1$, $n$ odd, at every real $\kappa$.

Hypotheses: subgraph bound (ii) of T1.1 used for the exponent; bulk vertices; finite word; real kappa

**(b)** proved: all admissible graphs, all n>=1, all H>=0, T>=1, every finite word, L finite or infinite. checked: bigon (0,1) eps=2, L=14; subdivided tetrahedron (1,1) eps=1, L=5/4 (7 faces, 126 subsets); K33 (1,1) local first-current value 2243/4725 pi^2 - 121/2520 pi^4 and radial coefficients (510 subsets); 50 archived outputs

**(c)** explore/circuit-general/bulk-fourier/README.md §'Absolute convergence at every corner'; explore/circuit-general/period-theorem-audit/README.md §2; tree-current bound: explore/circuit-general/twistor-wheel-periods/README.md §'Original current Jacobian'. arbitrary size: yes

**(d)** [drv] proof in README (PLAN.md '6 December 2026 [chk]' entry tags it [chk]); [chk] controls

**(e)**

- `python3 explore/circuit-general/bulk-fourier/checks.py` — PASS: bigon interval (-496769616816,-496769616815)e-12; tetrahedron finite integral enclosure, 126 proper subsets; K33 radial coefficients, 510 proper subsets; 50 archived outputs agree — 1.0 s
- `python3 code/tests/test_bulk_momentum.py` — PASS 5/5 — 0.5 s
- `python3 code/tests/test_bulk_kernels.py` — PASS 12/12 — 1.0 s

**(f)** uses admissibility at T>=1 (no statement for non-admissible graphs); no defect or boundary vertices; finite-epsilon integrals are kappa- and slice-dependent; constant c crude; no uniform bound in n

Conflicts: none found; PLAN tag [chk] vs README proof [drv-level]

## T3.2 T3 convergence: T=0, scalar periods and current moments

**(a)** (a) $I_q(G;\alpha)=\int\prod_et_e^{\alpha_e-1}U_G^{-q}\,\Omega$, $\sum_e\alpha_e=nq$, $\alpha,q$ integers: convergent $\iff\sum_{e\in S}\alpha_e>q\,h(S)\ \ \forall\varnothing\ne S\subsetneq E$; numerator $P$: $\iff$ every surviving monomial satisfies it.

Greedy sector: $U_G(t(x))=\prod_{j=1}^{N-1}x_j^{h(S_j)}U_\sigma(x)$, $1\le U_\sigma\le\#\{\text{spanning trees}\}$; pullback $\prod_jx_j^{\sum_{e\in S_j}\alpha_e-qh(S_j)-1}U_\sigma^{-q}dx$.

Rational $q,\alpha$: convergent $\iff(q,a)\in\mathrm{int}\,\mathrm{cone}\{(1,v)\}$, $v$ = cotree indicators.

(b) $N=1+nH$, any connected $\Gamma$, word of $m$ currents: $D(t)\prod_et_e=(-1)^{N-1}\sigma_T^H\epsilon(n,H)\det\big(F^{\mathsf T}\mathrm{diag}(p)B\big)$, $p_\tau=\prod_{e\notin\tau}t_e/U$; Cauchy-Binet summands $=c\,I_q(\Gamma;\alpha)$, $q=N+m$, $\alpha_e=\sum_{\tau\in\mathcal S}b_{\tau e}+\sum_jb_{\rho_je}$, each with $\sum_{e\in S}\alpha_e\ge q\,h(S)+1$ $\Rightarrow$ every summand absolutely convergent.

(c) $H=2$, $N=2n+1$, bridgeless: $\tau_\Gamma n!$ cube charts, $1\le\tilde U\le\tau_\Gamma$, currents pole-free on closed cubes, integrand continuous $\Rightarrow$ every finite moment absolutely integrable; bridge $\Rightarrow$ all moments $=0$.

Hypotheses: T=0, kappa=0, bulk vertices; (b) tightness N=1+nH only (no subgraph bound); (c) H=2

**(b)** proved: (a),(b),(c) all sizes. checked: Paper I first-level test: 2,792 residue cases, 300,276 convergent labelled power vectors (strict cycle-rank inequality); twistor-wheel census 555 stored checks

**(c)** papers/I_circuits/sections/periods.tex Lemma periods:greedy, Prop periods:integer-convergence; papers/I_circuits/sections/effective.tex Thm periods:effective (proof, cone criterion); papers/I_circuits/sections/networks.tex Prop networks:atlas, eq. networks:cube-integrand; explore/circuit-general/twistor-wheel-periods/README.md §'A finite sum of individually convergent integrals'; [lit] Wang 2401.08113 (finiteness), Panzer 2023 Prop 2.9. arbitrary size: yes

**(d)** [drv] proofs; [chk] finite tests

**(e)**

- `cd papers/I_circuits && python3 -B verification/first-level.py | cmp - verification/first-level.json` — PASS: output byte-identical to first-level.json (2,792 residue cases, 300,276 convergent labelled power vectors) — 6.3 s
- `python3 explore/circuit-general/twistor-wheel-periods/checks.py` — PASS: twelve complete integrals through third current order and four original densities agree — 4.7 s

**(f)** defect/boundary vertices absent; local limit at T=0 with heat cutoff not separately stated (projective integral taken directly)

Conflicts: none found

## T3.3 T3 convergence: T=1, kappa=0, even n

**(a)** Every connected $\Gamma$ with $N-1=n(H+1)$, $n$ even, $\kappa=0$: in each ordered sector ($t_1\ge\cdots\ge t_N$, $t_1=1$, $s_j=\sqrt{t_{j+1}/t_j}$) $\rho_n=2^{n/2}\mathrm{Pf}(MR)/\sqrt{\det M}$, $R=-\tfrac14M^{-1}dM\wedge M^{-1}dM$, extends smoothly to the closed cube; currents $y=y^0+C^{\mathsf T}\ell$ smooth; $\Omega_\Gamma\times$(polynomial in $y$)$\times e^{-\sum y\cdot z}$ absolutely integrable.

SP reductions: $K_\Gamma(\lambda;0)\in\pi^{n/2+2E}\mathbb Q[\lambda]$, $E=\sum_{\text{series nodes}}\lfloor\#\{\text{odd-loop children}\}/2\rfloor$ (also with rational polynomial insertions).

Hypotheses: T=1, kappa=0, n even, bulk vertices; second statement: series-parallel

**(b)** proved: all sizes. checked: sector_regularity n=2,4,6

**(c)** explore/ht-families/README.md §1 (sector extension), §2 (Dirichlet expansion, power of pi); explore/ht-families/positive_period.md (independence of E). arbitrary size: yes

**(d)** [drv]; [chk]

**(e)**

- `python3 explore/ht-families/verify/sector_regularity.py` — PASS: n=2,4,6 sector regularity and nonzero Pfaffians — 1.6 s
- `python3 explore/ht-families/verify/positive_period.py` — PASS: U matches all 54 bases; period 1/6 pi^4 for both terminal choices; 510 proper subsets, minimum convergence exponent 1/2 — 0.5 s

**(f)** kappa!=0 handled only via local limit (T3.1); non-SP: no period-field statement

Conflicts: none found

## T4.1 T4 vanishing: T>=2

**(a)** For every positive family $M(t)$ (every graph, every cycle basis), $n\ge1$:

$\mathrm{tr}(M^{-1}dM)^{2j}=0\Rightarrow\det\big((M^{-1}dM)^2\big)=0$ (Newton over the commutative algebra of even forms),

$\rho_n\wedge\rho_n=U^{-1}\det\big(-\tfrac12dM\,M^{-1}dM\big)=(-\tfrac12)^n\det\big((M^{-1}dM)^2\big)=0$.

$\Rightarrow$ $\kappa=0$, $T\ge2$, $n\ge1$: $\Omega_\Gamma\equiv0$ pointwise, every $H$, every finite current word; real $\kappa$: local kernel $=0$ (T3.1).

Circuit form (Balduf-Gaiotto): $\rho_n\wedge\rho_n=2^{-n}\sum_{S_1\cap S_2=\varnothing}\det K_{S_1S_2}\mathrm{Haf}K_{S_1S_1}\mathrm{Haf}K_{S_2S_2}dt_{S_1}\wedge dt_{S_2}$, $K=C^{\mathsf T}M^{-1}C$, coefficient sums $Q_E=0$ by an alternating-cycle involution.

Hypotheses: kappa=0 at finite times (pointwise); kappa real: local limit only; bulk vertices

**(b)** proved: all n>=1, all graphs, all H (period-theorem-audit §1; topological/REPORT.md §3.2). checked: every admissible graph D<=4, n<=3 (2 points) and D<=3, n=4 (t1_rho_square); D<=4, n<=3 every splitting H+T (t1_vanishing); taxonomy states chk to n=8

**(c)** explore/circuit-general/period-theorem-audit/README.md §1; explore/circuit-general/topological/REPORT.md §3.2, §3.3, §4; [lit] Balduf-Gaiotto 2408.03192 Thm 2, Wang-Williams 2407.08667 Props 3.23, 3.26. arbitrary size: yes

**(d)** [drv] proof (audit: 'valid at arbitrary size'); [chk]; [lit]

**(e)**

- `python3 explore/circuit-general/period-theorem-audit/verify.py` — PASS (controls) / stale hash guard: exit 1 only at the final input-hash assertion (papers/I_circuits/sections/periods.tex changed after the receipt); control blocks equal checks.json (period_audit_controls) — 2.6 s
- `python3 <scratchpad>/audit_diff.py` — PASS: exterior, original_graphs, angular, wheels blocks equal checks.json; 4/5 input hashes equal, periods.tex hash differs (stale guard) — 2.8 s
- `python3 explore/circuit-general/topological/t1_rho_square.py` — PASS: graphs True, P_n True, non-graphic True, hafnian identity True (rho_n^rho_n=0 every admissible graph D<=4 n<=3, D<=3 n=4; sign-dropped control nonzero) — 187.6 s
- `python3 explore/circuit-general/topological/t1_vanishing.py` — PASS: V1, V2 hold (D<=4 n<=3 all splittings; kappa=0 T=1 odd n: Om=0 on 42/42 at D=4 n=3 H=3; kappa!=0: Om!=0 on 42/42) — 14.1 s

**(f)** finite-cutoff integrals at kappa!=0 do not vanish (T4.3); defect/boundary vertices: no vanishing statement (4d CS with Wilson lines (1,2) nonzero crossings exist)

Conflicts: status tags disagree: PLAN.md §10 row (H,T>=2) '[chk D<=4, n<=3]'; PLAN.md §10 taxonomy paragraph / explore/taxonomy '[drv; chk to n=8]'; period-theorem-audit/README.md 'proofs valid at arbitrary size'

## T4.2 T4 selection: T=1 odd n

**(a)** $T=1$, $n=2k+1$, $\kappa=0$: $\rho_n=0$ (odd centered Gaussian moment; Pfaffian of odd size) $\Rightarrow\Omega_\Gamma\equiv0$, all $H$, all words; $Q_{2k+1}=0$ (Paper II §sec:odd). Real $\kappa\ne0$: $\Omega_\Gamma[\kappa]\ne0$ pointwise (42/42 graphs, $D=4$, $n=3$, $H=3$), local kernel $=0$ (T3.1).

Hypotheses: T=1, kappa=0 (or local limit), bulk vertices

**(b)** proved: all n odd, all graphs, all H. checked: rho_odd (test_known); D<=4, n<=3 (t1_vanishing); taxonomy 'chk n<=5'; spiders n=3,5 K=0

**(c)** papers/II_supercharges/sec2_setup.tex §sec:odd; explore/circuit-general/period-theorem-audit/README.md §1; explore/circuit-general/topological/REPORT.md §4. arbitrary size: yes

**(d)** [drv] (trivial); [chk]

**(e)**

- `python3 code/tests/test_known.py` — PASS 16/16 (S1 fans, S1 general sources, S1 triangle, S4 polygons/chain/ladder, S2 box/A/B, S3 extraction/heptagon/thetas/currents, rho_odd, S3 H=0, oracle) — 117.7 s
- `python3 explore/circuit-general/topological/t1_vanishing.py` — PASS: V1, V2 hold (D<=4 n<=3 all splittings; kappa=0 T=1 odd n: Om=0 on 42/42 at D=4 n=3 H=3; kappa!=0: Om!=0 on 42/42) — 14.1 s

**(f)** defect vertices: reflection argument for contacts only in 5d (Paper II Lemma lem:contacts)

Conflicts: PLAN.md §10 taxonomy paragraph '[drv; chk n<=5]' vs one-line proof valid at all n

## T4.3 T4 finite-cutoff non-vanishing (control)

**(a)** Polygon, $T+1$ vertices, $H=0$, $\kappa$ = identity columns: density $\frac{(-\mathrm i)^Te^{-\mathrm{tr}\Lambda^{-1}}}{(t_0+\cdots+t_T)^{T/2+1}}$, $\mathrm{tr}\Lambda^{-1}|_{t=s}=\frac{sT(T+2)}6$;

$T=2$: $\frac{e^{-3/2}}{243}<\big|\int_{\partial_{\rm UV}[1,9/8]^3}\Omega\big|<\frac{e^{-4/3}}{192}$; $T=3$: $\frac{\sqrt2e^{-45/16}}{7776}<\big|\int_{\partial_{\rm UV}[1,9/8]^4}\Omega\big|<\frac{e^{-5/2}}{4096}$.

Hypotheses: finite epsilon=1, L=9/8, kappa!=0

**(b)** proved: explicit bounds (monotonicity of energy). checked: independent rational intervals in sourced-locality/verify.py

**(c)** explore/circuit-general/sourced-locality/README.md §5. arbitrary size: no

**(d)** [chk]

**(e)**

- `python3 explore/circuit-general/sourced-locality/verify.py` — PASS: 261 orders, 1905 Gaussian entries, 189 form coefficients, 420 words, 1680 Wick words; 4 negative controls rejected; certificate equal — 2.1 s

**(f)** example only

Conflicts: none

## T4.4 T4 selection: E>0 kernels at T=1 (odd-loop triangle)

**(a)** $H=T=1$, $n$ even, $N=2n+1$, $\kappa=0$; $\Gamma$ = three two-terminal subnetworks around a triangle, all loop numbers odd: $K_\Gamma(\lambda;z)=0$ for all $\lambda,z$ and every polynomial insertion (Pfaffian transgression $\rho_n=d(\cdots)$, primitive vanishes on $x_i=0$, Stokes).

$\Rightarrow$ every SP reduction with $E>0$ at $H=T=1$: $K_\Gamma\equiv0$; disconnected cycle matroid or bridge: form $\equiv0$.

$H\ge2$ false: $K=-\pi^4/26880$ ($H=2$, $n=4$, $E=1$); dimension raising: $\pi^4/3870720$ ($H=3$), $-25\pi^4/39239811072$ ($H=4$).

Hypotheses: H=T=1, kappa=0, n even; subnetworks need not be SP

**(b)** proved: all sizes (H=1). checked: six six-loop census graphs (odd_triangle.py); H=2..4 counterexamples

**(c)** explore/ht-families/odd_triangle.md; explore/ht-families/README.md (headline); explore/ht-families/h2_odd_triangle.md; explore/ht-families/dimension_raise.md. arbitrary size: yes

**(d)** [drv]; [chk]

**(e)**

- `python3 explore/ht-families/verify/odd_triangle.py` — PASS: six six-loop census graphs, all source columns — 0.5 s
- `python3 explore/ht-families/verify/h2_odd_triangle.py` — PASS: K/pi^4 = -1/26880 (H=2), 1/3870720 (H=3), -25/39239811072 (H=4) — 1.0 s
- `python3 explore/ht-families/verify/positive_period.py` — PASS: U matches all 54 bases; period 1/6 pi^4 for both terminal choices; 510 proper subsets, minimum convergence exponent 1/2 — 0.5 s

**(f)** H>=2: no characterization of vanishing E>0 kernels; non-SP E undefined

Conflicts: none

## T4.5 T4 dipole vanishing (conjectural)

**(a)** $H=T=1$, $\kappa=0$: $\lambda_{e(0)}=-\lambda_{e(1)}=\lambda$, all other $\lambda_v=0$ $\Rightarrow D_\Gamma(t)=0$. Consequences: fans $\lambda_1\lambda_{n+1}\mid g_n$; single trees $l_0\mid K$; tadpoles with $L\ge1$: $D\equiv0$.

Partial: $\Gamma=e_0\parallel\Gamma'$: $\Omega_\Gamma=U_\Gamma^{-3/2}J'^n\,\mathrm{Pf}_{\Gamma''}\wedge\bigwedge_c\psi'_c\wedge ds/s$; vanishing of $\mathrm{Pf}_{\Gamma''}\wedge\bigwedge_c\psi'_c$ open.

Hypotheses: H=T=1, kappa=0, sources supported on the two ends of one edge

**(b)** proved: none (general proof open). checked: all tight D=2 graphs n=2 (5/5 edges) and n=4 (117/117 (graph, edge)), 2 rational points each; non-adjacent pairs fail (0/1, 26/78 nonzero) as control

**(c)** explore/circuit-general/ht-d2/REPORT.md §2.5. arbitrary size: no

**(d)** [chk] only

**(e)**

- `python3 explore/circuit-general/ht-d2/dipole_check.py` — PASS: n=2 5/5, n=4 117/117 edge dipoles D=0; non-adjacent pairs 0/1, 52/78 (control) — 1.6 s

**(f)** proof for general graphs; n>=6; H>=2; T=0 analogue

Conflicts: none

## T4.6 T4 other structural zeros

**(a)** (a) bridge $\Rightarrow$ current Jacobian deficient $\Rightarrow$ all moments $=0$ ($T=0$); $T=1$, $\kappa=0$: bridge or disconnected cycle matroid $\Rightarrow$ form $=0$.

(b) source-free tight two-terminal $S$, $H\ge2$, $n_S\ge1$: $y_S=aJ$, $\psi^i_r(S)=J^i\alpha_r$, $\prod_i\alpha_r\wedge\alpha_r=0\Rightarrow D_\Gamma\equiv0$ ($T=0$).

(c) $D=2$, sources on fewer than two vertices $\Rightarrow K\equiv0$; $(2,0)$ unicyclic $Q_n$ graphs (case b): $y_e=c_e\lambda$ collinear $\Rightarrow0$.

(d) $D=2$ symmetric source-free sibling subtrees: $\mathrm{sgn}(\pi)^{D+1}\mathrm{sgn}(\pi)^D=-1$ on an odd edge permutation $\Rightarrow K(\lambda;0)=0$.

Hypotheses: as stated per item

**(b)** proved: (a),(b),(d) one-line derivations, all sizes; (c) LLC Lemma b-00213. checked: (b) 3 graphs H=2,3 (check_sourcefree); (c) census counts D=2 n<=6

**(c)** papers/I_circuits/sections/networks.tex §networks:cubes (bridge); explore/ht-families/odd_triangle.md 'Application to c5'; explore/circuit-general/locality/REPORT.md §1.6; explore/circuit-general/atlas/REPORT.md §2; explore/circuit-general/ht-d2/REPORT.md §2.4, §3.3; LLC Lemma b-00213. arbitrary size: yes

**(d)** [drv]; [chk]; [LLC]

**(e)**

- `python3 explore/circuit-general/locality/check_sourcefree.py` — PASS: identical to check_sourcefree.log (D=0 without internal sources, nonzero with) — 0.5 s

**(f)** (d) at n=4 T=1 only MC-consistent; no general classification of zero kernels

Conflicts: none

## T5.1 T5 Ohm locality: sourced Gaussian elimination (all (H,T), kappa, finite cutoff)

**(a)** Interior $\circ$, retained $R$ (root in $R$): $E=-\Lambda_{\circ\circ}^{-1}\Lambda_{\circ R}$, $\Lambda'=\Lambda_{RR}-\Lambda_{R\circ}\Lambda_{\circ\circ}^{-1}\Lambda_{\circ R}$, $\lambda'_R=\lambda_R+E^{\mathsf T}\lambda_\circ$, $\kappa'_R=\kappa_R+E^{\mathsf T}\kappa_\circ$;

prefactor $(\det\Lambda_{\circ\circ})^{-T/2}e^{-\mathrm{tr}(\kappa_\circ^{\mathsf T}\Lambda_{\circ\circ}^{-1}\kappa_\circ)}$; $x_\circ=Ex_R+\mathrm i\Lambda_{\circ\circ}^{-1}\kappa_\circ+\eta$, $\langle\eta\eta^{\mathsf T}\rangle=\tfrac12\Lambda_{\circ\circ}^{-1}$, $\eta\perp x_R$;

$y=\big((t^{-1}B)_R+(t^{-1}B)_\circ E\big)\Lambda'^{-1}\lambda'_R+(t^{-1}B)_\circ\Lambda_{\circ\circ}^{-1}\lambda_\circ$; internal edge covariance $\tfrac12(t^{-1}B)_\circ\Lambda_{\circ\circ}^{-1}(t^{-1}B)_\circ^{\mathsf T}$;

$\det\Lambda=\det\Lambda_{\circ\circ}\det\Lambda'$, $\mathrm{tr}\,\kappa^{\mathsf T}\Lambda^{-1}\kappa=\mathrm{tr}\,\kappa_\circ^{\mathsf T}\Lambda_{\circ\circ}^{-1}\kappa_\circ+\mathrm{tr}\,\kappa'^{\mathsf T}_R\Lambda'^{-1}\kappa'_R$; independent of grouping/order.

$\Rightarrow$ every omitted-edge coefficient of $\Omega_\Gamma[\kappa]\times W$ preserved at positive times; $\int_{\partial_{\rm UV}[\varepsilon,L]}$ preserved for $0<\varepsilon<L<\infty$.

$\kappa=0$ composite form: $gBL^{-1}B^{\mathsf T}g=g(B_R+B_Ih)L_r^{-1}(B_R+B_Ih)^{\mathsf T}g+gB_IL_{II}^{-1}B_I^{\mathsf T}g$, $g=t^{-1}$, $h=-L_{II}^{-1}L_{IR}$; $U=(\prod t)\det L$, $F=(\prod t)\det L_{II}$.

Hypotheses: all H,T>=0; arbitrary balanced lambda, real kappa; every finite word of original currents; positive finite times; bulk vertices

**(b)** proved: all sizes, finite cutoff (generating-integral proof). checked: 261 elimination orders, 1,905 Gaussian entries, 189 form coefficients, 420 words, 1,680 Wick words, T=1,2,3, (1,2),(2,2),(1,3), K33; 4 negative controls; composite: 50 integrated K33/two-star outputs

**(c)** explore/circuit-general/sourced-locality/README.md §§1-4; explore/circuit-general/composite-topological-response/README.md §'Sources and Gaussian pairs'; code/htk/sourced_locality.py. arbitrary size: yes

**(d)** [drv]+[chk]

**(e)**

- `python3 explore/circuit-general/sourced-locality/verify.py` — PASS: 261 orders, 1905 Gaussian entries, 189 form coefficients, 420 words, 1680 Wick words; 4 negative controls rejected; certificate equal — 2.1 s
- `python3 explore/circuit-general/composite-topological-response/checks.py` — PASS: 50 integrated outputs, 1204 source coefficients, 403 scalar orbits — 83.1 s
- `python3 explore/circuit-general/composite-topological-response/fibre_checks.py` — PASS (exit 0; harmonic, one/two-contact and complete fibre values printed with interval enclosures) — 5.7 s
- `python3 explore/circuit-general/composite-topological-response/network_checks.py` — PASS: six original two-resistance integrals agree in both orders and all six sectors — 9.4 s

**(f)** singular limit epsilon->0 for the composed form only via T3.1; defect vertices (fixed Z_D) not included although line-defects uses the same Schur complement

Conflicts: none

## T5.2 T5 Ohm locality: kernel-level factorization (Kron/Schur, T=0,1)

**(a)** $S\subset I$, $O=I\setminus S$, $\partial S$ ($k$ terminals), $L_r=L_{\partial\partial}-L_{\partial\circ}L_{\circ\circ}^{-1}L_{\circ\partial}$, $E=-L_{\circ\circ}^{-1}L_{\circ\partial}$, $h=E^{\mathsf T}$, $Z=L_r^+$, $\sum_ah_{av}=1$.

Adapted basis: $M=\mathrm{diag}(M_S,M_{\rm out})$, $M_{\rm out}=M_O+D^{\mathsf T}ZD$, $U_\Gamma=U_S\det M_{\rm out}$; $\psi^{{\rm out},i}_r=\sum_{e\in O}C_{re}y^i_e\,dt_e+d^{(r)\mathsf T}(dZ\,j^i+Z\,dh\,\lambda^i_\circ)$.

$T=0$: $\Omega_\Gamma=\varepsilon\,\Omega_S\wedge\pi^*\Omega_{\rm out}$, $\pi:t\mapsto(t_O,Z,h)$, $\varepsilon=\pm1$; $K_\Gamma=\varepsilon\int\rho_S(Z,h;j\to-\partial_{z'},\lambda_\circ)\wedge\Omega_{\rm out}e^{-\sum_{O}y\cdot z}$, $\rho_S=\pi_*(\Omega_Se^{-\sum_Sy\cdot z})$, $\deg\rho_S=n_SH-f_S$.

$T=1$: $\Omega_\Gamma=\varepsilon(U_S\det M_{\rm out})^{-H-\frac12}\langle\prod\psi^\tau(S)\prod\psi^{\tau,{\rm out}}\rangle\wedge\cdots$, $\psi^{\tau,{\rm out}}_r=\cdots+d^{(r)\mathsf T}(dZ\,j^\tau+Z\,dh\,\xi)$, $\xi=L_{\circ\circ}\phi^D\sim N(0,\tfrac12L_{\circ\circ})$ (contact term).

$k=2$: $\delta_S=N_S-1-n_SD\ge0$, $\delta_S+\delta_O=D-1$; $\delta_S=0$: $K_\Gamma=\kappa\int D_S(t_S;\sigma,\lambda_\circ)|_{\sigma\to J-s}e^{\lambda_\circ\cdot X_\circ}K_{\Gamma'}[J\to-\partial_{z'_{e_*}}](\ldots)$, $t'_{e_*}=R_{\rm eff}=U_{S/pq}/U_S$;

$\int_{\mathbb{RP}^{N_S-1}}\frac{P(t)}{U_S^AU_{S/pq}^B}=\frac{\Gamma(A+B)}{\Gamma(A)\Gamma(B)}I_{A+B}(\hat S;\alpha_S,\alpha_*=A)$.

$k=3$: $\det M_{\rm out}\,P_\Delta=U_{O+\triangle}(\rho_{ab}=1/c_{ab})$; degree-$k$ star: $c_{ab}=g_ag_b/G$, image toric $c_{ab}c_{cd}=c_{ac}c_{bd}$, codim $k(k-3)/2$; $K_{K_5}(x,g)=G\,K_{K_4}(x_{ab}+g_ag_b/G)$.

Hypotheses: kappa=0 (T=1 with Dirichlet Gaussian xi); T in {0,1}; bulk vertices

**(b)** proved: derivation general [drv] up to the sign epsilon (not given in closed form); k=2 moment formula (Beta integral) general. checked: form identities (2,0) n=3,4, (3,0) n=3, k=2..4; T=1 (1,1),(2,1) n=2,4, k=2..5; k=2 chart kappa=1; 23 bridge + 18 bubble D=3 n=4 kernels reproduced; k=3 17/17; degree-4 elimination 8 K5-cored graphs

**(c)** explore/circuit-general/locality/REPORT.md §§1.1-1.8, §2, §3, §4. arbitrary size: yes

**(d)** [drv] (derived, not independently checked at large size) + [chk] small cases

**(e)**

- `python3 explore/circuit-general/locality/check_locality.py` — PASS: output identical to recorded check_locality.log — 1.6 s
- `python3 explore/circuit-general/locality/check_locality_T1.py` — PASS: output identical to recorded check_locality_T1.log — 2.1 s
- `python3 explore/circuit-general/locality/check_sourcefree.py` — PASS: identical to check_sourcefree.log (D=0 without internal sources, nonzero with) — 0.5 s

**(f)** sign epsilon/kappa per case; T=1 dressed elements not integrated exactly (§5); k>=4 no product chart; 'core minus length-3 chain' pieces not run; T>=2 not needed (vanishing) but kappa!=0 factorization only in T5.1 form

Conflicts: mode P (outer forms without d^T Z dh lambda_circ) fails for sourced interior and for delta_S>0 — earlier LLC-style statements require source-free interiors (consistent, hypothesis difference)

## T5.3 T5 integrated three-terminal response (H=T=1 prism)

**(a)** Prism, edges $01,02,12,34,35,45,03,14,25$, delete vertex 0 (terminals 1,2,3): $h_a=g_a/G$, Dirichlet term $\lambda_0/G$, contact variance $1/(2G)$;

$\lambda=(1,1,0,-1,0,-1)$: $K=\frac{311}{630}\pi^2-\frac{17}{360}\pi^4$; all 10 source polynomials (bare + 9 first currents) in a 49-dim solution space.

Hypotheses: H=T=1, kappa=0, n=4

**(b)** proved: single graph (computation). checked: 14 fitting sources + independent point (1,2,3,4,5,-15); 162 automorphism rows, ranks 70,126

**(c)** explore/circuit-general/integrated-topological-locality/README.md, DERIVATION.md. arbitrary size: no

**(d)** [chk]

**(e)**

- `python3 explore/circuit-general/integrated-topological-locality/verify.py` — PASS: 14 sources, 140 outputs, rank 49; certificate sha256 9e1206e6... equal to RUN.log — 83.6 s

**(f)** example; no general integrated k=3 rule

Conflicts: none

## T6.1 T6 moves: series chains with sources

**(a)** Path $p\to p'$, $t_j=Rx_j$, $\sum_{j=1}^Lx_j=1$, interior $u_1..u_{L-1}$, $s_j=\pm1$:

$Q_j=\sum_{k<j}\lambda_{u_k}$, $\hat\lambda=\sum_{k=1}^{L-1}\big(\sum_{j>k}x_j\big)\lambda_{u_k}$; $y_j=s_j(Y-\hat\lambda+Q_j)$; $\lambda^{\rm red}_p=\lambda_p+\hat\lambda$, $\lambda^{\rm red}_{p'}=\lambda_{p'}+\sum_k\lambda_{u_k}-\hat\lambda$;

$U_\Gamma(t)=U_{\rm core}(R)$, $\prod_edt_e=\prod_{\rm paths}R^{L-1}dR\,d^{L-1}x$; $\int_{\Delta^{L-1}}\prod_ex_e^{k_e}d^{L-1}x=\frac{\prod_ek_e!}{(\alpha_{\rm path}-1)!}$, $\alpha_{\rm path}=\sum_e(k_e+1)$.

Bare numerator $P=U^{n+2}D$ polynomial of degree $n^2-1$ ($H=2$); word of degree $m$: $q=n+2+m$, degree $n^2-1+nm$.

Hypotheses: any H,T (series map); scalar statements H=2, T=0

**(b)** proved: all sizes. checked: every tight SP graph of the census (test_engine test_sp_all_tight_graphs_T0)

**(c)** papers/I_circuits/sections/networks.tex §networks:chains (eqs. chain-sources, chain-map, chain-measure, chain-factor, scalar-numerator); code/htk/CONVENTIONS.md §5. arbitrary size: yes

**(d)** [drv] (Paper I proof); [chk]

**(e)**

- `python3 code/tests/test_engine.py` — PASS 11/11 (tree independence, exterior algebra, sign rules, extraction sign, catalog counts incl. (2,6), SP tight graphs T=0, plan independence, theta T=1 H=0..5, T=1 four loops, moments, oracle T=1); peak RSS 2571 MB — 156.0 s

**(f)** none for T=0 series; T=1 series factor is part of T6.2

Conflicts: none

## T6.2 T6 moves: chain (series-parallel) move E1 at T=0 and T=1

**(a)** $k$ chains $p\to q$, lengths $a_i$, interior sources $\lambda_{i,k}$: $R_i=\sum_jt_{i,j}$, $x_{i,j}=t_{i,j}/R_i$, $1/t^{\rm red}=\sum_i1/R_i$, $w_i=t^{\rm red}/R_i$, $\sigma_{i,k}=\sum_{j>k}x_{i,j}$, $\hat m_i=\sum_k\sigma_{i,k}\lambda_{i,k}$, $Q_{i,j}=\sum_{k<j}\lambda_{i,k}$;

$\lambda^{\rm red}_p=\lambda_p+\sum_i\hat m_i$, $\lambda^{\rm red}_q=\lambda_q+\sum_{i,k}(1-\sigma_{i,k})\lambda_{i,k}$, $y_{i,j}=w_iy^{\rm red}-\hat m_i+Q_{i,j}$.

Tight move $\iff\sum_ia_i=D(k-1)+1$.

$T=0$: $K_\Gamma(\lambda;0)=\int_{\prod\Delta}g$, $g=\mathrm{or}\cdot\sigma_T^H\epsilon(n,H)\det[\partial y^i_{c_r}/\partial\xi_j]$ (generic, exact); tight plan: $g=\pm\prod_m\det L_m$, $L_m=\big[y^{{\rm red},a}\delta_{ii'}\,\big|\,(w_i-\delta_{ij})Q^a_{j,l}\big]$; $K\in\mathbb Q[\lambda]$.

$T=1$ ($\kappa_I=0$): $\mathcal T_\Gamma[\kappa]=\mathcal T_{\Gamma'}\big[(-\eta_*)^{k-1};\kappa^{\rm red}\big]\wedge\prod_{i=1}^kr_i^{-1/2}dr_2\wedge\cdots\wedge dr_k$, $\eta_*=\sqrt{t^{\rm red}}w_*$, $r_i=t^{\rm red}/R_i$, $U=\frac{\prod_iR_i}{t^{\rm red}}U'$, $P=P'+\sum_iR_i\mathrm{Var}_{x_i}(Q_i)$; $K\in\pi^{n/2+2E}\mathbb Q[\lambda]$ (T3.3).

Hypotheses: series-parallel graph; tight plan for the local formula; T in {0,1}

**(b)** proved: change of variables and generic Jacobian formula: all sizes; local determinant product and T=1 boxed formula: derivation [drv], overall sign fixed numerically per plan. checked: all tight SP graphs (2,1..5),(3,1..3),(4,1..2),(5,1) + D=5 thetas; plan independence; thetas T=1 H=0..5; 1,078/1,078 T=1 chain bundles D<=4 n<=3 with/without kappa (t2_moves); 300/300 noise cases

**(c)** code/htk/CONVENTIONS.md §5; code/htk/spred.py; explore/circuit-general/topological/REPORT.md §2.1; explore/circuit-general/atlas/REPORT.md §1.5; PLAN.md §3.3 E1; papers/II_supercharges/sec2_setup.tex Thm thm:theta-closed. arbitrary size: no

**(d)** [drv]+[chk]

**(e)**

- `python3 code/tests/test_engine.py` — PASS 11/11 (tree independence, exterior algebra, sign rules, extraction sign, catalog counts incl. (2,6), SP tight graphs T=0, plan independence, theta T=1 H=0..5, T=1 four loops, moments, oracle T=1); peak RSS 2571 MB — 156.0 s
- `python3 explore/circuit-general/topological/t2_moves.py` — PASS: chain-move failures 0; star-triangle identities all True — 11.5 s

**(f)** closed rule for the sign s at T=1 (atlas §1.5 [open]); k>=3 and nested merges at T=1 partially; T=1 n=6 SP runs did not finish (ht-d2 §2.7)

Conflicts: none

## T6.3 T6 moves: single/paired/sourced Y-Delta at T=0 and T=1

**(a)** Single ($v$ source-free, $\deg v=3$, nbrs $u,w,x$; $ux,wx\in I$, $uw\notin I$; orders $(vu,vw,vx,ux,wx)\to(uw,ux,wx)$):

$y_{vu}=-y^{\rm red}_{uw}-(1-r_1)y^{\rm red}_{ux}$, $y_{vw}=y^{\rm red}_{uw}-(1-r_2)y^{\rm red}_{wx}$, $y_{vx}=(1-r_1)y^{\rm red}_{ux}+(1-r_2)y^{\rm red}_{wx}$, $y_{ux}=r_1y^{\rm red}_{ux}$, $y_{wx}=r_2y^{\rm red}_{wx}$;

$T=0$, $H=2$: $\mathcal I_\Gamma=\int_{(0,1)^2}dr_1dr_2\int r_1r_2\langle y^{\rm red}_{ux},y^{\rm red}_{wx}\rangle e^{-\sum y\cdot z}\bigwedge(-d^2y^{\rm red})$; htk: $K_\Gamma=(-1)^n\int r_1r_2\langle y_{ux},y_{wx}\rangle(\cdot)$; local weight $r_1^ar_2^b\mapsto\frac1{(a+2)(b+2)}$.

Paired ($v_1,v_2$ source-free, nbrs $u,A,B$; $AB\in I$; $uA,uB\notin I$): density $(r_1-r_2)(1-r_3-r_4)\langle y_{uA},y_{AB}\rangle\langle y_{uB},y_{AB}\rangle$ on $(0,1)^2\times\Delta^2$; $r_1^ar_2^br_3^cr_4^d\mapsto\frac{a-b}{(a+1)(a+2)(b+1)(b+2)}\frac{c!d!}{(c+d+3)!}$; sign $-1$.

Sourced: $\Sigma=t^{\rm red}_{uw}+\frac{t^{\rm red}_{ux}}{1-r_1}+\frac{t^{\rm red}_{wx}}{1-r_2}$, $\lambda^{\rm red}_u=\lambda_u+\frac{t^{\rm red}_{wx}}{(1-r_2)\Sigma}\lambda_v$, $\lambda^{\rm red}_w=\lambda_w+\frac{t^{\rm red}_{ux}}{(1-r_1)\Sigma}\lambda_v$, $\lambda^{\rm red}_x=\lambda_x+\frac{t^{\rm red}_{uw}}{\Sigma}\lambda_v$ (rational transfer; full current-area pullback).

Passive stars: zero source required only at removed centres; retained sources and parent valence arbitrary.

$T=1$: $U_\Gamma=U_{\rm red}\frac{t_{vx}}{r_1r_2}=U_{\rm red}\frac{T_{ux}T_{wx}}{r_1r_2Q}$, $Q=(1-r_1)(1-r_2)T_{uw}+(1-r_2)T_{ux}+(1-r_1)T_{wx}$; $X_v=\bar X_v+\xi$, $\xi\sim N(0,\tfrac1{2G})$, $G=\sum_at_{va}^{-1}$;

$\mathrm{Pf}_\Gamma=\mathbb E\big[\prod\psi^\tau\big]_{\xi=0}+\frac1{2G}\alpha\wedge\beta\wedge\mathbb E\big[\prod_c\psi^\tau_{c'}\big]$; $H=1$, $\lambda_v=0$: $D'|_{\xi^0}=(-1)^{n-1}\Big(\frac{r_1r_2T_{ux}T_{wx}}{Q}\Big)^{1/2}D'_{\rm red}[w_{ux}y_{wx}-y_{ux}w_{wx}]$;

paired: $D'|_{\xi^0}=-(U_\Gamma/U_{\rm red})^{1/2}(r_1-r_2)(1-r_3-r_4)D'_{\rm red}[(w_{uA}y_{AB}-y_{uA}w_{AB})(w_{uB}y_{AB}-y_{uB}w_{AB})]$; $\Gamma^{\rm red}$ tight only at $D=2$.

Hypotheses: T=0: Laman graph, configuration as stated (LLC); T=1: any H, D'=D_Gamma J_aff; sourced T=1: psi shifts by (lambda_v/G)alpha, (lambda_v/G)beta

**(b)** proved: T=0 single/paired/sourced: LLC theorems (all sizes); passive-star extension (sourced-forests §1, all sizes); T=1: [drv] derivation. checked: 138 single + 17 paired sites (fan(2), fan(4), forests n=3,4,5, spiders) incl. LLC T=0 factors and xi^0 identities (test_star); factorization 132/132 points (atlas check_factorization); paired five-loop 10-dim density at 4 points (sourced-forests tests_exact)

**(c)** sources/LLC_main.tex Thm b-01159 (eq-kernel-star-triangle), Thm b-01173 (eq-kernel-two-leaves), Thm thm-sourced-star (App. app-sourced-star); explore/circuit-general/ht-d2/REPORT.md §1; explore/circuit-general/sourced-forests/DERIVATION.md §1; code/htk/star.py. arbitrary size: yes

**(d)** [LLC] T=0; [drv]+[chk] T=1

**(e)**

- `python3 code/tests/test_star.py` — PASS: 138 single (graph, centre) sites, 17 paired sites — 7.8 s
- `python3 explore/circuit-general/sourced-forests/tests_exact.py` — PASS 6/6 — 5.2 s

**(f)** T=1: Q not a Laurent monomial -> no Dirichlet scheme; closed psi formulas for the paired move [open]; exact T=1 non-SP kernels only via cores; sourced star at T=1 integrated only pointwise

Conflicts: LLC I_Gamma vs htk K: I=(-1)^{n(n+1)/2}K gives (-1)^n per single move and -1 per paired move (consistent: ht-d2 §1.6, sourced-forests §1 Signs)

## T6.4 T6 moves: sourced ears

**(a)** Sourced degree-two $v$ between $u,w$, edge $uw$ present; orientations $u\to v,v\to w,u\to w$; retained $T,J$; $0<r,z<1$:

$t_{uv}=rT/z$, $t_{vw}=(1-r)T/z$, $t_{uw}=T/(1-z)$; $\lambda^{\rm red}_u=\lambda_u+(1-r)\lambda_v$, $\lambda^{\rm red}_w=\lambda_w+r\lambda_v$;

$y_{uv}=zJ-(1-r)\lambda_v$, $y_{vw}=zJ+r\lambda_v$, $y_{uw}=(1-z)J$; density factor $(-1)^n\mathrm{sgn}(\pi)(1-z)\langle\lambda_v,J\rangle\,dr\,dz$; $\int_0^1z^a(1-z)^{b+1}dz=\frac{a!(b+1)!}{(a+b+2)!}$.

$k$ ears on one edge, core with $m$ loops, word degree $q$: source moments through degree $m+k+q$, at most $\frac{(m+k+q+1)(m+k+q+2)}2$ evaluations.

Hypotheses: H=2, T=0; arbitrary tight residual core (not necessarily SP)

**(b)** proved: local map and density: all sizes (Paper I); bundle formula: [drv] DERIVATION. checked: physical fixtures at 4,5,6,8,11 loops; sourced 4/5-loop Ward identities; ear certificate

**(c)** papers/I_circuits/sections/networks.tex §networks:differentials (eqs. ear-map, ear-density, ear-beta); explore/circuit-general/forest-general-reduction/DERIVATION.md §§1-5; code/htk/forest_ears.py. arbitrary size: yes

**(d)** [drv]+[chk]

**(e)**

- `python3 explore/circuit-general/forest-general-reduction/certify.py` — PASS: every complete sourced-ear certificate field replays (fixtures through 11 loops) — 87.0 s
- `python3 code/tests/test_forest_ears.py` — PASS 7/7 — 3.7 s

**(f)** T=1 ears not treated; H!=2 not stated

Conflicts: none

## T6.5 T6 moves: product forests, leaf elimination, terminating original-graph reduction

**(a)** Marked product forest: $A,B$, edge $AB$, $\Gamma\setminus\{A,B\}$ = trees, component with $k$ vertices: $k-1$ internal edges, $k+1$ spokes, meets $A$ and $B$.

Root each tree, eliminate descendants first $\Rightarrow$ every removed vertex has $\le3$ retained neighbours (parent, $A$, $B$); terminates at $AB$.

$g^{\rm red}_{uw}=g_{uw}+\frac{g_{vu}g_{vw}}{g_v}$, $\lambda^{\rm red}_u=\lambda_u+\frac{g_{vu}}{g_v}\lambda_v$, $\varphi_v=\frac{\lambda_v}{g_v}+\sum_u\frac{g_{vu}}{g_v}\varphi_u$, $\varphi_A=\lambda^{\rm final}_A/g^{\rm final}_{AB}$; $U_\Gamma=\big(\prod_et_e\big)g^{\rm final}_{AB}\prod_{v}g_v$;

$\frac{\partial y_e}{\partial t_f}=\Big(\frac{B_e\Lambda^{-1}B_f^{\mathsf T}}{t_e}-\delta_{ef}\Big)\frac{y_f}{t_f}$; intermediate networks need not be tight; area form = original form.

Rational series (Thm networks:rational-series): $\frac{P_c}{\tilde U^{\nu_c}}=\sum_k\binom{\nu_c+k-1}{k}\frac{P_c((\tau_\Gamma+1)/2-\tilde U)^k}{((\tau_\Gamma+1)/2)^{\nu_c+k}}$, tail $B_K=\big(\frac{\tau_\Gamma-1}{\tau_\Gamma+1}\big)^{K+1}\sum_cA_c\sum_{j<\nu_c}\binom{K+j}{j}\big(\frac2{\tau_\Gamma+1}\big)^j$.

Hypotheses: H=2, T=0 for the area form; elimination identities hold for any H componentwise; arbitrary balanced sources, all vertices

**(b)** proved: termination, source preservation, reconstruction, pivot formula, derivative formula, rational series: all sizes. checked: 1,135 topologies through six loops, 190,326 response coefficients, 1,721 non-Laman stages (kron_certificate); 61 forests <=4 loops: bare + 1,018 current entries vs original-graph integration; 261 topologies/5,418 entries through five loops

**(c)** papers/I_circuits/sections/networks.tex Prop networks:kron-theorem, eqs. networks:sourced-schur, pivot-U, full-derivative, Prop networks:atlas, Thm networks:rational-series; explore/circuit-general/all-product-forests/DERIVATION.md §§1-6; explore/circuit-general/sourced-forests/DERIVATION.md; papers/I_circuits/sections/effective.tex Thm periods:effective (finite reduction of scalar periods on the original graph, dim <= (N-1)! vol_{N-1}P per residue). arbitrary size: yes

**(d)** [drv] (Paper I proofs) + [chk]

**(e)**

- `python3 explore/circuit-general/all-product-forests/certify_kron.py` — PASS: 1,135 forests (n<=6: 1,3,11,46,200,874), 190,326 source-response coefficients — 12.0 s
- `python3 code/tests/test_forest_kron.py` — PASS 6/6 — 0.5 s
- `python3 code/tests/test_product_forests.py` — PASS 7/7 — 1.0 s
- `cd papers/I_circuits && python3 -B verification/first-level.py | cmp - verification/first-level.json` — PASS: output byte-identical to first-level.json (2,792 residue cases, 300,276 convergent labelled power vectors) — 6.3 s

**(f)** T=1 product forests not reduced by this route (non-SP T=1 forests via cores/MC); finite zeta closure of residual cores not universal; rational series rate K ~ (tau/2)log(1/eta)

Conflicts: none

## T7.1 T7 reach of the moves

**(a)** (a) $D\ge3$: tight composite elimination $\Rightarrow|\partial C|=2$ (two-terminal); $D=2$: $|\partial C|\in\{2,3\}$ (T1.1 (vi)).

(b) generic sources (bivalent vertices sourced): polynomial-reducible (class B: S, P, Y0) $\supsetneq$ SP: $|B\setminus SP|=1$ $(D=3,n=3)$, $11$ $(3,4)$, $1$ $(4,3),(5,3),(6,3)$; $n=3$ member: $K_4$ subdivision $[1,1,1,D-1,D-1,D]$.

(c) every vertex sourced: B $=$ SP in all computed rows.

(d) census ($D$,$n$: graphs / SP / B / not reducible by S,P,Y0,Y1 at generic sources): $(2,3)$ 3/2/3/0; $(2,4)$ 13/5/13/0; $(2,5)$ 70/12/62/0; $(2,6)$ 608/39/426/32 ($K_5$-cored, all non-planar); $(3,3)$ 16/10/11/0; $(3,4)$ 230/66/77/0; $(4,3)$ 42/22/23/0; $(5,3)$ 116/60/61/0; $(6,3)$ 242/111/112/0.

(e) every SP graph in the table reduces by tight chain moves alone (CH=SP); every marked product forest reduces (T6.5); $\Gamma\setminus\mathcal O$ a forest $\Rightarrow$ treewidth $\le2\Rightarrow$ SP.

(f) LLC moves (a),(b) at $D=2$: $3,11,57,412$ ($n=3..6$).

Hypotheses: bulk graphs of T1.1; Y1 (sourced star) gives rational, not polynomial, transfer

**(b)** proved: (a), (e) product forests and cone-over-forest: all sizes. checked: (b),(c),(d),(f): census ranges D=2 n<=6, D=3 n<=4, D=4,5,6 n<=3; closure search = exhaustive search; tight composites D=3 n<=4, D=4 n=3, D=2 n<=5

**(c)** PLAN.md §10 first paragraph; explore/circuit-general/atlas/REPORT.md §§1.2-1.3, §2; PLAN.md §3.2; results/graph_counts.txt; explore/circuit-general/all-product-forests/README.md §'Every topology through six loops'. arbitrary size: no

**(d)** [drv] (a),(e); [chk] census

**(e)**

- `python3 explore/circuit-general/atlas/census.py` — PASS (exit 0, completes): rows D=2 n<=6, D=3 n<=4, D=4,5,6 n<=3 as in T7.1(d) — 17.8 s
- `python3 explore/circuit-general/atlas/check_tight_composites.py 2,4 2,5 3,3 3,4 4,3` — PASS: output identical to recorded check_tight_composites.log; star-only tight states: |dC|=2 at D=3 n=3,4 and D=4 n=3; |dC| in {2,3} at D=2 n=4,5 — 3.1 s
- `python3 code/tests/test_engine.py` — PASS 11/11 (tree independence, exterior algebra, sign rules, extraction sign, catalog counts incl. (2,6), SP tight graphs T=0, plan independence, theta T=1 H=0..5, T=1 four loops, moments, oracle T=1); peak RSS 2571 MB — 156.0 s
- `python3 explore/circuit-general/all-product-forests/certify_kron.py` — PASS: 1,135 forests (n<=6: 1,3,11,46,200,874), 190,326 source-response coefficients — 12.0 s

**(f)** no characterization of B (polynomial reducibility) beyond the census; (c) unproved in general; D>=3 n>=5 and D>=4 n>=4 not enumerated; reach at T=1 (star moves non-polynomial) and with defects not studied

Conflicts: PLAN.md §10 states 'reducible iff SP at generic sources' fails (atlas §2) — the PLAN text already records the failure; atlas 'A' at D>=3 counts chain moves only (two-terminal bridge reductions excluded) vs PLAN §10 'polynomial reducibility' = B

## T8.1 T8 planar duality

**(a)** $I_q(G;\alpha)=\int\prod_et_e^{\alpha_e-1}U_G^{-q}\,\Omega$, $\sum\alpha=n(G)q$; $G$ planar, 2-connected, dual $G^*$, edge bijection $\pi$:

$$I_q(G^*;\alpha)=I_q(G;q-\alpha\circ\pi),\qquad p_\alpha(G^*)=p_\beta(G),\ \beta=q-\alpha,$$

from $U_{G^*}(t)=\Psi_G(t)=\big(\prod_et_e\big)U_G(1/t)$ and $t\to1/t$; series $\leftrightarrow$ parallel, $Y\leftrightarrow\Delta$, $n(G^*)=|V(G)|-1$.

Completed form: $\Pi(\hat G)=\prod_{e\in H}\frac{\Gamma(q-\beta_e)}{\Gamma(\beta_e)}\Pi(\widehat{H^*})$, $H=\hat G-c$, $\beta|_H\in[1,q-1]$.

Hypotheses: convergent weights (both sides are the same integral after t->1/t); planar 2-connected

**(b)** proved: all planar 2-connected graphs, all convergent alpha (change of variables). checked: FT 8,035 pairs (7,036 non-isomorphic), 0 mismatches; d0_planar_duality 56 pairs

**(c)** explore/circuit-general/symmetry/REPORT.md §2 (FT); PLAN.md §10 'Beyond circuit moves'. arbitrary size: yes

**(d)** [drv]; [chk]

**(e)**

- `python3 explore/circuit-general/symmetry/d0_planar_duality.py` — PASS: K4 36 pairs, W4 20 pairs, 0 mismatches — 0.5 s
- `python3 explore/circuit-general/symmetry/check_moves.py` — PASS: 16 (core,q) rows, mismatches {} in all; totals M1 1485, FT 9084, M2 52741, TW 6162, PR 67 — 33.5 s

**(f)** acts on scalar periods only; transfer to sourced kernels with currents via the sourced-forests dual replay only (examples); non-planar graphs: no analogue

Conflicts: none

## T8.2 T8 conformal completion and further period identities

**(a)** $d=2q$, $\beta=q-\alpha$, $\mathrm{Per}_x(G;\beta)=\frac{\Gamma(q)}{\prod_e\Gamma(\beta_e)}I_q(G;q-\beta)$.

Completion: $\beta_{v\infty}=2q-\sum_{e\ni v}\beta_e$ ($\hat\alpha_{v\infty}=(\deg v-1)q-\sum_{e\ni v}\alpha_e$), $\sum_v\beta_{v\infty}=2q$; $\Pi(\hat G):=\mathrm{Per}_x(\hat G-c)$ independent of $c$:

$$\frac{I_q(G;\alpha)}{\prod_{e\in G}\Gamma(q-\alpha_e)}=\frac{I_q(\hat G-c;\hat\alpha)}{\prod_{e\in\hat G-c}\Gamma(q-\hat\alpha_e)}\quad\forall c;$$

convergence $\iff\mathrm{cut}_\beta(W)>2q$ for $2\le|W|\le|V(\hat G)|-2$.

Uniqueness: $\Pi(\hat G)=\prod_i\frac{\Gamma(q-\beta_i)}{\Gamma(\beta_i)}\Pi(\hat G-v+\triangle)$; dual uniqueness; product at 3-vertex cuts $\Pi(\hat G)=\Pi(\hat G_1)\Pi(\hat G_2)$; twist ($w_a=w_b$, $w_c=w_d$); dimension shift $I_{q-1}(G;\alpha)=\sum_{C\ \rm cotree}I_q(G;\alpha+1_C)$; two-point numerator $\omega=-k$.

Hypotheses: convergent weights; integer or half-integer q as stated; conformal invariance in d=2q

**(b)** proved: [drv] position-space derivations, all sizes. checked: completion: K4->K5 q=3..7, W4 q=3..6, W5 q=3,4, prism/K33 q=3..5, 0 mismatches; cut criterion 23,288 decompletions; M1 1,347, M2 51,471, TW 5,992, PR 67, NT 1,941, wheel hub 52,502 pairs

**(c)** explore/circuit-general/symmetry/REPORT.md §§1.1-1.3, §2. arbitrary size: yes

**(d)** [drv]; [chk]

**(e)**

- `python3 explore/circuit-general/symmetry/check_completion.py` — PASS: completion pairs 0 mismatches all rows; cut criterion vs convergence 0 disagreements — 8.9 s
- `python3 explore/circuit-general/symmetry/check_moves.py` — PASS: 16 (core,q) rows, mismatches {} in all; totals M1 1485, FT 9084, M2 52741, TW 6162, PR 67 — 33.5 s

**(f)** extra Z2 of the order-1440 K4 group not realized at fixed q; several negative edges (NT) open; T=1 half-integer q only partially (prism q=7/2, 9/2)

Conflicts: none

