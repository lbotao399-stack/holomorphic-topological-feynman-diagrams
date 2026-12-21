# Problems of the subject

Setting: $\mathbb C^H\times\mathbb R^T$, $D=H+T$; admissible graph $\Gamma$: $(D-1)|I|=D|V|-D-1$, $(D-1)|I_S|\le D|V_S|-D-1$; loop number $n$, $|I|=Dn+1$, $|V|=(D-1)n+2$; kernel $\mathcal K_\Gamma(\lambda;z)$ with vertex sources $\lambda_v$, current words $\prod_ey_e^{m_e}$, topological momenta $\kappa_v$. Status: [open], [partial] (with the proved part), [conj] (a stated conjecture).

## A. Foundations

**A1 (Representation with defect and boundary vertices)** [partial]
$$\mathcal K_\Gamma=\int_{\Delta_\Gamma}e^{-P(t)}\,U(t)^{-H-T/2}\,W_\Gamma(t;\lambda,\kappa,m)\,\iota_E\textstyle\bigwedge_e dt_e,\qquad U=\det(CtC^{\mathsf T}),\quad P=\operatorname{tr}(\kappa^{\mathsf T}\Lambda^{-1}\kappa),$$
$W_\Gamma$: wedge of the real and holomorphic Wick blocks. State and prove the analogue for $V=V_{\rm bulk}\sqcup V_{\rm def}\sqcup V_{\rm bdy}$: grounded Laplacian $L_{II}$ on integrated coordinates, Schur complement $L_{DD}-L_{DI}L_{II}^{-1}L_{ID}$ on fixed coordinates, Dirichlet and Neumann boundary vertices at $x^{\mathbb R}=0$; convergence domain.
Proved: $V=V_{\rm bulk}$, all $\kappa_v$, all finite current words ([bulk Fourier](../explore/circuit-general/bulk-fourier/README.md)); straight-line defect vertices at $T=0$ and crossings at $(H,T)=(1,2)$ ([line defects](../explore/line-defects/README.md)). Open: boundary vertices; general defect curves.
Done 2026-12-14: fixed vertices, pointwise in $t$ ([foundations text](foundations/text/main.pdf) Theorem 4.4, [record](foundations/defects/DEFECT.md)). Done 2026-12-14: boundary vertices with Dirichlet/Neumann images in real directions, parity-projected sources, all fixed sets ([foundations text](foundations/text/main.pdf) Theorem 4.7, [record](foundations/boundary/BOUNDARY.md); 48/48 exact on two routes, 8 quadratures, replayed). Done 2026-12-14 ([foundations text](foundations/text/main.pdf) Proposition 10.9, [record](physics/boundary/BOUNDARY_THEORIES.md)): boundaries in holomorphic directions are outside the HT class: an HT-compatible involution is holomorphic in $z$, fixed set $\mathbb C$ or a point; Schwarz image $(z,u)\mapsto(\bar z,u)$: $d'P\ne0$ mod $dz$, $\langle zz\rangle\ne0$; exact replacement: two real network directions (plain incidence in $\operatorname{Re}z$, signed in $\operatorname{Im}z$), non-HT. Physical boundaries (Definition 10.2–Proposition 10.6): $R(C_m)=2^{-m-1}[\prod(1+\eta_e)-\prod(1-\eta_e)]$; $\kappa^\partial_H=s_H\tfrac\eta2\mathcal S_H/(H!(2\pi i)^H)$, $H=1..5$; 3d $\mathcal N=2$ chiral $\mp\tfrac12$, gauge $\pm h$, level $k-h$ = DGP (47), (51), (72), (75), CDG (11); 116/116 replayed. Open: $\int_{\mathbb R^N_{>0}}\int_{X_b}=\int_{X_b}\int_{\mathbb R^N_{>0}}$ at defects; $T=2$ cutoff limit at fixed vertices; $s_H$ sign for $H\ge2$ against a physical source; per-form-component boundary conditions ((0,3) WZW, RW, DW); plain sources or odd vertices at $\kappa=0$ on the half-line (erf terms).
Done 2026-12-14 ([foundations text](foundations/text/main.pdf) Definition def:mixed, Theorem thm:unified, Corollary cor:T2limit; [record](foundations/unified/UNIFIED.md)): one statement for bulk, fixed and boundary vertices with $\lambda$, $\kappa$, words; Fubini ($\int_K\int|\Xi_\omega|<\infty$); $\lim_{\varepsilon\to0}\mathcal K^{\varepsilon,L}_{\rm mix}=\mathcal K^{\rm mix}$ under (MA); $T=2$ limit $0$; 136/136 exact two-route identities, 17 $(H,T)$ (replayed). Open: $\varepsilon\to0$ with $X_f\ne0$ or $dX_f\ne0$; $L=\infty$ with $\mu\ne0$; general defect curves.

**A2 (Reach theorem)** [done 2026-12-15]
$$\mathcal R_{H,T}(n)=\{\Gamma:\ \Gamma\xrightarrow{\ \mathrm{SP},\ \mathrm{Y\Delta},\ \text{ears},\ \text{forest elimination}\ }\varnothing\}\subset\mathcal G_{H,T}(n):\ \text{characterize for all }n.$$
Data, $D=2$, $n=1,\dots,6$: $|\mathcal G|=1,1,3,13,70,608$; SP $1,1,2,5,12,39$; Y–Δ reducible $1,1,3,11,57,412$ ([counts](../results/graph_counts.txt)); $n=7$: $|\mathcal G|=7222$, SP $136$; $D=3$, $n=5$: $6856$, SP $618$; $D=4$, $n=4$: $1798$, SP $317$ ([atlas](atlas/README.md)). $D\ge3$: every tight composite move is two-terminal (PLAN §10).
Proved 2026-12-15 ([foundations text](foundations/text/main.pdf) Definition 7.16, Lemma 7.17, Theorem 7.18, Corollaries 7.19, 7.20, 7.22, Proposition 7.21, Calculation 7.23; [record](foundations/reach/Y0REACH.md)): reach under S, P, Y0 at every source set $W$ (tree-decomposition form, decision procedure, obstructions $K_5-34$, $K_5^+$, $K_{2,2,2}$, $C_5\times K_2$); census 4,240,776 instances, 0 disagreements, replayed. Open: complete minimal excluded list beyond $|V|\le7$; kernel identities at $T=1$.
Proved 2026-12-14 ([foundations text](foundations/text/main.pdf) Proposition 7.5): $\lambda_v\ne0$ for every $v$ (generic) $\Rightarrow$ reducible by S, P, Y0 $\iff$ series–parallel. Proved earlier: marked product forests reduce; $D\ge3$ tight composite eliminations are two-terminal. Open: characterization of S, P, Y0-reducibility at sources on bivalent vertices only ($|B\setminus SP|=1,11,1,1,1$ at $(D,n)=(3,3),(3,4),(4,3),(5,3),(6,3)$; $32$ irreducible $K_5$-cored graphs at $(2,6)$).
Proved 2026-12-14 ([foundations text](foundations/text/main.pdf) Lemma 7.10, Theorem 7.11, Theorem 7.13, Corollary 7.14, Proposition 7.15; [record](foundations/reach/REACH.md)): S/P terminating and locally confluent, unique $\mathrm{nf}(G)\in\{B_2\}\cup\{\text{simple},\ \delta\ge3\}$; $G\to^*\mathcal C\iff\mathrm{nf}(G)\in\mathcal C$ ($\mathcal C$ closed under S, P); $\mathrm{nf}=B_2\iff K_4\not\preceq G$; $I_{q'}(\Gamma;\alpha)=\beta_\Gamma(\alpha)I_{q'}(\mathrm{nf};\alpha_C)$; Y0 not confluent ($\Theta_{3,2,2}$, D2n5-11), confluent with every vertex sourced; 17,236 atlas graphs × 6 orders, replayed. Open: Y0-reducibility at generic sources; kernel-level move identities at $T=1$ with P steps.
2026-12-14: independent re-derivation v10 (own code): normal form 18,614/18,614, reach 6,000/6,000 and 17,236/17,236, cost 17,236/17,236 ([INDEPENDENT](verification/INDEPENDENT.md)); text corrections D1–D5 (census row $(2,5)$, P moves in the Y0 examples, $\alpha_C\in\tfrac12\mathbb Z$ at $T=1$ with bound $\binom{q'h_C+m_C/2-1}{|E_C|-1}$). Open: Y0 reach at generic sources.

**A3 (Stable level through five loops)** [conj] (Paper I, Conjecture periods:level-four)
$$h_G\le5,\ \delta(G)\ge3,\ G\ \text{2-connected}:\qquad \mathcal P_q(G)=\mathcal P_4(G)\quad(q\ge4).$$
Proved: $K_4,W_4,W_5$, prism, $K_{3,3}$, $K_5-e$, $K_4\oplus_2K_4$, $V_7^{(1)}$, $V_8^{(0)}$. Observed: $Z_5$, $K_{3,3}+e$ ($q\le5$); $V_7^{(0,2,3)}$, $V_8^{(1\ldots4)}$ ($q\le4$).

**A4 (Weight bound)** [conj] (Paper I, Conjecture periods:weight-bound)
$$\mathcal P_\infty(G)\subset\operatorname{span}_{\mathbb Q}\{\text{MZV of weight}\le\min(2h_G-3,\,2|V_G|-5)\}.$$

**A5 (Period ring of a loop order)** [proved by finite generators]
$$\mathcal P_{H,T}(n):=\operatorname{span}_{\mathbb Q}\{\mathcal K_\Gamma(\lambda;0):\ \Gamma\in\mathcal G_{H,T}(n),\ \lambda\in\mathbb Q^{V\times H},\ m\in\mathbb Z_{\ge0}^I\}:\ \text{determine for all }(H,T,n).$$
The [finite generating list](foundations/periods/ALL_ORDERS.md) gives equality of spans using $G$-functions with rational coefficients, a bound on geometric weight and computable tails. The construction retains only actual kernel coefficients at exceptional orders of the displacement equation. It does not settle A4 or A11. [Replay](foundations/periods/check_g.log).

Earlier special cases ([first irrational period](../explore/ht-families/README.md#first-irrational-bare-period)):
- $\mathcal P_{1,0}(n)=\mathbb Q$.
- $\mathcal P_{H,T}(n)=0$ for $T\ge2$, $n\ge1$, and for $T=1$, $n$ odd ([proof](../explore/circuit-general/period-theorem-audit/README.md)).
- $(2,0)$: bare kernels rational for $n\le3$, irrational from $n=4$ ($K_{3,3}$: $-\tfrac{789}{640}+\tfrac{59}{80}\zeta_3$); with one current, irrational from $n=3$ ($\tfrac{17}{9450}-\tfrac{\zeta_3}{700}$).
- $(H\ge3,0)$: irrational from $n=3$ ($\tfrac{39-32\zeta_3}{67200}$); $\mathcal P_{H,0}(3)$ generates $\mathbb Q(\zeta_3)$.
- $H\ge2$, $n\ge4$: the generated field contains $\mathbb Q(\zeta_3,\zeta_5)$.
- $T=1$: $W_n$ at half-integer $q$: $\pi^{n/2}\operatorname{span}_{\mathbb Q}\{1,\pi^2,\dots,\pi^{n-2}\}$; prism and $K_{3,3}$: $\mathbb Q\pi^2+\mathbb Q\pi^4$.
Proved 2026-12-14 for every series–parallel $G$ and every loop order ([foundations text](foundations/text/main.pdf) Theorem 8.6): $\dim_{\mathbb Q}\mathcal P_q(G)\le1$, $\mathcal P_q(G)\subseteq\mathbb Q$ or $\mathbb Q\pi^{k(G)}$; $k(C_3\Vert C_3)=4=h$, $k(\Theta)=1=h/2$. Done 2026-12-14: kernels of every SP graph at $T\le1$, all $n$, all current words (Corollary 8.8; atlas 897/897); value field of every kernel with $n\le3$ (Corollary 8.9; atlas 1,026/1,026). Open: $n=4$ non-SP cores at $T=1$ (prism, $K_{3,3}$: $\mathbb Q\pi^2+\mathbb Q\pi^4$ at the period level only); exact zero pattern of SP kernels at $T=1$ ($D=2$, $n=4$, $k=4$: 0/1 nonzero; $D=3$, $n=4$, $k=4$: 9/9 nonzero).
Done 2026-12-14 ([foundations text](foundations/text/main.pdf) Axiom 8.16 (Brown 0804.1660 Thms 30, 31), Lemmas 8.17–8.19, Theorem 8.20, Calculation 8.21; [RING](foundations/periods/RING.md)): $T=0$, $n\le5$: $R^{\rm F}_{H,0,n}\subseteq\mathcal Z_{\le w(H,n)}$, $w=\max(0,\min(2n-2,(H-1)n+2)+n-3)$, over kernels with $\mathrm{nf}\notin\mathsf U=\{K_{3,3},K_{3,3}+e,C_{5,8},\dots,C_{5,11},Q_3,V_8\}$; $n\le3$ all kernels; Fubini certificates of 10 cores verified along stored orders (lead replay 11/11); atlas 28,072/28,072 in scope. Open: $\mathsf U$ (no numbered theorem for compatibility-graph sets; F1 search exceeds 2800 MB), $n\ge6$ ($K_{3,4}$ is nf for every $H\ge2$), $T=1$ ($U^{-q'}$, $q'\in\tfrac12+\mathbb Z$).

**A6 (Cost bound)** [proved for fixed core and for fixed loop number with bounded word length]
A bound $\mathrm{cost}(\Gamma,\varepsilon)\le\mathrm{poly}(|V|,\log\varepsilon^{-1})$ for the certified rational series of a fixed core (Paper I §6.2: sufficient order exists, no practical bound).
Done 2026-12-14 for SP graphs ([foundations text](foundations/text/main.pdf) Proposition 8.10): $I_q(G;\alpha)$ = bigon $\times\prod_{j\le N-2}B(x_j,y_j)$, $\#\{\alpha\}\le\binom{nq'-1}{N-1}$. Open: non-SP cores; a bound polynomial in $|V|$ for the kernel at fixed $n$.
Done 2026-12-14 (Proposition 7.24): #moves $=|E|-|E_C|\le2|V|-5$ ($D\ge2$), nf in $O(|V|+|E|)$, $\le2|V|-5$ Beta factors per exponent vector; open: number of exponent vectors polynomial in $|V|$.
Done 2026-12-14 ([foundations text](foundations/text/main.pdf) Proposition prop:nspcost, [COST](fast/COST.md)): non-SP exact routes, $T\le1$: $\deg\mathfrak p=\mathfrak d=n^2-1-\tfrac{nT}2+n(|m|-k_U)$, $\sum_{e\in S}a_e\le b\,r^*(S)-\operatorname{cc}^*(S)$, $\#\alpha\le|\mathfrak B|\le b^{3n-3}$ ($H$-independent), monomials $\le\binom{\mathfrak d+N-1}{N-1}$; measured 1138/1138 within bounds, edge bound attained 465/465 (replayed). Open: coefficient height after division by $U^{k_U}$; $U\mid\mathfrak f$ at $T=1$; determinant counts at $T=1$, $n\ge6$.

2026-12-19 — [Fixed-core bit cost](foundations/periods/ALL_ORDERS.md) and [signed kernel cost](foundations/periods/cost.md) with source bit length included. The first Kirchhoff factor at $T=1$ always cancels. Unbounded words with variable dimension already encode the zero-one permanent at one loop. [Reconstruction](foundations/periods/permanent.log).

**A7 (Topological contacts at $T=1$)** [open]
Extend the purely holomorphic scalar period theorem to the contact distributions of a general $T=1$ theory (5d Chern–Simons): $\mathcal K^{\rm phys}_\Gamma=\mathcal K_\Gamma+\sum_{\text{contacts}}\delta$-terms; their period span.

**A8 (Zero kernels at $T=1$)** [partial: $\Leftarrow$ all $H$, $\kappa$; $\Rightarrow$ atlas]
Classify $\{(\Gamma,\lambda):\Omega_\Gamma[\lambda]\equiv0\}$ at $T=1$, $\kappa=0$, $n$ even.
- Proved 2026-12-14 ([foundations text](foundations/text/main.pdf) Theorem 5.5): one holomorphic component a dipole across an edge, $\lambda^1_{e(0)}=-\lambda^1_{e(1)}$, $\lambda^1_v=0$ otherwise, $\lambda^{i\ge2}$ arbitrary $\Rightarrow\Omega_\Gamma=0$, every $H\ge1$; key identity $\operatorname{Pf}(-\tfrac12dMM^{-1}dM)\wedge\bigwedge_{r\ne c}(dMM^{-1}e_c)_r=0$. Replay: [edge_dipole.py](foundations/checks/edge_dipole.py), [pfaffian_column.py](foundations/checks/pfaffian_column.py).
- [conj] $H=1$, dipole on $(p,q)$: $\Omega_\Gamma\equiv0\iff\exists S\subsetneq\Gamma$, $p,q\in V_S$, $|I_S|=2|V_S|-3$. Evidence $n=4$: $52/52$ zeros, $26/26$ nonzeros ([dipole_tight_subgraph.py](foundations/checks/dipole_tight_subgraph.py)); $n=2$: $1/1$ nonzero. Proved for $S$ an edge and for $p,q$ joined by a series chain (columns $C_{\cdot e}$ equal along the chain, same proof).
- Proved 2026-12-14 ([foundations text](foundations/text/main.pdf) Theorem 9.15, Corollary 9.16, Theorem 9.17, Corollary 9.18, Proposition 9.19; [record](foundations/dipole/A8.md)): $S\subset I$ connected-or-not, $\ell(S)<n$, $D\ell(S)\ge|S|-1$, two of $(\kappa,\lambda^1,\ldots,\lambda^H)$ $S$-internal ($\operatorname{supp}\subset V(S)$, zero sum per component) $\Rightarrow\Omega^\kappa_\Gamma\equiv0$; $\lambda^1=B^{\mathsf T}j$, $\operatorname{supp}j\subset Q$ series class, $\kappa=0$, $n$ even $\Rightarrow\Omega_\Gamma\equiv0$; conjecture above: $\Leftarrow$ proved (Corollary 9.16(a)), $\Rightarrow$ exact on the atlas at $D=2$, $n\le4$ (27 free pairs nonzero). $D\ge3$: rigid-only criterion false (14 series, non-rigid zero pairs: D3n2-2, D4n2-1, D4n2-2); atlas law $\Omega\equiv0\iff W$ rigid or series, 1607 supports, no exception. Replay: [check_A8.py](foundations/dipole/check_A8.py).
- Open: $\Rightarrow$ for all admissible $\Gamma$ (A8$'$: $\Omega\equiv0\iff W$ rigid or series); Theorem 9.17 at $\kappa\ne0$; non-generic $\lambda^1$ on $W$.
2026-12-14: single vanishing statement (Z0)–(Z5) with fixed vertices, words, $\kappa$ ([foundations text](foundations/text/main.pdf) Theorem thm:unifvanish; atlas 662/662 declared zeros exact; replayed); (Z2), (Z3), (Z5) fail at boundary directions (Proposition prop:bdryclass). [obs] two atlas zeros outside every hypothesis, X01922 and X00315 at $(3,0)$: $\Omega\equiv0$, two degree-2 vertices with common neighbours, sources of rank 1 on them.

**A9 (Sign rules)** [open]
Closed rule for the sign $\varepsilon$ in $\Omega_\Gamma=\varepsilon\,\Omega_S\wedge\pi^*\Omega_{\rm out}$ (Kron factorization, $T=0,1$) and for the $T=1$ chain-move sign $s$; at present both are fixed per case ([locality](../explore/circuit-general/locality/REPORT.md); atlas REPORT §1.5).

**A10 (Star–triangle at $T=1$)** [open]
$U_\Gamma=U_{\rm red}\,T_{ux}T_{wx}/(r_1r_2Q)$, $Q=(1-r_1)(1-r_2)T_{uw}+(1-r_2)T_{ux}+(1-r_1)T_{wx}$ is not a Laurent monomial: no Dirichlet scheme; closed $\psi$ formulas for the paired move ([ht-d2](../explore/circuit-general/ht-d2/REPORT.md) §1).

**A11 (Independence and effectivity of spans)** [open]
Every span in [foundations text](foundations/text/main.pdf) §8 is an upper bound: $\dim_\mathbb Q R_{H,T,n}$ needs independence of $1,\zeta(3),\zeta(5),\dots$ (open in number theory) or a motivic statement; effective $q_*$ in $\mathcal P_q(G)=\mathcal P_\infty(G)$, $q\ge q_*$.

**A12 (Half-integer cores beyond $W_n$, prism, $K_{3,3}$)** [open]
$\mathcal P_q(K_5)$, $\mathcal P_q(K_5-e)$ at $q\in\tfrac12+\mathbb Z$; $R_{H,1,6}\subseteq\pi^3(\mathbb Q+\mathbb Q\pi^2)$ (checked only on subdivided $K_{3,4}$ at $H=1$).

## B. Structure

**B1 (Uniform quantization)** [resolved for local jets, with a counterexample to the class criterion]
For every $(H,T)$ and polynomial local interaction $\mathcal I$ with $\{\mathcal I,\mathcal I\}=0$: construct $\mathbf Q=\sum_{n\ge0}\hbar^nQ_n$, $A\star B=AB+\sum_{n\ge1}\hbar^n\mathsf P_n(A,B)$ by the same graph sums, and prove
$$\mathbf Q^2=0\iff[\mathcal O_{\rm anom}]=0,\qquad\mathbf Q(A\star B)=(\mathbf QA)\star B+(-1)^{|A|}A\star\mathbf QB .$$
Proved theory by theory: 4d (LLC), $\mathbb C^{3|2}$ at every order, 3d, 5d, 8d, 10d to stated orders (Paper II).
Proved 2026-12-14 ([foundations text](foundations/text/main.pdf) Lemma 9.11, Theorem 9.12, Corollary 9.13): superspace BV theory (even action, odd pairing) $\Rightarrow$ (P1), (P2); QME $\Rightarrow\mathbf Q^2=0$ for every $(H,T)$ at $\kappa=0$; $\mathcal O_n=0$ for $T\ge2$, $n\ge1$ and $T=1$, $n$ odd; $T=0$, $n=1$: polygon $C_{H+1}$, $\omega_1=\Delta\mathcal S_H/(2\pi\mathrm i)^H$. Open: $\mathbf Q^2=0\Rightarrow[\mathcal O_{\rm anom}]=0$; Leibniz for $\star$; $\kappa\ne0$; anomalies at $T=0$, $n\ge2$ and $T=1$, $n$ even.
Done 2026-12-14 ([foundations text](foundations/text/main.pdf) Proposition prop:G2, Theorem thm:theta, Lemma lem:weight, Theorem thm:omega2, Corollary cor:anomall; [record](foundations/anomaly2/ANOMALY2.md)): $\mathcal G_{H,0}(2)=\{\Theta_{\ell_1\ell_2\ell_3}:\ell_k\le H,\ \sum\ell=2H+1\}$; closed theta kernels; $\omega_2$ for all $H$, $\omega_2=0$ at $H=2$; weight class: $\mathcal O_{\rm anom}=\mathcal O_0+\mathcal O_1$ for every $(H,T)$; $H=3$ cubic: $\omega_{2k}=0$ (reductive); replayed. Open: $T=0$, $n\ge3$ outside the weight class; $T=1$, even $n$; $\kappa\ne0$.
Done 2026-12-14 ($T=1$; text Proposition 9.21, Theorem 9.22, Theorem 9.23): $\mathcal G_{H,1}(2)=\mathcal G_{H+1,0}(2)$; $\mathcal K_\Theta=\pm\tfrac12\prod\Gamma(\bar\ell_k+\tfrac12)/(\Gamma(H+\tfrac32)\prod(\ell_k-1)!)\operatorname{Sp}$; $\omega_2=0$ at $H=1$ (Lie algebra) and on the weight class; $H=2$ (5d CS): $\omega_2\propto o_2$, $[\omega_2]\ne0$ for simple $\mathfrak g\not\cong\mathfrak{sl}_2$ (Paper II); replayed. Open: $N^{(1)}_2$ from the text, $\kappa\ne0$, $T=1$ $n=4$.

Proved 2026-12-19 for ordinary cubic Chern–Simons theory at $T=1$, every positive even $H$, zero topological momentum ([ordered roots](physics/d8/roots/cartan.md), [replay](physics/d8/roots/replay.log)). The Cartan restriction of the normalized two-loop sum is the weighted root-string determinant divided by twelve. It detects a nonzero bare anomaly on every simple factor of rank at least two. This settles OP-052 of the unified paper.

Proved 2026-12-19 ([heat normalization](foundations/bv/heat/README.md), [face replay](foundations/bv/heat/heat.log)). At $T=1$, even $n$, the ordered physical heat integral is $(-1)^{(n/2)\binom H2}(2^{H+1}\pi^{H+1/2})^{-n}\mathcal K_\Gamma$. This fixes the sign in OP-043. For $\mathfrak{gl}_{N\ge3}$ the [two-trace family](foundations/bv/heat/unitary.md) solves the local order-two equation precisely at $H=2,4$ among positive even $H$. At $H=6$ the residual coefficient of the product of three squared minors is $360$.

Proved 2026-12-19 ([arbitrary trace products](foundations/bv/heat/multitrace.md), [replay](foundations/bv/heat/multitrace.log)). For $H>0$ even, $T=1$ and $N\ge3H/2$, the invariant transgression on $\mathfrak{gl}_N$ solves the order-two equation exactly in dimensions five and nine for a suitable polynomial. At $H=6$ it works exactly for $N\le4$, with two real families up to signs at four. At $H=6$ complex semisimple algebras allow translation-invariant corrections through order two exactly for sums of $\mathfrak{sl}_2$ and $\mathfrak{sl}_3$. The three-colour solution works for every even positive $H$.

Proved 2026-12-19 ([identity](foundations/bv/marked/README.md), [coefficient tests](foundations/bv/marked/anomalies.md), [replay](foundations/bv/marked/tqm.log)). For the full algebra of holomorphic jet operators with nondegenerate pairing, $\mathbf Q^2=0$ iff the fixed-action curvature vanishes modulo total derivatives and field-independent densities. Replacing it by its obstruction class fails even on the worldline. For $\mathcal I=q^2(\xi_1\xi_2\xi_3+c)$, the anomaly is $-\hbar^2 Q_0(bq^2/8)$ but $\mathbf Q^2p=-\hbar^2q^3/2$. The class instead detects existence of a correction at the current order. Individual cohomology computations in other theories remain separate.

**B2 (Invariant content of $Q_n$)** [partial]
Individual $Q_n$ depend on the scheme. Identify the scheme-invariant data, e.g. the differentials $d_r$ of the spectral sequence of $(\mathbf Q,\hbar)$, and prove their independence of the regulator.

Proved 2026-12-19 ([regulator and transport](foundations/bv/marked/cutoffs.md)). Independent positive heat intervals and their bounded normalized averages give the same local operators at every fixed topological momentum. BV paths generated in positive filtration degree identify all spectral sequence differentials and the cohomology product. Equivalence to a regulator outside this class requires its own comparison.

**B3 (Uniqueness with weighted counterterms)** [open] (Paper II)
Uniqueness in the all-order theorem for counterterms with components of weight $w\ne0$, $\delta(w)=0$; periods of $i_w$ for $w\ge5$, including the complete sixth-order counterterm.

**B4 (Small rank and non-simple algebras)** [open] (Paper II)
Intrinsic local cohomology of $\mathfrak{sl}_N$, $N\le4$; $\mathfrak{gl}_N$, $N=3,4$, with non-invariant $I_2$; $\mathfrak g\oplus\mathbb C\mathbf 1$ beyond order $\hbar^2$; semisimple algebras with non-split forms.

**B5 (Five-dimensional Chern–Simons at order six)** [partial]
Of 23 coordinates of the sixth-order bare plus decorated sum, 20 are determined; remaining: three rank coefficients ([order six](../explore/five-d-cs-costello/order-six/README.md)).

**B6 (Three-dimensional induced level)** [open] (Paper II)
Matter representations for which one classical level $k_{\rm eff}$ reproduces the quantum dimensions at zero bare level in every spin; the discrepancy series beyond spin eleven.
Counterexample to $k_{\rm eff}=\tfrac12\sum\operatorname{tr}XY$: $U(1)$, charges $(1,-1)$, $J=\tfrac72$: $E_\infty(k=0)=3x+5x^2+2x^3\ne H(Q_0(k_{\rm eff}))=2x+3x^2+x^3$ ([bench](physics/BENCHMARKS.md), row ind3d).

**B7 (Star product and Leibniz rule beyond $(2,0)$)** [resolved for the local marked product]
$A\star B=\sum_n\frac{\hbar^n}{n!}\{\mathcal I^n,A,B\}$ and $\mathbf Q(A\star B)=(\mathbf QA)\star B\pm A\star\mathbf QB$ are derived on $\mathbb C^2$ and checked as Moyal at $(0,1)$ for $N\le6$; no statement at $(3,0)$, $(4,0)$, $(1,1)$, $(2,1)$.

Proved 2026-12-19 ([marked product](foundations/bv/marked/product.md), [actual interactions](foundations/bv/marked/chain.log), [four-channel replay](foundations/bv/marked/marked.log)). The arity is $(D-1)n$ interaction entries. Leibniz holds at every order on reduced solutions. One mark gives the graded symmetric Moyal product at $(0,1)$, and the [ordered product](foundations/bv/marked/tqm.md) additionally uses the ordinary bracket.

2026-12-20 — [Several marks](foundations/bv/marked/common.md) give associativity and graded commutativity on cohomology for $D\ge2$. The commutator of left multiplications is explicitly null-homotopic for cocycles. [Six signed channels](foundations/bv/marked/verify_common.log).

**B8 (Quadratic identities at $T\ge1$)** [resolved for bulk heat graphs]
$$\sum_{A\in\mathcal A(G)}\varepsilon_A^{D+1}\pi_V^D(\chi_A\chi_{G/A})^D(-1)^{\binom H2\ell(A)(n-\ell(A))}\mathcal K_{G/A}[\mathcal K_A]=0 .$$
Proved 2026-12-14 at $T\in\{0,1\}$, all $H$ ([foundations text](foundations/text/main.pdf) Lemma 9.4 (over-saturated pieces vanish, $D\ell(S')\ge|S'|$), Theorem 9.6, Corollary 9.7, [record](foundations/bv/BV.md), [lemma](foundations/bv/V_T1.md); 474/474 and 1826/1826 exact, replayed). Open: $T\ge2$; finite cutoff $L$ (faces $t_e=L$); operator-level check of the Wick step of Corollary 9.5.

Proved 2026-12-19 ([local proof](foundations/bv/marked/README.md), [finite-box identity](foundations/bv/marked/cutoffs.md), [replay](foundations/bv/marked/cutoffs.log)). At $T\ge2$ positive-loop compositions vanish locally. At finite upper scale and nonzero momentum the surviving cluster is local and the outer graph is on $\max t=L$. Their signed sum is the integral of the exterior derivative of the composite form. The two-edge tree has remainder $e^{-vL}-e^{-uL}$ for squared currents $u,v$.

**B9 (Non-Laman graphs)** [partial]
$\delta(\Gamma)=D|V|-D-1-(D-1)|I|$. Checked 2026-12-15 ([record](foundations/nonlaman/NONLAMAN.md), replayed identically): $\deg A_\Gamma=D(k-1)-1-\delta$ on $\mathrm{Conf}_k/\mathrm{transl}$, $\deg\Omega_\Gamma=|I|-1-\delta$ (3184 + 308 cases, 0 violations); $(0,1)$, $k=3$, $\delta=1$: $\sum_\Gamma A_\Gamma=f\star g\star h$ through $\hbar^6$, bulk $\Omega_\Gamma\equiv0$ ($N$ odd); $(1,1)$, $k=2$: $\delta=0$: $\int_{S^2}dz\,e^{\lambda_az}A_\Gamma=-2i\pi^{3/2}K^{\rm pos}_\Gamma$; $\delta=1$: $dA_\Gamma=\sum_{\rm faces}\pm A_{\Gamma_1}A_{\Gamma_2}$ (homotopy relation); no codim-1 chain of the bulk $\Omega_\Gamma$ reproduces codim-1 position data ($\Omega_\Gamma\equiv0$ with $A_\Gamma\ne0$; $\lambda$-degree $n$ vs $n+1$; $H_{N-2}(\Delta,\partial\Delta)=0$); position data $=$ top-degree Schwinger integrals with a fixed vertex: pole jump (vertex on the topological line, proved), equator (vertex on $u=0$, one instance), $S^2$ average $=\int\Omega_{\Gamma+e}$ (3/3). Open: equator rule; face signs; $|V|=5$, $n=2$; $(2,0)$, $\delta=1$.

## C. Physics

**C1 (Normalized punctured bulk supercharge)** [open] (Paper III)
$$\sum_{a+b=n}Q_{{\rm bulk},a}\mathcal I_b=\sum_{a+b=n}\mathcal I_bQ_a\ (n\ge0),\qquad Q_1\operatorname{Tr}(\gamma^1\beta_1)=\frac{g^2N}{64\pi^2}\operatorname{Tr}\big((\partial_{+\dot a}c)(\partial_+{}^{\dot a}c)\big).$$

**C2 (Giant gravitons)** [open] (Paper III)
Survival of the negative modules at arbitrary matrix size against the $(k+1)$-giant-graviton index; level-36 lift at $k=3$ and $k=1$; the term $J_AF^A$ from a bulk brane action.

**C3 (Genus-one Ward coefficient)** [proved for the boundary differential] (Paper III)

2026-12-19 — $[Q_1\mathcal O_n]\ne0$ for every $n\ge1$, $2J_L(\mathcal O_n)=5+4n$. [Proof and replay](physics/bps/tower/). At length $Y=7+2n$ and $0\le3Y-\deg_\theta\le9$, the rank on derivative-free classical cohomology in all flavours is $0/8$ at zero, $8/20$ at one and $20/20$ thereafter. [Exact coefficient](physics/bps/tower/ward.md), [flavour multiplicities](physics/bps/tower/band.md). The independent bulk calculation in C1 is open.

2026-12-19 — [All derivative-free lengths](physics/bps/tower/spectrum.md). Even lengths are the Cartan graviton algebra. At length $7+2n$ the classical dimension is $8\binom{n+3}{3}$ with $8\binom{n+2}{2}$ independent all-order completions from the threshold multiplet. [Triple overlap and Cartan injection](physics/bps/tower/chart.md), [index and ranks](physics/bps/tower/spectrum.log). [First-order rank for arbitrary dressing](physics/bps/tower/dressing.md) is $0,8,32$ at $n=0,1,\ge2$, respectively. [Rational primitive](physics/bps/tower/primitive.tsv), [coefficient test](physics/bps/tower/dressing.log). The first test leaves $m\ge1$, $r\ge2$.

2026-12-20 — [Two-loop lifting](physics/bps/tower/second.md) in undeformed $\mathcal N=4$ at every $m\ge1$ with $r=2$. The level-52 example is $d_2:(8,8,10;0,0)_{13}\to(6,6,8;2,2)_{12}$. At length 13 exactly $160-32-48=80$ derivative-free leading classes survive. [Dual certificate](physics/bps/tower/second.tsv), [replay](physics/bps/tower/second.log). Open for $m\ge1$ and $r\ge3$ is survival of $\big((w_2)^3\big)^r O_m$ beyond $d_1$.

**C4 (Eleven dimensions)** [solved in the stated heat convention] (Paper III)
Nonlinear further-twisted local primitive of the two-loop density; does the mixed bracket cancel the class $-\tfrac{63g}{256\pi^{10}}$?

2026-12-19 — For the consistent two-loop sum at fixed $g\ne0$ the [nonlinear local primitive](../explore/sugra-11d-qme/further-twist/) exists on $F_{12}\ne0$, including the density field. The [formal construction](../explore/sugra-11d-qme/further-twist/recursion.md) starts in order ten with a forced $63g/(256t\pi^{10})$ on the converted cycle for background $t\,dz_1\wedge dz_2$. [Exact check](../explore/sugra-11d-qme/further-twist/pairing.log). The [overlap calculation](../explore/sugra-11d-qme/further-twist/puncture.md) rules out ordinary gluing even modulo divergences. Gluing up to $Q_g$ boundaries needs a nonzero tenfold residue. Its order in the constant field strengths is at most two, and the coupling powers on a chart can be bounded by $-2$ and $5$. Open are regularity at $g=0$ and the full mixed bracket comparison before the further twist.

2026-12-20 — OP-053, OP-054 and OP-055. The [two bracket ranks](../explore/sugra-11d-qme/curvature-coupling/third-order/uniqueness/brackets/) give $\dim H^{15}(E(5|10))_{15}=1055-355-699=1$. The conserving cycle has zero kernel on the translation-relative integrated cohomology. The [full local comparison](../explore/sugra-11d-qme/curvature-coupling/third-order/comparison.md) gives a primitive for the two-loop graph plus mixed bracket precisely at $\lambda^3=g\hbar^2/(14\,155\,776\pi^{10})$ on the indicated branch. The primitive extends through arbitrary density multiplicity with no negative coupling powers. Regularity in $g$ of the further-twisted **bare** primitive remains a separate question.

2026-12-20 — The [all-order solution after further twisting](../explore/sugra-11d-qme/further-twist/orders.md) allows independent $\hbar^2$ and $\lambda$ on $F_{12}\ne0$ at fixed $g\ne0$. [Local rigidity](../explore/sugra-11d-qme/further-twist/rigidity.md) and [absolute planar ranks](../explore/sugra-11d-qme/further-twist/orders.log) give equivalence in the stated degrees. The higher orders at the origin are separate.

2026-12-20 — The [compatible equation](../explore/sugra-11d-qme/further-twist/coherence/) holds to all orders on the puncture at fixed $g\ne0$. The [first curvature class](../explore/sugra-11d-qme/further-twist/coherence/low.md) becomes exact on admitting scalar potentials. The [fifth-order difference](../explore/sugra-11d-qme/further-twist/coherence/potentials.md) at $\lambda^5,\lambda^2\hbar^2$ survives in the potential complex. It needs the tenfold intersection. [Planar cochain](../explore/sugra-11d-qme/further-twist/coherence/planar.md), [relative ranks](../explore/sugra-11d-qme/further-twist/coherence/verify/check_relative.log) and [central extension](../explore/sugra-11d-qme/further-twist/coherence/verify/check_central.log).

2026-12-20 — [Regularity at zero cubic coupling](../explore/sugra-11d-qme/further-twist/coupling/). The [incoming](../explore/sugra-11d-qme/further-twist/coupling/into5.log) and [outgoing](../explore/sugra-11d-qme/further-twist/coupling/into6.log) ranks exhaust $20144+4622=24766$. With all overlaps the bare two-loop primitive has powers zero through five in $g$. The reduced defect $[\mathcal O_g/g]$ has annihilator $(g)$, even in potentials.

2026-12-20 — The [local equation in potentials](../explore/sugra-11d-qme/further-twist/coherence/quantum.md) at fixed $g\ne0$ on the puncture admits one [scalar choice](../explore/sugra-11d-qme/further-twist/coherence/scalar.md) at each of $\lambda^3,\hbar^2,\lambda^5,\lambda^2\hbar^2$ in the indicated coordinates. A quantum extension of the volume observable fixes the first two and permits the last two. [Integer seven-cycle](../explore/sugra-11d-qme/further-twist/coherence/verify/area7.log) and [two-prime ranks](../explore/sugra-11d-qme/further-twist/coherence/verify/check_positive.log).

2026-12-20 — In [unrestricted potentials](../explore/sugra-11d-qme/further-twist/coherence/translations/) on the same puncture the additional choices at $\lambda^4,\lambda\hbar^2$ vanish precisely when one nonzero holomorphic translation admits a quantum homotopy. Ordinary translation invariance persists. The fourth-order deformation allows [holomorphic sources](../explore/sugra-11d-qme/further-twist/coherence/translations/profiles.md) at all orders. The [planar area map](../explore/sugra-11d-qme/further-twist/coherence/translations/area.md) has rank one and kernel dimension two. It yields the [order-six stabilizer](../explore/sugra-11d-qme/further-twist/coherence/translations/stabilizer.md). The polynomial continuation at the origin beyond third order remains open.

2026-12-20 — At the origin the [degree series](../explore/sugra-11d-qme/curvature-coupling/third-order/uniqueness/ambiguity.md) makes the nine-input primitive unique modulo strict Ward boundaries. It admits a [representative](../explore/sugra-11d-qme/curvature-coupling/fourth-order/STRONG.md) using two derivatives on each vector and one on each field strength. A [circuit sum](../explore/sugra-11d-qme/curvature-coupling/fourth-order/subdivision.md) kills linear vector insertions at every positive loop order. The [fourth-order residual](../explore/sugra-11d-qme/curvature-coupling/fourth-order/#relative-and-absolute-obstructions) is a relative class at principal weight twenty-five. The [rank 1,067 differential](../explore/sugra-11d-qme/curvature-coupling/fourth-order/eight/) gives $1090-23-1067=0$ in degree thirteen. This removes the quadratic curvature ambiguity. The [first-jet calculation](../explore/sugra-11d-qme/curvature-coupling/fourth-order/pencils/) reduces the associated groups to support on $A=dz\wedge dR$ with $\operatorname{rank}(R|_{z=0})\le2$. The [rank-three replay](../explore/sugra-11d-qme/curvature-coupling/fourth-order/pencils/RANK3.md) exhausts all $336$ middle entries. Vanishing in degree seventeen remains open.

2026-12-21 — The [fourth-order equation](../explore/sugra-11d-qme/curvature-coupling/fourth-order/affine/) only needs simultaneous polynomial tests at form counts $1,3,5,7$. The [support shift](../explore/sugra-11d-qme/curvature-coupling/fourth-order/affine/origin.md) at zero constant form is at least fifteen. [Local residues](../explore/sugra-11d-qme/curvature-coupling/fourth-order/affine/rank2.log), [extension](../explore/sugra-11d-qme/curvature-coupling/fourth-order/affine/chart.log), [translation ranks](../explore/sugra-11d-qme/curvature-coupling/fourth-order/affine/origin.log).

**C5 (Defect families)** [partial] (Paper III)
Higher couplings of the quantum line from ordered Ward integrals; other defect families admitting the construction.

2026-12-20 — For M2 lines in five-dimensional holomorphic Chern–Simons theory the [ordered jump](../explore/line-defects/m2-fusion/jump.md) and [arbitrary profiles](../explore/line-defects/m2-fusion/profiles.md) agree on $\epsilon_1=\hbar/(4\pi^2)$. The first two transverse jets and all single determinant vertices are explicit. Under the [supported formal-disc hypotheses](../explore/line-defects/m2-fusion/rigidity.md) the filtered algebra is fixed. [Isotypic lines](../explore/line-defects/m2-fusion/modules.md), [polynomial collisions](../explore/line-defects/m2-fusion/collision/), [determinant multiplicities](../explore/line-defects/m2-fusion/collision/count.md). Direct ordered integrals for general higher transverse jets and analytic extension across coincident lines remain open.

2026-12-20 — On a [holomorphic M5 defect](physics/m5/) the two independent degree-seven classes of $E(3|6)$ distinguish free matter from tensor exchange. The [protected coplanar cycle](physics/m5/CYCLES.md) pairs to zero with every positive-loop four-wave heat graph. Its stack value $-(Q_5^3-Q_5)/12$ comes from the [linear tensor source](physics/m5/branch.md) with the physical tensor-branch matching. [Shifted cotangent gauging](physics/m5/M5_HEAT.md) cancels 26 free tensors, with [a formula for all supergravity levels](physics/m5/tower.md). Run `bash replay.sh` in [the calculation directory](physics/m5/). A full untwisted bulk-to-defect transfer remains open.

2026-12-20 — For separated M5-branes, [unit angular flux](physics/m5/M5_TRANSFER.md) fixes the local linear tensor coupling without fitting the stack anomaly. The [line current calculation](physics/m5/M5_LINE.md) yields $c_L=Q_5+(Q_5^3-Q_5)(x+y)^2/(xy)$ including the centre at nonzero transverse weights $x,y$. The [cutoff calculation](physics/m5/radial.md) gives 73 channel splits with one common bracket. This is the Heisenberg contribution at resonance.

2026-12-20 — On the separated branch the [M2 boundary](physics/m5/M2_CHARGE.md) fixes the two line charges by the sourced propagator and by the surface exponential. Both require the same [ordering of the elementary factors](physics/m5/screening.md) and annihilate the [fractional product](physics/m5/fractional.md) at every order. The [three-sheet calculation](physics/m5/spin3.md) separates the cubic degeneracies at $c_L=0,-22/5$ after removing the free centre. At opposite weights the [joint kernel](physics/m5/resonance.md) in the neutral current sector is freely spanned by ordered products of derivatives of the ordinary coefficients.

2026-12-20 — A [compact chain of adjacent M2 endpoints](physics/m5/PERIOD.md) at nonintegral order $a=-1-y/x$ and positive integer $Q_5a$ gives the [fractional Miura residue](physics/m5/chain.md) with its exact gap integral. This is a vacuum singular state. The [spin-four relation](physics/m5/radical.md) retains the finite Wick term. At [positive integer order](physics/m5/INTEGER.md) the compact periods are instead detected outside the vacuum algebra by a matrix of determinant $Q_5$.

2026-12-20 — For [stacks of ranks $N,M$](physics/m5/rank.md), $y/x=-(N+M)/N$, the oriented M2 period identifies the single ideal to impose on each side for rank exchange. The two current algebras modulo these ideals are isomorphic. No coprimality or simple-quotient assumption enters. [Wick replay](physics/m5/rank.log) at two, three and four points.

2026-12-20 — The [ground-state equations](physics/m5/zhu.md) show that this quotient is simple for coprime ranks. The [zero-mode algebra](physics/m5/common.md) is reduced at all ranks, including intersections. The [oriented M2 spectrum](physics/m5/segments.md) selects its integral characters. At ranks three and four the two weight $-3/7$ states have monic cubic eigenvalues $-15/32,-21/32$.

2026-12-20 — The [single M2 relation](physics/m5/simple.md) generates the full maximal vacuum ideal at nonintegral order for $\gcd(N,M)>1$ and $(N+M)/\gcd(N,M)\ge\min(N,M)-1$, taking the smaller stack first. This uses the affine presentation in Jin, Theorem 1.1. [Root and mode checks](physics/m5/simple.log) include the boundary case and the three-component spectrum at $(4,6)$.

2026-12-20 — The [M2 fusion calculation](physics/m5/fusion.md) recovers the two exchanged line spectra as signed complements among the $(N+M)$th roots of unity. At three sheets the [screening orders](physics/m5/channels.md) distinguish the two highest-root copies, including after taking simple quotients. At $(3,4)$ their exchange eigenvalues are $\pm\exp(5\pi\mathrm i/7)$. [Cyclotomic checks](physics/m5/fusion.log) and [charged null relations](physics/m5/channels.log).

2026-12-20 — At all coprime ranks the [ordered screening periods](physics/m5/valleys.md) span the full fusion of the highest-root line with every simple charge. [A finite upper bound](physics/m5/bound.md) and [the independent null tests on the walls](physics/m5/walls.md) give descent even at intersections. [Exact replay](physics/m5/valleys.log) and [three-sheet wall ratios](physics/m5/general.md).

2026-12-20 — [Simplicity for arbitrary common divisor](physics/m5/descent.md) removes the denominator restriction using the same affine presentation. The [reduced adjoint](physics/m5/adjoint.md) is cyclic. At $\gcd(N,M)>1$ the simple algebra has a positive-dimensional family of point leaves. [Crossings](physics/m5/twist.log), [descendant ranks](physics/m5/adjoint.log), [strict lower terms](physics/m5/descent.log).

2026-12-20 — The [two-line exchange](physics/m5/exchange.md), [arbitrary number of crossings](physics/m5/braid.md) and [two-screening connection](physics/m5/recouple.md) determine the M2 braid action. For all coprime $N,M\ge2$ the [four-point projective image](physics/m5/infinite.md) is infinite. [Cyclotomic matrices](physics/m5/braid.log), [growing commutators](physics/m5/infinite.log).

2026-12-20 — The [four-point matrix](physics/m5/scatter.md) follows from the two crossings and ribbon traces at every coprime pair. [Ten explicit basis changes](physics/m5/scatter.log) match the projected paths. At arbitrary common divisor the [vacuum growth and charged characters](physics/m5/growth.md) distinguish the real and integer ground minima. [Alternating sums and interpolation](physics/m5/growth.log).

2026-12-20 — For coprime ranks the [charge-even four-point image](physics/m5/closure.md) is projectively Zariski dense, with ordinary projective unitary density exactly in the positive case. The odd image is finite. [Spectra and signatures](physics/m5/closure.log).

**C6 (Open–closed and Kodaira–Spencer)** [partial] (Paper II)
The coupled open–closed square on $\mathbb C^5$; Kodaira–Spencer exchange graphs on $\mathbb C^3$; fifth-order matrix elements on $\mathbb C^{3|2}$ and the fourth-order colour-valued square on $\mathbb C^{4|1}$.

2026-12-20 — At three loops on $\mathbb C^5$ the [irrational term](../explore/taxonomy/10d-order-three/exchange/zeta.md) is a classical boundary in formal matrix traces. [Explicit nine-field primitive and replay](../explore/taxonomy/10d-order-three/exchange/primitive.md) on the cyclic three-dimensional algebra. In the [balanced Ward calculation](../explore/taxonomy/10d-order-three/exchange/) the two-disk insertion cancels $39576082117/70875$ from the hexagon on the two-dimensional block, leaving the separate $Q_1O_2=-82489/360$ bare term. [Four occupied traces](../explore/taxonomy/10d-order-three/exchange/lift.md) admit a primary closed-field lift on the common-plane projection. The other projections and the simultaneous lower open–closed equations remain open.

**C7 (Twisted D8-branes: nine-dimensional Chern–Simons and the Romans mass)** [partial]
$(H,T)=(4,1)$, minimal twist of 9d $\mathcal N=1$ SYM (ESW Thm 5.2). Checked 2026-12-15 ([record](physics/d8/D8.md), replayed identically): $[\omega_9]_{(4,4,1)}=d^4z\wedge\varepsilon^{ijkl}\mathrm{STr}(A,\partial_iA,\partial_jA,\partial_kA,\partial_lA)=J_1|_{T=\mathrm{STr}X^5}$ (5-point term proved; Q-closed completion on the D8 assumed); $[o']=\tfrac N{1152}R_{44}+\tfrac1{192}V-\tfrac1{48}U$, $[Q^{55}_{\mathfrak{sl}}]=-\tfrac{25}{2N}R_{44}$, $[Q^{55}_{\mathfrak{gl}}]=0$ (proved); through $\hbar^2$ with $m\int\omega_9$ alone: $\mathfrak{su}_2,\mathfrak{sp}_1,\mathfrak{so}_4,\mathfrak u_1$ consistent, $\mathfrak{su}_3$ iff $a_5^2=9\varepsilon U'/(1600\cdot1024\pi^8)$, $\mathfrak u_{N\ge3}$, $\mathfrak{su}_{N\ge4}$, $\mathfrak{so}_{2n\ge6}$, $\mathfrak{sp}_{n\ge2}$, $E_{6,7,8}$ inconsistent; $\mathcal F_1=0$, $\mathcal F_2=\langle R_{44}\rangle$, $\mathcal F_3=\langle R_{44},V,U\rangle$, $\mathcal F_4=H^8$; GHT coefficient $\nu/(1920\pi^4)$ $\Rightarrow$ $|\nu|=9/2$ for $\mathfrak{su}_3$. Settled 2026-12-15 ([record](physics/ninedim/NINEDIM.md), replayed identically): $\varepsilon U'=+1$ by two routes (direct superfield rules on an $\mathfrak{sl}_3$ Cartan CE cycle; analytic normalization: pair determinants $=$ $2\times2$ cycle minors 4950/4950, Berezin sign $(-1)^{\mathrm{inv}}$ 113400/113400), $a^2=2^{-18}\pi^{-8}$, $a=\pm1/(512\pi^4)\in\mathbb R$ for $\mathfrak{sl}_3(\mathbb R)$ with $e^{S/\hbar}$, $\kappa=\mathrm{tr}$; calibration $H=2$: $9/(256\pi^4)$ (Paper II); $N_2^{(1)}=1/(1024\pi^9)$ $(H=4)$, $-1/(64\pi^5)$ $(H=2)$; $|G_\Gamma|=(32\pi^{9/2})^{-n}|K_\Gamma|$ (pointwise at $n=2$). $\hbar^3$ is not removed by S4: $\varepsilon(-d\,i_3+\{j,i_2\})+o_3^{(2,J)}=0$, 17 thetas with one $J_1$ vertex; $\hbar^4$: 74 + 17 thetas, 4777 tight four-loop graphs (5 cubic skeletons), reduced problem and cost table only. Open: real form ($\mathfrak{su}_3$: $a\in i\mathbb R$; $e^{iS/\hbar}$ flips $a^2$); $\hbar^3$ solvability in $H^{10}$; $\hbar^4$; which Romans flux enters a D8's own CS term; whether the Stückelberg $\mathfrak u_1$ is gauged in the twist; the three-D8 + one closed cubic vertex amplitude for $(1/192)V-(1/48)U$.

Proved 2026-12-19 ([calculation](physics/d8/roots/README.md), [primitive](physics/d8/roots/primitive.json), [replay](physics/d8/roots/replay.log)). For $U(2)$ the Romans single trace works with arbitrary coefficient through $\hbar^2$ in all central sectors (OP-047). For $U(N)$ with $N\ge3$ the unique solutions within the single- and double-trace quintics have coefficient polynomial
$$
\frac{\pm1}{3840\pi^4}
\left(N\operatorname{tr}X^5-5\operatorname{tr}X\,\operatorname{tr}X^4
+10\operatorname{tr}X^2\operatorname{tr}X^3\right).
$$
The [complete classification](physics/d8/roots/quintics.md) allows every product of traces. For $N\ge4$ the real solutions differ only by the overall sign and central reflection. There is also a complex branch at five and a conic at three.

The displayed coupling agrees locally with the [quadratic term of the type IIA phase](physics/d8/roots/phase.md). In the indicated [product gauge theory](physics/d8/roots/stacks.md), contact signs must order the blocks. The background flux inference depends on the lift. The supersymmetric completion and the coupled bulk calculation remain open.

Proved 2026-12-19 ([semisimple factors](foundations/bv/heat/semisimple.md), [exceptional checks](foundations/bv/heat/semisimple.log)). OP-051 is settled for semisimple gauge algebras. Even allowing translation-invariant local counterterms of every multidegree without rotation symmetry, solvability through $\hbar^2$ requires and suffices that each simple factor be $\mathfrak{sl}_2$ or $\mathfrak{sl}_3$.

2026-12-19 — OP-040 is solved. The [third-order equation](physics/d8/higher/) is solvable for the two $\mathfrak{sl}_3$ roots and the Ramond–Ramond $\mathfrak{gl}_N$ branch at every rank. The [odd-order argument](physics/d8/higher/stable.md) applies whenever the lower formal trace equations have been solved in the specified sector. At $\mathfrak{sl}_3$, [OP-042](physics/d8/higher/three.md) gives $\dim B^7=1$, $\dim H^7=0$, $\dim H^9=1$ and $\dim H^{10}=0$ at the stated weights. [Integral and modular certificates](physics/d8/higher/certify.log).

2026-12-19 — [OP-041 and OP-042](physics/d8/higher/fourth.md) are solved. For $\mathfrak{sl}_3$ the invariant $H^{12}_{(4,4,4,4)}$ is zero, including undifferentiated ghosts. Both roots extend for every third-order coefficient. There are two independent positive-jet fourth-order choices modulo classical boundaries and three with all ghosts. None is detected on diagonal inputs. For complex semisimple algebras the same necessary and sufficient list of factors now holds through $\hbar^4$. [Exact ranks](physics/d8/higher/fourth.log). The next question is the fifth-order condition on these choices and the fourth-order unitary equation.

2026-12-19 — [Three D8 disks on the closed cubic](physics/d8/exchange/) (OP-046). The ordinary graph has zero local limit. The marked graph is order $\hbar^2$ with [heat factor $1/12$ per edge](physics/d8/exchange/normal.md). In symmetric heat it supplies the triple-trace class and the rank jump supplies the double trace. [Seven primitives](physics/d8/exchange/wall.json) give the correction for the two normal boundary choices. In this model with the central exchange active at $N\ge2$ the [level is forced to the arithmetic mean](physics/d8/exchange/quintic.md). The mixed scalar test requires a source if the open centre is deleted. These tests for OP-044 and OP-045 assume the specified top-polyvector jump and disk couplings. The full coupled equation and the supersymmetric lift remain open.

2026-12-20 — C7, OP-044 in the primary model. The [one- and two-primary equations](physics/d8/exchange/mixed.md) determine the entire wall quintic, including $\nu_*=(n_{\rm L}+n_{\rm R})/2$ at any rank and at symmetric heat. [Explicit corrections](physics/d8/exchange/mixed.log) include all 256 ordered pairs. The [constant Poisson test](physics/d8/exchange/poisson.md) rules out extending any purely open quintic solution at $N\ge3$ to this deformation, including the exceptional finite-rank branches. The top-polyvector identification and other closed sectors remain separate.

**C8 (Conifold F-terms and the ABJM scalar count)** [chk]

$$
g_r(t,x,y;rB)=\operatorname{Sym}^r g_1(t,x,y;B).
$$

[Proof for all charges and ranks](physics/abjm/baryons.md) in the matrix quotient, [unequal ranks](physics/abjm/rectangular.md), [direct ideal tests](physics/abjm/baryons.log), [ABJ(M) flux sum](physics/abjm/flux.md), [replay](physics/abjm/flux.log). This proves the algebraic input to CMZ (4.50) and their Appendix A. The monopole prescription is imported.

**C9 (Charged local operators at nonzero Romans mass)** [partial]

At levels $h(\ell+1,-\ell)$ and equal ranks $N\ge\ell+1$, the first term in the index at charges $(\ell m,(\ell+1)m)$ has coefficient one at
$$
 |m|\left(1+\frac{|h|\ell(\ell+1)}{2}\right),\qquad m\ne0 .
$$

[Index proof and smooth D2 curvature obstruction](physics/abjm/massive.md), [direct localization](physics/abjm/massive_index.log) and [all multiplicities in the scalar prescription](physics/abjm/flux.md). Open here are the disorder-operator product and a derivation of the complete physical magnetic lattice from the twist.

**C10 (Massive $\mathbb{CP}^3$ and the two-node matrix saddle)** [partial]

For $n_0>0$, signed levels $(k+n_0,-k)$, $k>0$, equal ranks $N$ and $4Y^3-3k^2Y=k^3+3n_0^2N$, $Y>k$,
$$
 F_{\rm grav}=\operatorname{Re}F_{\rm saddle}
 =\frac{\sqrt{3}\pi}{10n_0^3}(Y^2-k^2)^{3/2}(4Y^2+k^2).
$$
Checked for the [two-derivative geometry](physics/abjm/free_energy.md) and [continuum critical point](physics/abjm/saddle.md) at fixed positive limiting $k/N^{1/3}$. The [mass prefactor](physics/abjm/geometry.md) in AJTZ (5.42) is one. [Page periods](physics/abjm/periods.md), [geometry](physics/abjm/geometry.log), [matrix](physics/abjm/saddle.log) and [finite determinant](physics/abjm/discrete.log) checks. Dominance on the original localization contour is open.

**C11 (Rank-one jets and changing the levels)** [partial]

For inverse-isotropic charge rows, $q\mathsf k^{-1}q^{\mathsf T}=0$, [the quantum relative complex](physics/abjm/isotropic.md) reduces to the invariant superpotential theory at every spin and loop order. For the four rank-one chirals at $J=7/2$, the [ranks](physics/abjm/levels.md) at opposite levels, nonzero level sum with $W=0$, and nonzero level sum with the $\mathcal N=3$ quartic are $1552,928,234$. The signed difference is $-16$ in each case. [Two nodes](physics/abjm/jets.log), [marked product](physics/abjm/product.log), [formal ranks](physics/abjm/levels.log), [index](physics/abjm/index.log), [compact fluxes](physics/abjm/index.md). Open for the two nonzero-sum theories is whether $\operatorname{rank}_{\mathbb C[[\hbar]]}H(\mathbf Q)_J=\dim_{\mathbb C}H(Q_0)_J$ for all $J$.

2026-12-20 — [Higher flavour contacts](physics/abjm/contacts.md) distinguish the marked module from ordinary multiplication. For a nonnilpotent repeated flavour matrix, $2m+1$ marks give a class of exact torsion order $\hbar^{2m}$ in the auxiliary complex for every $m\ge1$. [Block multiplicities](physics/abjm/blocks.md), [Wick](physics/abjm/triple.log) and [rank](physics/abjm/contacts.log) tests.

**C12 (Rank dependence and compact monopoles)** [partial]

For $U(N)_k\times U(N)_{-k}$, $k\ne0$, [one-fermion classes](physics/abjm/fortuity.md) modulo universal mesonic cycles first occur at $x^{N+1}$ in $\operatorname{Sym}^{N-1}(\mathbf2,\mathbf2)$. The [collision condition](physics/abjm/collision.md) is necessary in every degree and sufficient through this first order. [Matrix tests](physics/abjm/fortuity.log) and [order $x^3$](physics/abjm/cubic.md). For $k=2$ the [compact calculation](physics/abjm/completion.md) gives $450-230=220$ at rank two and $664+6-220=450$ at larger ranks at $x^3$ with the stated scalar and multiplet inputs. [Refined index](physics/abjm/completion.log) and [trace relations](physics/abjm/relations.md). Open is a microscopic computation of the restriction of the two monopole dressings with the accidental current, testing the ratio $1:-3$ in the diagonal flavour orbit.

## D. Computation

**D1 (Universal evaluator)** [resolved on the admissible domain, 2026-12-20]
$\mathtt{evaluate}(\Gamma,\lambda,m,\kappa,V_{\rm def})$ for all $n$, returning an exact value or a certified series with stated cost. Done: bulk, $n\le5$, $\kappa=0$ ([evaluate_bulk](../code/htk/bulk_kernels.py)). Done 2026-12-14: [evaluate()](evaluator/README.md) with domain, cost table, 152 tests. Open: exact values for 11 atlas entries (certified series not enclosed at $n\ge2$; V0444, V0319 exceed 3000 MB); fixed vertices beyond $(3,0)$ caterpillars; topological-current words; oracle at $T\ge2$.
2026-12-14: fast exact route `subject/fast` ($6.6\times$, replayed); a priori bound in `cost_estimate` (Proposition prop:nspcost); independent review [REVIEW2](evaluator/REVIEW2.md): 9 findings with reproducers (crashes in fast T=1 fallbacks, validation gaps, labelling-dependent determinant cost $>100\times$).

2026-12-19 — [Rational series route](evaluator/README.md#31-rational-enclosures-at-all-loop-orders) for all admissible local bulk graphs, finite holomorphic words and fixed rational Fourier momenta. [Regression checks](foundations/periods/check_kernel.log) include a graph beyond the twenty-chain guard.

2026-12-20 — [Mixed evaluator](evaluator/mixed.md) for any loop order. Local (MA) kernels with holomorphic words, arbitrary fixed positions and real-current words on positive fibres and finite boxes or either radial face. The tree square gives $-\log(4/3)/2$ on the lower face and $-\log(3/2)/4$ on the upper face at cutoffs $1,2$. [Tests](evaluator/check_mixed.log). [Independent review](evaluator/review3/) covers the bulk, fixed and wall routes. All sizes are admitted by the endpoint-capacity test or the mixed rank test. Real words need not have a bare local limit. Exact finite expressions for all atlas entries and the numerical oracle beyond $T=1$ are separate questions.

**D2 (Five-loop skeletons)** [open]
Stable spans of $Z_5$, $K_{3,3}+e$, $V_7^{(0,2,3)}$, $V_8^{(1\ldots4)}$ (tables to $q\le5$ or $q\le4$, all containing $\zeta(3)^2$); level-eight current reduction for the source family with core $K_{3,3}+e$.

**D4 (Tree normalization in htk)** [resolved 2026-12-20]

At zero loops the empty cycle basis cannot absorb $\chi=\operatorname{sgn}\det B^{\mathsf T}$. The missing factor at odd $D=H+T$ caused the [earlier density mismatch](foundations/bv/BV.md). Now $D(t_0)=\chi^D/t_0$ in htk, with a separate factor of $\chi$ for each current. The public dispatcher applies no second sign. [Derivation](../code/htk/CONVENTIONS.md#21-change-of-cycle-basis) and [replay](evaluator/check_orientation.py).

**D3 (One convention set)** [open]
Unify across sources: heat normalization $e^{-|x|^2/2t}$, $y=\Delta\bar x/2t$ (LLC) vs $e^{-|x|^2/4t}$, $y=\Delta\bar z/4t$ (Paper II); sign of $Q_n$ (LLC $+$, Paper II $Q^{\rm heat}_n=-Q_n$); $I_q$ vs $p_q=I_q/\prod\Gamma(\alpha_e)$; κ Laplace vs Fourier ($\kappa_{\rm L}=\mathrm i\kappa_{\rm F}$); stale wheel threshold $\max(3,n-1)$ in four files (sharp: $q=3$). List: [extract_structure](foundations/extract_structure.md) (g) fields, [extract_analysis](foundations/extract_analysis.md) conflicts.

**D5 (Thousandfold exact evaluation)** [open]
$\mathrm{time}_{\rm new}\le10^{-3}\,\mathrm{time}_{\rm old}$ on the computed atlas entries. Measured 2026-12-14: $6.6\times$, after the cost-driven basis $18.3\times$ (1039/1039 equal, replayed) ([FAST](fast/FAST.md)); bottleneck $(0,3,6)$ $K_4$ class: $6.8\cdot10^4$–$1.8\cdot10^5$ numerator monomials read by the chain collapse; moment-tensor / Cauchy–Binet route estimated $15$–$40\times$.
