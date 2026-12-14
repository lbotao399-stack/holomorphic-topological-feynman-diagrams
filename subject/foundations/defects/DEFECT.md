# Fixed-vertex (defect) representation

Status marks: [drv] derived here; [chk] machine check (file, function); [lit] imported.
Scripts in this folder: `posspace.py` (direct fiber integral, no htk), `check_defect.py` (formula vs direct), `pointwise.py` (bulk specialization vs htk).
Run (from this folder, PYTHONPATH as in CONTROLS.md): `python3 ../../atlas/guard.py --rss 3000 --wall 1200 -- python3 check_defect.py 60` → `check_defect.log`: chk1 rel. diff $\le1.6\cdot10^{-21}$ (14 quadratures), chk2 $C^3$ chain + 60/60 random graphs identical (1419 form terms, 92 directions with $|V^a_f|\ge2$), chk3 as S12; 403.8 s, 36 MB. `python3 ../../atlas/guard.py --rss 3000 --wall 1200 -- python3 pointwise.py 3` → `pointwise.log`: 17/17 identical; 6.8 s, 96 MB.

## 0. Data

$$
\Gamma=(V,I),\quad B_{ev}=\delta_{v,e(0)}-\delta_{v,e(1)},\quad N=|I|,\quad n=N-|V|+1,\quad t\in\mathbb R^I_{>0},\quad \Lambda=B^{\mathsf T}t^{-1}B .
$$

Directions $a=0,\dots,D-1$, kind $\in\{\text{hol},\text{real}\}$, $w_{\rm hol}=1$, $w_{\rm real}=\tfrac12$. Per direction

$$
V=V^a_b\sqcup V^a_f,\qquad X^a_f\ \text{prescribed},\qquad X=\bar z\ (\text{hol}),\quad X=u\ (\text{real}),\qquad B=(B^a_b\ B^a_f).
$$

hol: $z^a_f,\bar z^a_f$ independent parameters. Sources on $V^a_b$:

$$
\text{hol: } e^{\lambda^{a\mathsf T}z^a_b+\mu^{a\mathsf T}\bar z^a_b},\qquad \text{real: } e^{2i\kappa^{a\mathsf T}u^a_b},\qquad \sigma_a=\lambda^a\ (\text{hol}),\quad \sigma_a=i\kappa^a\ (\text{real}).
$$

Straight line defect along direction $a_\parallel$ (hol or real) through $0$: defect vertex $v$: $v\in V^{a}_f$, $X^a_v=0$ for $a\neq a_\parallel$; $v\in V^{a_\parallel}_b$ (integrated along the line) or $v\in V^{a_\parallel}_f$ (fixed point on the line).

Propagator, measure, fiber integral ([lit] `code/htk/CONVENTIONS.md` §4; `explore/line-defects/README.md` l.7):

$$
P_e=t_e^{-\sum_aw_a}\exp\Big(-\sum_{a\,\rm hol}\frac{z^a_e\bar z^a_e}{t_e}-\sum_{a\,\rm real}\frac{(u^a_e)^2}{t_e}\Big)\,\theta^0_e\wedge\dots\wedge\theta^{D-1}_e,\qquad
\theta^a_e=dX^a_e-\frac{X^a_e}{t_e}dt_e,\quad X^a_e=(BX^a)_e ,
$$

$$
\int_{\mathbb C}e^{-|z|^2}d\mu_{\rm hol}=\int_{\mathbb R}e^{-u^2}d\mu_{\rm real}=1,\qquad
\int_{X_b}f\,\big[dX^0_b\big]\cdots\big[dX^{D-1}_b\big]\wedge\omega:=\Big(\int f\,\prod_a\prod_{v\in V^a_b}d\mu_a(X^a_v)\Big)\,\omega ,
$$

$[dX^a_b]=\bigwedge_{v\in V^a_b}dX^a_v$ in increasing $v$.

## 1. Hypotheses

$$
\text{(H1)}\quad \text{every connected component of }\Gamma\text{ meets }V^a_f\ \ \forall a\iff A_a:=\Lambda_{V^a_bV^a_b}\succ0 .
$$

$$
\text{(H2)}\quad t\in\mathbb R^I_{>0}\ \text{fixed (statement pointwise in }t);\qquad \text{(H3)}\quad e(0)\neq e(1)\ \forall e .
$$

(H4) every edge carries $P_e$; every integrated coordinate runs over a full coordinate line ($\mathbb C$ or $\mathbb R$).

## 2. Per-direction data

$$
A_a=\Lambda_{bb},\qquad E_a=-A_a^{-1}\Lambda_{bf},\qquad S_a=\Lambda_{ff}-\Lambda_{fb}A_a^{-1}\Lambda_{bf},
$$

$$
\bar X^a=\begin{pmatrix}A_a^{-1}\sigma_a+E_aX^a_f\\ X^a_f\end{pmatrix},\qquad
\bar J^a=t^{-1}B\bar X^a=t^{-1}\big(B_bA_a^{-1}\sigma_a+(B_f+B_bE_a)X^a_f\big),
$$

$$
C^a\in\mathbb Z^{m_a\times N},\quad C^aB^a_b=0,\quad \text{rows: fundamental relative cycles of }\Gamma/V^a_f,\quad
m_a=N-|V^a_b|\ \big(=n-1+|V^a_f|\ \text{for connected }\Gamma\big),
$$

$$
\epsilon_a=\frac{\det(B_b^{\mathsf T}B_b)}{\det\binom{B_b^{\mathsf T}}{C^a}}\in\{\pm1\},\qquad \epsilon_a=1\ \text{by orientation of one row if }m_a\ge1,\qquad \epsilon_a=\det B^a_b\ \text{if }m_a=0,
$$

$$
M_a=C^atC^{a\mathsf T},\qquad U_a=\det M_a=\prod_et_e\,\det A_a=\sum_{F}\prod_{e\notin F}t_e\quad(F:\ \text{spanning forests, each tree meets }V^a_f\text{ once}),
$$

$$
\bar\psi^a_r=\sum_eC^a_{re}\big((B_f\,dX^a_f)_e-\bar J^a_e\,dt_e\big),\qquad
\mathcal A^a_{rs}=\begin{cases}-\tfrac12\big(dM_a\,M_a^{-1}\wedge dM_a\big)_{rs}&\text{real}\\ 0&\text{hol}\end{cases},
$$

$$
G_a=\mathcal G[1,\dots,m_a],\qquad \mathcal G[r_1,\dots,r_k]=\bar\psi^a_{r_1}\wedge\mathcal G[r_2,\dots,r_k]+\sum_{j=2}^k(-1)^j\mathcal A^a_{r_1r_j}\wedge\mathcal G[r_2,\dots,\widehat{r_j},\dots,r_k],\quad \mathcal G[\,]=1,
$$

$$
G_a=\Big\langle\bigwedge_{r=1}^{m_a}(\bar\psi^a_r+\delta\psi^a_r)\Big\rangle_{\langle\delta\psi_r\delta\psi_s\rangle=\mathcal A^a_{rs}},\qquad G_a\big|_{\bar\psi=0}=\operatorname{Pf}(\mathcal A^a),\qquad G_a^{\rm hol}=\bar\psi^a_1\wedge\dots\wedge\bar\psi^a_{m_a},
$$

$$
\Phi=\sum_{a\,\rm hol}\Big[-z_f^{\mathsf T}S_a\bar z_f+\lambda^{\mathsf T}E_az_f+\mu^{\mathsf T}A_a^{-1}\lambda+\mu^{\mathsf T}E_a\bar z_f\Big]
+\sum_{a\,\rm real}\Big[-u_f^{\mathsf T}S_au_f+2i\kappa^{\mathsf T}E_au_f-\kappa^{\mathsf T}A_a^{-1}\kappa\Big].
$$

## 3. Theorem

Under (H1)–(H4):

$$
\boxed{\;\int_{X_b}\Big(\bigwedge_{e=0}^{N-1}P_e\Big)\,e^{\rm src}
=\varsigma_{\rm fix}\,\prod_{a}U_a^{-w_a}\;e^{\Phi}\;G_0\wedge G_1\wedge\dots\wedge G_{D-1},\qquad
\varsigma_{\rm fix}=(-1)^{\binom N2\binom D2+\sum_{a<a'}m_a|V^{a'}_b|}\prod_a\epsilon_a\;}
$$

Defect kernel (form of degree $k$ in $dX_f$):

$$
\mathcal K^{\rm def}_\Gamma(\sigma;X_f)=\int_{\mathbb R^N_{>0}}\varsigma_{\rm fix}\prod_aU_a^{-w_a}e^{\Phi}\,\Big(\bigwedge_aG_a\Big)_{\deg_{dt}=N}.
$$

Polynomial vertex numerators in $(z_b,\bar z_b,u_b)$: $\partial_{\lambda},\ \partial_{\mu},\ (2i)^{-1}\partial_\kappa$ of the right-hand side at fixed $t$.

## 4. Degree count

$$
\deg G_a=m_a,\qquad \deg\bigwedge_aG_a=\sum_am_a=DN-\sum_a|V^a_b|=\deg_{dt}+\deg_{dX_f}.
$$

$$
\deg_{dt}=N:\quad k=(D-1)N-\sum_a|V^a_b|\ge0;\qquad k=0\iff (D-1)N=\sum_a|V^a_b| .
$$

$$
\text{heat-boundary face }t_e=\varepsilon\ (\deg_{dt}=N-1):\quad k=(D-1)N-\sum_a|V^a_b|+1 .
$$

$$
\text{bulk }V^a_f=\{v_*\},\ X_f=0:\quad \sum_am_a=nD,\quad \text{projective degree }N-1=nD\ \ (\text{eq:admissible}).
$$

$$
E=\sum_et_e\partial_{t_e}:\qquad \iota_E\bar\psi^a_r=-(C^aB_fX^a_f)_r,\qquad \iota_E\mathcal A^a=0\ \Longrightarrow\ \iota_E\bigwedge_aG_a=0\ \text{ if }C^aB^a_fX^a_f=0\ \forall a .
$$

$C^3$ chain (`explore/line-defects/README.md` l.16, `chain.py`): $N=3$, $D=3$ hol, $|V^a_b|=2$: $(D-1)N=6=\sum_a|V^a_b|$, $k=0$, $m_a=1$, $G_a=\bar\psi^a_1$.

## 5. Proof chain

**S1** [lit] $P_e$, $\theta^a_e$, measure: `code/htk/CONVENTIONS.md` §4 ($\theta^a_e=dX^a_e-c_aJ^a_edt_e$, $c_a=1$), `subject/foundations/text/sections/s01_axioms.tex` ax:origin, `explore/line-defects/README.md` l.7–14.

**S2** [drv]

$$
\bigwedge_e\bigwedge_a\theta^a_e=(-1)^{\binom N2\binom D2}\bigwedge_a\bigwedge_e\theta^a_e .
$$

[chk] `pointwise.py` (bulk, 17 graphs); `check_defect.py` chk2.

**S3** [drv] one direction, drop $a$: $\theta=B_b\,dX_b+\varphi$, $\varphi_e=(B_fdX_f)_e-J_edt_e$, $J_e=X_e/t_e$, $G=\binom{B_b^{\mathsf T}}{C}$, $CB_b=0$:

$$
\bigwedge_e\theta_e=(\det G)^{-1}\bigwedge_{\rm rows}(G\theta)=(\det G)^{-1}\bigwedge_{v\in V_b}\big(B_b^{\mathsf T}B_bdX_b+B_b^{\mathsf T}\varphi\big)_v\wedge\bigwedge_r(C\varphi)_r ,
$$

$$
\Big(\bigwedge_e\theta_e\Big)_{\text{top in }dX_b}=\frac{\det(B_b^{\mathsf T}B_b)}{\det G}\,[dX_b]\wedge\bigwedge_r\psi_r=\epsilon\,[dX_b]\wedge\bigwedge_r\psi_r,\qquad \psi_r=(C\varphi)_r=\sum_eC_{re}\big((B_fdX_f)_e-J_edt_e\big).
$$

Lower $dX_b$-degree parts do not contribute to $\int_{X_b}$. Fundamental relative cycles: forest $F$ of $\Gamma/V_f$, $C=(R\ \ 1)$ in columns $(F,\overline F)$, $P=B_b^{\mathsf T}[F]$, $Q=B_b^{\mathsf T}[\overline F]$, $CB_b=0\Rightarrow R=-Q^{\mathsf T}P^{-\mathsf T}$:

$$
\det G=\det(P-QR)=\frac{\det(PP^{\mathsf T}+QQ^{\mathsf T})}{\det P^{\mathsf T}}=\pm\det(B_b^{\mathsf T}B_b),\qquad \det P=\pm1 .
$$

[chk] `check_defect.py` `relative_cycles` (assertion $|\det G|=\det B_b^{\mathsf T}B_b$), chk2.

**S4** [drv] $\Psi_a=\bigwedge_r\psi^a_r$, $\deg\Psi_a=m_a$:

$$
\bigwedge_a\big([dX^a_b]\wedge\Psi_a\big)=(-1)^{\sum_{a<a'}m_a|V^{a'}_b|}\,[dX^0_b]\cdots[dX^{D-1}_b]\wedge\Psi_0\wedge\dots\wedge\Psi_{D-1}.
$$

[chk] chk2; bulk: $\sum_am_a+\sum_{a<a'}m_a|V^{a'}_b|=nD+n(|V|-1)\binom D2$ reproduces $\varsigma^{\rm ext}$ of CONVENTIONS §4 with $\psi^{\rm htk}=-\psi$ (`pointwise.py`).

**S5** [drv] hol: $\sum_e|X_e|^2/t_e=z^{\mathsf T}\Lambda\bar z$,

$$
\int d\mu\,e^{-z_b^{\mathsf T}A\bar z_b+(\lambda-\Lambda_{bf}\bar z_f)^{\mathsf T}z_b+(\mu-\Lambda_{bf}z_f)^{\mathsf T}\bar z_b}
=\det A^{-1}\exp\big[(\mu-\Lambda_{bf}z_f)^{\mathsf T}A^{-1}(\lambda-\Lambda_{bf}\bar z_f)\big]=:Z ,
$$

$$
(\mu-\Lambda_{bf}z_f)^{\mathsf T}A^{-1}(\lambda-\Lambda_{bf}\bar z_f)-z_f^{\mathsf T}\Lambda_{ff}\bar z_f=\mu^{\mathsf T}A^{-1}\lambda+\mu^{\mathsf T}E\bar z_f+\lambda^{\mathsf T}Ez_f-z_f^{\mathsf T}S\bar z_f ,
$$

$$
\langle\bar z_b\rangle=\partial_\mu\log Z=A^{-1}\lambda+E\bar z_f,\qquad \partial_\mu\partial_\mu\log Z=0\ \Rightarrow\ \Big\langle\prod_k\bar z_{v_k}\Big\rangle=\prod_k\langle\bar z_{v_k}\rangle\ \Rightarrow\ \langle\Psi_a\rangle=\bigwedge_r\bar\psi^a_r .
$$

[chk] `check_defect.py` chk1 (hol 1-vertex, 2d quadrature); chk2 (random $\lambda,\mu,z_f$).

**S6** [drv] real: $u^{\mathsf T}\Lambda u=u_b^{\mathsf T}Au_b+2u_b^{\mathsf T}\Lambda_{bf}u_f+u_f^{\mathsf T}\Lambda_{ff}u_f$,

$$
\int d\mu\,e^{-u_b^{\mathsf T}Au_b+2(i\kappa-\Lambda_{bf}u_f)^{\mathsf T}u_b}=\det A^{-1/2}\exp\big[(i\kappa-\Lambda_{bf}u_f)^{\mathsf T}A^{-1}(i\kappa-\Lambda_{bf}u_f)\big],
$$

$$
(i\kappa-\Lambda_{bf}u_f)^{\mathsf T}A^{-1}(i\kappa-\Lambda_{bf}u_f)-u_f^{\mathsf T}\Lambda_{ff}u_f=-\kappa^{\mathsf T}A^{-1}\kappa+2i\kappa^{\mathsf T}Eu_f-u_f^{\mathsf T}Su_f,
\qquad \langle u_b\rangle=A^{-1}(i\kappa)+Eu_f,\quad \operatorname{Cov}(u_b)=\tfrac12A^{-1}.
$$

[chk] chk1 (real 1-vertex, 2-vertex chain, $m=2$ graph); chk2.

**S7** [drv] $J=t^{-1}BX\Rightarrow\langle J\rangle=\bar J$, $\operatorname{Cov}(J)=\tfrac12t^{-1}B_bA^{-1}B_b^{\mathsf T}t^{-1}$.

$$
\Pi_1=t^{-1/2}B_bA^{-1}B_b^{\mathsf T}t^{-1/2},\quad \Pi_2=t^{1/2}C^{\mathsf T}M^{-1}Ct^{1/2}:\quad \Pi_i^2=\Pi_i,\ \ \Pi_1\Pi_2=0\ (CB_b=0),\ \ \operatorname{rk}\Pi_1+\operatorname{rk}\Pi_2=|V_b|+m=N\ \Rightarrow\ \Pi_1+\Pi_2=1,
$$

$$
\operatorname{Cov}(J)=\tfrac12\big(t^{-1}-C^{\mathsf T}M^{-1}C\big),\qquad
\langle\delta\psi_r\delta\psi_s\rangle=\sum_{e,f}C_{re}C_{sf}\operatorname{Cov}(J)_{ef}\,dt_e\wedge dt_f=-\tfrac12\sum_{e,f}C_{re}(C^{\mathsf T}M^{-1}C)_{ef}C_{sf}\,dt_e\wedge dt_f=-\tfrac12(dM\,M^{-1}\wedge dM)_{rs}.
$$

[chk] chk2 (formula side builds $\mathcal A^a$ from $C^{\mathsf T}M^{-1}C$; direct side from Gaussian elimination covariances).

**S8** [drv] Isserlis for $\delta\psi_r=\sum_eC_{re}\delta J_e\,dt_e$ (Gaussian coefficients, odd 1-forms): $\langle\bigwedge_r(\bar\psi_r+\delta\psi_r)\rangle=\mathcal G[1..m]$ (recursion of §2). [lit] Isserlis. [chk] chk1 ($m=2$ graph: Wick pairs $dt_0dt_2$, $dt_1dt_3$, $dt_0dt_3$); chk2 (`posspace.fiber_exact`: edge-space hafnians with incidence minors $\det B[S^c,V_b]$, independent of $C$).

**S9** [drv] normalization, $K=(B_b,\ tC^{\mathsf T})$:

$$
G\,K=\begin{pmatrix}B_b^{\mathsf T}B_b&*\\0&M\end{pmatrix}\Rightarrow\det K=\epsilon\det M;\qquad
(t^{-1/2}K)^{\mathsf T}(t^{-1/2}K)=\begin{pmatrix}A&0\\0&M\end{pmatrix}\Rightarrow \prod_et_e^{-1}(\det M)^2=\det A\det M ,
$$

$$
U=\det M=\prod_et_e\det A,\qquad \prod_et_e^{-w}\,(\det A)^{-w}=U^{-w}\quad(w=1\ \text{hol from }S5,\ w=\tfrac12\ \text{real from }S6).
$$

Forest expansion of $U$: [lit] matrix-tree theorem for $\Lambda_{bb}$. [chk] chk2 ($U_a$ from elimination pivots $=\det(CtC^{\mathsf T})$ exactly).

**S10** [drv] S2–S9 $\Rightarrow$ Theorem §3; $\Phi$ = sum of S5, S6 exponents. [chk] `check_defect.py` chk2: exact rational identity of every $dt$- and $dX_f$-coefficient, $U_a$, $\Phi$; $C^3$ chain + random graphs.

**S11** [chk] bulk: $V^a_f=\{v_*\}$, $X_f=0$, $\mu=0$:

$$
\bar J^{\rm hol}=t^{-1}B\Lambda^{-1}\lambda=y,\quad \bar J^{\rm real}=\mathrm i\,\bar w\ \Rightarrow\ \bar\psi^{\rm hol}=-\psi,\quad \bar\psi^{\rm real}=-\mathrm i\bar\psi^\mu,\quad \delta\psi\to-\delta\psi\ \Rightarrow\ \bigwedge_aG_a=(-1)^{nD}\prod_\mu G^\mu\wedge\prod_{i,r}\psi^i_r ,
$$

$$
\varsigma_{\rm fix}(-1)^{nD}=\varsigma^{\rm ext}\ \Rightarrow\ \varsigma_{\rm fix}\prod_aU^{-w_a}e^{\Phi}\bigwedge_aG_a=\varsigma^{\rm ext}\,\Omega^\kappa_\Gamma\quad(\text{s02 eq:Gmu, eq:Omega; reals first}),
$$

`pointwise.py`: exact equality with `htk.brute.density` ($T\le1$) and `htk.bulk_momentum.FourierBulkKernel` ($T=2$), 17 graphs $\times$ 3 rational points.

**S12** [drv] §4 degree count; $\iota_E$: $\iota_Edt_e=t_e$, $\iota_EdX_f=0$, $\sum_eC_{re}\bar J_et_e=(CB\bar X)_r=(CB_fX_f)_r$; $\iota_E\mathcal A_{rs}=-\tfrac12(dM_{rs}-dM_{sr})=0$. [chk] chk3: constant $X^a_f$ per direction: $\iota_E=0$ in 40/40; generic $X_f$ ($|V^a_f|\ge2$ somewhere): $\iota_E\neq0$ in 10/32.

**S13** [lit/open] $\mathcal K^{\rm def}$: exchange $\int_{\mathbb R^N_{>0}}\int_{X_b}=\int_{X_b}\int_{\mathbb R^N_{>0}}$ requires absolute convergence; not proved here.

Relation: `explore/line-defects/README.md` l.7–14 = S5 with $\mu=\lambda=0$ (mean $-L_{II}^{-1}L_{ID}Z_D$, covariance $L_{II}^{-1}$, Schur complement); `s06_locality.tex` eq:elimination = same $E$, Schur complement, $\lambda'=\lambda_{R'}+E^{\mathsf T}\lambda_\circ$ with $R'$ integrated later.

## 6. Not covered

1. Boundary vertices (half-space, Dirichlet/Neumann image propagators); defect-localized fields with their own propagators.
2. Convergence: $t_e\to0$ at defect vertices, $t\to\infty$, $\varepsilon\to0$, $L\to\infty$, Fubini (S13); no small-time extension $\mathcal K_\varepsilon$ at defects.
3. Vanishing theorems for $\mathcal K^{\rm def}$.
4. Integration of a vertex along a curve that is not a coordinate line (H4); curved defects enter only through fixed values $X_f$ and pull-back of $dX_f$.
5. Directions with $V^a_f=\emptyset$ other than the bulk gauge (root at $0$, balanced sources).
6. Edges without $P_e$ (H4); self-loops (H3).
