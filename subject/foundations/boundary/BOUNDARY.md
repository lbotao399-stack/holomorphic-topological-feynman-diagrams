# Boundary vertices: image-propagator representation

Status marks: [drv] derived here; [chk] machine check (file, function); [lit] imported.
Scripts in this folder: `halfspace.py` (direct half-line integration, route 1; unfolded full-line integration with arbitrary integer incidence, route 2), `check_boundary.py` (formula, checks), `s04_boundary.tex` (statements for `text/sections/s04_representation.tex`).
`../defects/posspace.py`, `../defects/check_defect.py` are imported unchanged (QI, exact determinants, exterior algebra, `finv`, `mat`, `pfaffian_wick`).
Run (from REPO, environment of `../defects/CONTROLS.md`, `PYTHONDONTWRITEBYTECODE=1`):
`python3 subject/atlas/guard.py --rss 2000 --wall 1200 -- python3 subject/foundations/boundary/check_boundary.py 48 9` → `check_boundary.log` (summary), `check_boundary_cases.log` (one line per random graph).

`check_boundary.log` (2026-12-14): chk1 8 mpmath quadratures on $[0,\infty)$, $[0,\infty)^2$, $[0,\infty)\times\mathbb R$, quarter plane (literal wedge, no unfolding), max $|{\rm diff}|/\max|{\rm value}|\le5.8\cdot10^{-14}$; parity-failure control: formula $0$, quadrature $0.4636$; chk2 48/48 random graphs route 1 $=$ route 2 $=$ formula exactly (29918 form terms, 649 $(U,\Phi)$ keys, 0 non-cancelling erf/endpoint keys); chk3 1565/1565 minors, rank criterion 150/150, Gram 123/123; chk4 48/48; chk5 all negative controls fail in every eligible case. 481.5 s, peak RSS 608 MB (quadrature cache; chk2–5 alone: 67 s, 64 MB).

## 0. Data

$$
\Gamma=(V,I),\quad e=(e(0)\to e(1)),\ e(0)\neq e(1),\quad N=|I|,\qquad
B^{\sigma}_{ev}=\delta_{v,e(0)}-\sigma_e\,\delta_{v,e(1)},\quad \sigma\in\{\pm1\}^I,\quad B^{+}=B .
$$

Directions $a=0,\dots,D-1$ as in `../defects/DEFECT.md` §0; $V=V^a_b\sqcup V^a_f$ per direction. Boundary directions

$$
\partial\subseteq\{a:\ \text{real}\},\qquad a\in\partial:\ \ u^a_v\in[0,\infty)\ (v\in V^a_b),\quad u^a_f\in\mathbb R\ \text{prescribed}\ (v\in V^a_f),\quad \eta^a\in\{\pm1\}^I\ \ (+1\ \text{Neumann},\ -1\ \text{Dirichlet}).
$$

Per-direction BC: $\eta^a_e\equiv\eta_a$. Real one-form heat kernel and propagator:

$$
P_t(x)=t^{-1/2}e^{-x^2/t}\Big(dx-\frac xt\,dt\Big),\qquad P_t(-x)=-P_t(x),
$$

$$
P_e=p^0_e\wedge p^1_e\wedge\dots\wedge p^{D-1}_e,\qquad
p^a_e=\begin{cases}
P_{t_e}\big(u^a_{e(0)}-u^a_{e(1)}\big)+\eta^a_e\,P_{t_e}\big(u^a_{e(0)}+u^a_{e(1)}\big)=\sum_{\sigma_e=\pm}\eta_e^{[\sigma_e=-1]}P_{t_e}\big((B^{\sigma}u^a)_e\big)&a\in\partial,\\
t_e^{-w_a}e^{-|X^a_e|^2/t_e}\,\theta^a_e&a\notin\partial .
\end{cases}
$$

$\partial=\emptyset$: $P_e$ of DEFECT.md §0. Spectator forms of the image term: $d(u_{e(0)}+u_{e(1)})$, i.e. $(B^\sigma_f\,du_f)_e=-\sigma_e\,du_{e(1)}$ for $e(1)\in V_f$.

Parity of an integrated boundary vertex and projected sources ($a\in\partial$, $v\in V^a_b$):

$$
\chi^a_v=(-1)^{|\{e:\ e(0)=v\}|}\prod_{e\ni v}\eta^a_e,\qquad
c^a_v=\tfrac12\big(e^{2i\kappa_vu^a_v}-\chi^a_v\,e^{-2i\kappa_vu^a_v}\big)=\begin{cases}\cos(2\kappa_vu^a_v)&\chi^a_v=-1\\ i\sin(2\kappa_vu^a_v)&\chi^a_v=+1\end{cases},\qquad
e^{\rm src}=\prod_{a\in\partial}\prod_{v\in V^a_b}c^a_v\cdot\prod_{a\notin\partial}(\text{DEFECT §0}).
$$

Dirichlet everywhere: $\chi_v=(-1)^{\rm in(v)}$; Neumann everywhere: $\chi_v=(-1)^{\rm out(v)}$.

Measure and fiber integral: $d\mu=\pi^{-1/2}du$ on $[0,\infty)$ and on $\mathbb R$ ($\int_{\mathbb R}e^{-u^2}d\mu=1$),

$$
\int_{X_b}f\,[dX^0_b]\cdots[dX^{D-1}_b]\wedge\omega:=\Big(\int_{\prod_a D_a}f\,\prod_{a,v}d\mu\Big)\,\omega,\qquad D_a=[0,\infty)^{V^a_b}\ (a\in\partial),\quad D_a=\mathbb R^{V^a_b}\ \text{or}\ \mathbb C^{V^a_b}\ (a\notin\partial).
$$

## 1. Hypotheses

$$
\text{(B1)}\quad \partial\subseteq\{\text{real directions}\};\ a\in\partial:\ \text{every }v\in V^a_b\text{ on }[0,\infty),\ \text{every edge carries }p^a_e\text{ with }\eta^a_e .
$$

$$
\text{(B2)}\quad a\in\partial:\ \text{sources }c^a_v\ \text{(parity-projected)};\qquad \text{plain integral }(\kappa^a=0):\ \ \chi^a_v=-1\ \ \forall v\in V^a_b .
$$

$$
\text{(H2)}\ t\in\mathbb R^I_{>0}\ \text{fixed};\qquad \text{(H3)}\ e(0)\neq e(1);\qquad u^a_f\in\mathbb R\ (\text{physical: }u^a_f\ge0).
$$

No invertibility hypothesis: DEFECT (H1) is replaced by the admissible set

$$
\Sigma=\big\{\sigma=(\sigma^a)_{a\in\partial}:\ A^\sigma_a:=\Lambda^{\sigma^a}_{V^a_bV^a_b}\succ0\ \ \forall a\big\},\qquad \Lambda^{\sigma}=B^{\sigma\mathsf T}t^{-1}B^{\sigma},\qquad \sigma^a\equiv+\ (a\notin\partial),
$$

$$
A^\sigma_a\succ0\iff\text{every connected component }K\text{ of }\Gamma\text{ with }K\cap V^a_f=\emptyset\text{ is }\sigma^a\text{-unbalanced (some cycle with }\textstyle\prod_{e}\sigma^a_e=-1).
$$

$a\notin\partial$: $\sigma^a=+$ is balanced, $A_a\succ0\iff$ DEFECT (H1); (H1) false in some $a\notin\partial$ $\Rightarrow$ $\Sigma=\emptyset$, both sides $0$. $a\in\partial$, $V^a_f=\emptyset$ allowed (half-space bulk, no root): only patterns with every component unbalanced contribute.

Convergence: absolute for fixed $t$ (S5).

## 2. Per-pattern data

$\sigma\in\Sigma$; DEFECT.md §2 with $B^a\to B^{\sigma^a}$ in every formula ($A^\sigma_a,E^\sigma_a,S^\sigma_a,\bar J^{a,\sigma},C^\sigma_a,M^\sigma_a,\bar\psi^{a,\sigma}_r,\mathcal A^{a,\sigma},G^\sigma_a,\Phi^\sigma$), $\bar J^{a,\sigma}=t^{-1}B^{\sigma}\bar X^{a,\sigma}$. Changed definitions:

$$
\epsilon^\sigma_a=\frac{\det\big(B^{\sigma\mathsf T}_bB^\sigma_b\big)}{\det\binom{B^{\sigma\mathsf T}_b}{C^\sigma_a}}\in\mathbb Q^\times,\qquad
U^\sigma_a=\prod_et_e\,\det A^\sigma_a=(\epsilon^\sigma_a)^2\det M^\sigma_a ,
$$

$$
\text{normalized }C^\sigma_a\ (\text{one row}\times\epsilon):\quad \epsilon^\sigma_a=1,\ U^\sigma_a=\det M^\sigma_a\ \ (m_a\ge1);\qquad m_a=0:\ \ \epsilon^\sigma_a=\det B^\sigma_b\in\{\pm2^j\},\ \ U^\sigma_a=(\det B^\sigma_b)^2 ,
$$

$$
w_\eta(\sigma)=\prod_{a\in\partial}\prod_{e:\ \sigma^a_e=-1}\eta^a_e\quad\big(\text{Dirichlet: }\textstyle\prod_e\sigma^a_e;\ \text{Neumann: }1\big),\qquad
k=\sum_{a\in\partial}|V^a_b|,\qquad
\varsigma^\sigma_{\rm fix}=(-1)^{\binom N2\binom D2+\sum_{a<a'}m_a|V^{a'}_b|}\prod_a\epsilon^\sigma_a .
$$

Real direction, any rational basis $C$: $\epsilon\,U^{-1/2}=\operatorname{sgn}(\epsilon)\,(\det M)^{-1/2}$.

## 3. Theorem

Under (B1), (B2), (H2), (H3):

$$
\boxed{\;\int_{X_b}\Big(\bigwedge_{e=0}^{N-1}P_e\Big)\,e^{\rm src}
=2^{-k}\sum_{\sigma\in\Sigma}w_\eta(\sigma)\,\varsigma^\sigma_{\rm fix}\,\prod_a\big(U^\sigma_a\big)^{-w_a}\;e^{\Phi^\sigma}\;G^\sigma_0\wedge G^\sigma_1\wedge\dots\wedge G^\sigma_{D-1}\;}
$$

Plain integral: $\kappa^a=0$ and $\chi^a_v=-1$ for all $a\in\partial$, $v\in V^a_b$ $\Rightarrow$ $e^{\rm src}_{a\in\partial}=1$. Polynomial vertex numerators ($a\in\partial$): $(2i)^{-n}\partial^n_{\kappa_v}c^a_v\big|_{\kappa=0}=\tfrac12\big(1-\chi^a_v(-1)^n\big)u_v^n$, i.e. $u_v^n$ for $(-1)^n=-\chi^a_v$, $0$ otherwise; same derivative of the right-hand side.

## 4. Degree count

$$
\deg G^\sigma_a=m_a=N-|V^a_b|\quad(\text{independent of }\sigma),\qquad
\deg_{dt}=N:\ \ \deg_{dX_f}=(D-1)N-\sum_a|V^a_b| ,
$$

identical to DEFECT §4. $a\in\partial$, $V^a_f=\emptyset$, $\Gamma$ connected: $m_a=N-|V|=n-1$ (one less than the rooted bulk direction).

## 5. Proof chain

**S1** [lit] $P_t$, $\theta$, measure: DEFECT S1 (`code/htk/CONVENTIONS.md` §4). Image factor $P(u_{e(0)}-u_{e(1)})\pm P(u_{e(0)}+u_{e(1)})$: task setting; $P_t(-x)=-P_t(x)$ [drv].

**S2** [drv] image expansion, per $a\in\partial$ (scalars commute; each $p^a_e$ is one 1-form slot):

$$
\bigwedge_eP_e=\sum_{\sigma}w_\eta(\sigma)\bigwedge_eP^\sigma_e,\qquad P^\sigma_e=\text{DEFECT }P_e\text{ with }B^a\to B^{\sigma^a}.
$$

[chk] `halfspace.literal_top` (route 1 starts from the literal expansion); `check_boundary.literal_top_multi` (chk1).

**S3** [drv] reflection $R_v:u^a_v\mapsto-u^a_v$ ($v\in V^a_b$), $\sigma'_e=-\sigma_e$ for $e\ni v$, $\sigma'_e=\sigma_e$ otherwise:

$$
(B^\sigma R_vu)_e=\begin{cases}-(B^{\sigma'}u)_e&v=e(0)\\ (B^{\sigma'}u)_e&v=e(1)\\ (B^\sigma u)_e&v\notin e\end{cases}
\ \Rightarrow\ R_v^*P_{t_e}\big((B^\sigma u)_e\big)=(-1)^{[v=e(0)]}P_{t_e}\big((B^{\sigma'}u)_e\big),\qquad w_\eta(\sigma')=w_\eta(\sigma)\prod_{e\ni v}\eta^a_e ,
$$

$$
R_v^*\Big(\sum_\sigma w_\eta(\sigma)\bigwedge_eP^\sigma_e\Big)=\chi^a_v\sum_\sigma w_\eta(\sigma)\bigwedge_eP^\sigma_e .
$$

**S4** [drv] top coefficient: $\bigwedge_eP_e=\sum_\omega f_\omega\,[dX^0_b]\cdots[dX^{D-1}_b]\wedge\omega+(\text{lower in }dX_b)$, $\omega$ monomials in $dt$, $dX_f$:

$$
R_v^*[du^a_b]=-[du^a_b],\quad R_v^*\omega=\omega\ \Rightarrow\ f_\omega\circ R_v=-\chi^a_v\,f_\omega;\qquad c^a_v\circ R_v=-\chi^a_v\,c^a_v\ \Rightarrow\ f_\omega\,c^a_v\ \text{even in }u^a_v .
$$

Orientation enters only through $R_v^*[du^a_b]=-[du^a_b]$; the unfolding below is on the scalar integrand $f_\omega$ (Lebesgue measure).

**S5** [drv] unfolding, per $a\in\partial$ (other variables spectators):

$$
\prod_{v}c^a_v=2^{-|V^a_b|}\sum_{\rho\in\{\pm\}^{V^a_b}}\prod_{\rho_v=-1}(-\chi^a_v)\,e^{2i(\rho\kappa)^{\mathsf T}u},\qquad f_\omega(\rho u)=\prod_{\rho_v=-1}(-\chi^a_v)\,f_\omega(u),
$$

$$
\int_{[0,\infty)^{V^a_b}}f_\omega\prod_vc^a_v\,d\mu=2^{-|V^a_b|}\int_{\mathbb R^{V^a_b}}f_\omega\prod_vc^a_v\,d\mu=2^{-|V^a_b|}\int_{\mathbb R^{V^a_b}}f_\omega\,e^{2i\kappa^{\mathsf T}u^a_b}\,d\mu .
$$

Absolute convergence: $f_\omega=\sum_\sigma w_\eta(\sigma)f^\sigma_\omega$, $f^\sigma_\omega=(\text{polynomial})\,e^{-u_b^{\mathsf T}A^\sigma u_b+\dots}$ with $A^\sigma\succ0$ or $f^\sigma_\omega\equiv0$ (S6).
[chk] route 1 (`halfspace.halfline_direction`): $\int_0^\infty$ of every term computed exactly as $\tfrac12(\text{full line})+(\text{erf part})+(\text{endpoint part})$; erf and endpoint parts cancel exactly (0 non-cancelling keys, chk2); parity rule without $(-1)^{\rm out}$ or plain sources: non-cancelling keys (chk5).

**S6** [drv] rank: $\ker B^\sigma_b=\{x\in\mathbb R^{V_b}:\ x_{e(0)}=\sigma_ex_{e(1)}\ \forall e,\ x|_{V_f}=0\}$; nonzero $\iff$ some component $K$, $K\cap V_f=\emptyset$, $\sigma$-balanced ($x=$ switching function $\zeta$, $\sigma_e=\zeta_{e(0)}\zeta_{e(1)}$ on $K$). Then every maximal minor $\det B^\sigma[S^c,V_b]=0$ and

$$
\Big(\bigwedge_e\theta^\sigma_e\Big)_{{\rm top}\ dX_b}=\sum_{|S|=m}\pm\det B^\sigma[S^c,V_b]\,\bigwedge_{e\in S}(\dots)\equiv0 ;\qquad \text{otherwise }A^\sigma=B^{\sigma\mathsf T}_bt^{-1}B^\sigma_b\succ0 .
$$

[chk] `check_boundary.chk3` rank criterion (balanced-component search vs $\det B^{\sigma\mathsf T}_bB^\sigma_b$); `halfspace.full_direction` returns None, `formula_direction` returns None, `literal_top` returns 0 consistently (chk2).

**S7** [drv] DEFECT S3 without unimodularity: $G=\binom{B^{\mathsf T}_b}{C}$, rows of $C$ a basis of $\ker B_b^{\mathsf T}$:

$$
GG^{\mathsf T}=\begin{pmatrix}B_b^{\mathsf T}B_b&0\\0&CC^{\mathsf T}\end{pmatrix}\ \Rightarrow\ (\det G)^2=\det(B_b^{\mathsf T}B_b)\det(CC^{\mathsf T})\neq0 ,
$$

$$
\bigwedge_e\theta_e=(\det G)^{-1}\bigwedge_{\rm rows}(G\theta)\ \Rightarrow\ \Big(\bigwedge_e\theta_e\Big)_{{\rm top}\ dX_b}=\frac{\det(B_b^{\mathsf T}B_b)}{\det G}\,[dX_b]\wedge\bigwedge_r\psi_r=\epsilon\,[dX_b]\wedge\bigwedge_r\psi_r,\qquad \epsilon^2=\frac{\det B_b^{\mathsf T}B_b}{\det CC^{\mathsf T}} .
$$

DEFECT S3 step $|\det G|=\det B_b^{\mathsf T}B_b$ (via $\det P=\pm1$) fails for $\sigma$ with $c(S)\ge1$ (S10). [chk] `formula_direction` asserts the Gram identity for every pattern; chk3 Gram count; chk5 "unimodular normalization" fails.

**S8** [drv] DEFECT S5–S8 verbatim (only $A\succ0$, $CB_b=0$ used):

$$
\langle u_b\rangle=A^{-1}(i\kappa)+Eu_f,\quad \operatorname{Cov}u_b=\tfrac12A^{-1};\qquad \Pi_1=t^{-\frac12}B_bA^{-1}B_b^{\mathsf T}t^{-\frac12},\ \ \Pi_2=t^{\frac12}C^{\mathsf T}M^{-1}Ct^{\frac12},\ \ \Pi_1\Pi_2=0,\ \ \operatorname{rk}\Pi_1+\operatorname{rk}\Pi_2=N ,
$$

$$
\operatorname{Cov}(J)=\tfrac12\big(t^{-1}-C^{\mathsf T}M^{-1}C\big),\qquad \langle\delta\psi_r\delta\psi_s\rangle=-\tfrac12\big(dM\,M^{-1}\wedge dM\big)_{rs},\qquad \text{Isserlis}\Rightarrow G^\sigma_a .
$$

[chk] chk2: route 2 (`halfspace.full_direction`: edge-space hafnians, incidence minors $\det B^\sigma[S^c,V_b]$, no $C$) $=$ formula.

**S9** [drv] normalization, $K=(B_b,\ tC^{\mathsf T})$:

$$
GK=\begin{pmatrix}B_b^{\mathsf T}B_b&B_b^{\mathsf T}tC^{\mathsf T}\\0&M\end{pmatrix},\qquad K^{\mathsf T}t^{-1}K=\begin{pmatrix}A&0\\0&M\end{pmatrix}
\ \Rightarrow\ \det G\det K=\det(B_b^{\mathsf T}B_b)\det M,\quad (\det K)^2=\prod_et_e\det A\det M ,
$$

$$
\epsilon^2\det M=\prod_et_e\det A=U,\qquad \epsilon\,\prod_et_e^{-w}(\det A)^{-w}=\epsilon\,U^{-w}\quad(w=\tfrac12\ \text{real, S8}).
$$

Basis change $C\to QC$: $\epsilon\to\epsilon/\det Q$, $G^\sigma_a\to\det Q\,G^\sigma_a$, $U$ fixed. [chk] `formula_direction` asserts $\det(CtC^{\mathsf T})=\prod_et_e\det A$ after normalization; route 1/route 2 keys $U=\prod_et_e\prod(\text{pivots})$ equal the formula keys exactly (chk2).

**S10** [lit] (signed-graph matrix-tree theorem, Zaslavsky, Discrete Appl. Math. 4 (1982) 47–74; Chaiken, SIAM J. Alg. Disc. Meth. 3 (1982) 319–329) + [drv] Cauchy–Binet:

$$
U^\sigma=\sum_{S\subseteq I,\ |S|=|V_b|}\det B^\sigma[S,V_b]^2\prod_{e\notin S}t_e=\sum_{S\ \rm essential}4^{c(S)}\prod_{e\notin S}t_e ,
$$

$S$ essential: every component of $(V_b,S)$, edges to $V_f$ counted as half-edges, is a tree plus one half-edge, or a tree plus one edge closing a cycle with $\prod\sigma_e=-1$; $c(S)$ = number of the latter; $|\det B^\sigma[S,V_b]|=2^{c(S)}$, else $0$. Unimodular ($|\det G|=\det B_b^{\mathsf T}B_b$ for the integer cycle basis) for all patterns $\iff$ no essential $S$ with $c(S)\ge1$. [chk] chk3 (combinatorial prediction vs exact minors).

**S11** [drv] reordering: DEFECT S2, S4 unchanged (every $p^a_e$ term is one 1-form in slot $a$; $\deg\Psi^\sigma_a=m_a$ independent of $\sigma$). [chk] chk1 q4, q5: literal wedge over two directions on $[0,\infty)\times\mathbb R$ and $[0,\infty)^2$.

**S12** [drv] S2–S11 $\Rightarrow$ §3. [chk] chk2 (exact), chk1 (quadrature).

**S13** [drv] specializations.

(i) $\partial=\emptyset$: $k=0$, $\Sigma=\{+\}$ under (H1), $w_\eta=1$, $\epsilon_a=\pm1$, $U_a=\det M_a$: §3 = DEFECT §3 = s04 eq:fixed.

(ii) Edge reversal, $\bar e=(e(1)\to e(0))$:

$$
P(u_w-u_v)+\eta'P(u_w+u_v)=-\big(P(u_v-u_w)-\eta'P(u_v+u_w)\big)\ \Rightarrow\ (\bar e,\ \eta'=-\eta_e)\ \text{gives}\ (-1)^D\,P_e;\qquad \chi^a_v\ \text{invariant}.
$$

$\eta^a_e$ is a property of the oriented edge; Neumann on $e$ equals Dirichlet on $\bar e$ up to $(-1)$. Each $p^a_e$ is even at one end, odd at the other ($R_{e(0)}$: $-\eta$, $R_{e(1)}$: $+\eta$). [chk] chk4.

(iii) Fixed vertex on the boundary, $u^a_f=0$, $f=e(1)$: $(B^+u)_e=(B^-u)_e$,

$$
\text{Dirichlet: }p^a_e=-2t_e^{-1/2}e^{-u_v^2/t_e}\,du_f,\qquad \text{Neumann: }p^a_e=2t_e^{-1/2}e^{-u_v^2/t_e}\Big(du_v-\frac{u_v}{t_e}dt_e\Big) ;
$$

$f=e(0)$: Dirichlet and Neumann exchanged up to sign (ii). [chk] random graphs with $u^a_f=0$ in chk2.

(iv) Line defects: along $a\in\partial$ ending on the boundary: $v\in V^a_b$, $v\in V^{a'}_f$ ($X=0$) for $a'\neq a$; parallel to the boundary at height $h$: $v\in V^a_f$, $u^a_v=h$.

(v) No fixed vertex in $a\in\partial$: half-space bubble $0\to1\to0$, $D=1$ (`s04_boundary.tex` calc:bdry):

$$
\Sigma=\{(+,-),(-,+)\},\quad \epsilon^\sigma=\det B^\sigma=2,\quad U^\sigma=4,\quad
\int_{[0,\infty)^2}=\frac\eta4\Big[e^{-\frac14(t_0(\kappa_0-\kappa_1)^2+t_1(\kappa_0+\kappa_1)^2)}+e^{-\frac14(t_0(\kappa_0+\kappa_1)^2+t_1(\kappa_0-\kappa_1)^2)}\Big]\overset{\kappa=0}=\frac\eta2 .
$$

[chk] chk1 q3.

(vi) Plain integral at an odd vertex ($\chi^a_v=+1$, $\kappa=0$): $f_\omega$ odd in $u_v$, formula $=0$, $\int_0^\infty f_\omega\,d\mu\neq0$ (erf terms). [chk] chk1 last line.

## 6. Checks

Route 1 one-variable identity [drv] ($\beta=b/2a$; complex $b$ by analyticity):

$$
\int_0^\infty u^ne^{-au^2+bu}\frac{du}{\sqrt\pi}=\tfrac12a^{-1/2}e^{b^2/4a}g_n(\beta)\big(1+\operatorname{erf}(\beta\sqrt a)\big)+\pi^{-1/2}h_n(\beta),
$$

$$
g_n=\sum_{j\ \rm even}\binom nj\frac{(j-1)!!}{(2a)^{j/2}}\beta^{n-j},\qquad h_n=\sum_{j=0}^n\binom nj\beta^{n-j}r_j,\qquad r_0=0,\quad r_j=\frac{(-1)^{j+1}\beta^{j-1}+(j-1)\,r_{j-2}}{2a} .
$$

Erf parts keyed by $(\pm\beta,a,\text{completed square})$ with $\operatorname{erf}(-x)=-\operatorname{erf}x$; endpoint parts keyed by the exponent at $u=0$; both sums must vanish after each vertex; the $\tfrac12$(full line) parts are carried to the next vertex. Route 1 uses none of S3–S10, $C$, $\epsilon$, $\Sigma$; shared with the formula: the S11 reordering sign (checked literally in chk1 q4, q5) and, for directions $a\notin\partial$, the DEFECT engine (`full_direction` = posspace construction).

| chk | content | result (`check_boundary.log`) |
|---|---|---|
| 1 | q1 N/D: $0\to1\to2$, $u_1\in[0,\infty)$, $m=1$, all 4 coefficients | $3.9\cdot10^{-16}$ |
| 1 | q2 N/D: $m=2$, $u_1,u_2\in[0,\infty)$, 13 coefficients; N: $\chi_1=+1$ ($i\sin$ source), $\chi_2=-1$ | $4.3\cdot10^{-14}$, $5.8\cdot10^{-14}$ |
| 1 | q3 N/D: bubble $0\to1\to0$, $V_f=\emptyset$, $\det B^\sigma=2$ | $4.2\cdot10^{-24}$ |
| 1 | q4: $D=2$, boundary (Dirichlet) $\times$ full line, literal two-direction wedge (S11) | $5.1\cdot10^{-16}$ |
| 1 | q5: corner $[0,\infty)^2$, per-edge BC $(-,+)$, fixed vertex on $u=0$, odd vertex | $3.3\cdot10^{-16}$ |
| 1 | parity failure: $0\to1\leftarrow2$, Neumann, $\chi_1=+1$, no source | formula $0$; quadrature $(0.0533,0.0533,0.3889,-0.4636)$ |
| 2 | random graphs: $2\le|V|\le5$, $N\le6$, $D\le3$; route 1 $=$ formula, route 2 $=$ formula, all $dt$, $dX_f$ coefficients, $U^\sigma_a$, $\Phi^\sigma$ | 48/48, 48/48; Neumann 21, Dirichlet 21, per-edge mixed 10, odd vertex 37, corners 6, hol 9, $V^a_f=\emptyset$ 18, $u_f=0$ 11, $m_a=0$ 9, non-unimodular pattern 19 |
| 2 | draws with formula $=0$ (route 1 $=0$ asserted) | 52 (not counted) |
| 3 | $|\det B^\sigma[S,V_b]|$ vs combinatorial $2^{c(S)}$/0; rank criterion (S6); Gram identity (S7) | 1565/1565 (146 with $|\det|\ge2$); 150/150; 123/123, $|\det G|\neq\det B_b^{\mathsf T}B_b$ in 28 |
| 4 | edge reversal $(\bar e,-\eta_e)$: total $\times(-1)^D$ | 48/48 |
| 5 | BC weight swapped in the first boundary direction | fails 48/48 |
| 5 | DEFECT normalization ($\epsilon=\pm1$, $U=\det CtC^{\mathsf T}$, integer $C$) | fails 19/19 (cases with non-unimodular pattern) |
| 5 | parity rule $\chi'_v=\prod_{e\ni v}\eta_e$ (no $(-1)^{\rm out}$) in the source projection | fails 35/35 (non-cancelling erf/endpoint keys) |
| 5 | plain sources $e^{2i\kappa u}$ | fails 47/47 (cases with $\kappa\neq0$ or odd vertex) |
| 5 | missing $2^{-k}$ | fails 48/48 |

## 7. Not covered

1. Plain (unprojected) sources $e^{2i\kappa u}$ in $a\in\partial$, and $\kappa=0$ at odd vertices ($\chi^a_v=+1$): the half-line integral contains erf / Owen-type terms; no Gaussian closed form (chk1 last line, chk5).
2. Integrated vertices on the full line in a boundary direction (all edges with image factors): $\int_{\mathbb R}=(1-\chi^a_v)\int_{[0,\infty)}$ only at $\kappa_v=0$; with sources not covered.
3. Boundaries in holomorphic directions (half-planes, reflections $z\mapsto\bar z$); non-orthogonal or curved boundaries; corners only as products of real half-lines.
4. Boundary conditions on individual form components (mixed absolute/relative per component), boundary-localized fields with their own propagators, boundary interaction vertices with a boundary measure (vertices on $u=0$ enter only as fixed vertices, S13 (iii)).
5. Self-loops: direct term $\theta^a_e=0$, image term $P(2u_v)$; excluded by (H3).
6. Schwinger integration: $t_e\to0$ at boundary vertices, $t\to\infty$, Fubini $\int_{\mathbb R^N_{>0}}\int_{X_b}$ (DEFECT S13), basicness $\iota_E$ (DEFECT S12 not examined for image patterns), vanishing theorems.
7. Hol directions with $V^a_f=\emptyset$ and real non-boundary directions without fixed vertices beyond the bulk gauge (as DEFECT §6.5).
