# Graph-level quadratic identity and $\mathbf Q^2=0$, uniform in $(H,T)$, $T\le1$

Conventions: `code/htk/CONVENTIONS.md`, s02 (`subject/foundations/text/sections/s02_definitions.tex`). Root $v_*$ = last vertex, $B_{ev}=\delta_{v,e(0)}-\delta_{v,e(1)}$, $\det\binom{B^{\mathsf T}}{C}>0$, $\R P^{N-1}_{>0}$ oriented by $\iota_E\bigwedge_e dt_e$, $\kappa=0$, $L=\infty$, $D=H+T$.

## 0. Statement

Composite graph $G$: connected, rooted,
$$N=Dn+2,\qquad |V|=(D-1)n+3,\qquad D\,\ell(S)\le|S|-1\quad(\varnothing\ne S\subsetneq I).$$
Saturated faces:
$$\mathcal A(G)=\{A\subsetneq I:\ A\ne\varnothing\ \text{connected, vertex-induced},\ |A|=D\ell(A)+1\}.$$
Pieces: $G_A$ on $V_A$ (label order, root $r_A=\max V_A$, edges in $G$ order); $G/A$ on $(V\setminus V_A)\cup\{r_A\}$ (label order, $V_A\mapsto r_A$, edges $I\setminus A$ in $G$ order).
Sources:
$$\lambda^A_v=\lambda_v-\sum_{f\notin A}B_{fv}\,y^{G/A}_f\ (v\in V_A\setminus r_A),\qquad \lambda^{G/A}_{r_A}=\sum_{v\in V_A}\lambda_v .$$
Composition ($y^{G/A}_f$-monomials of $\mathcal K_A(\lambda^A;m_A)$ become insertions on $G/A$):
$$\mathcal K_{G/A}[\mathcal K_A](\lambda;m)=\int_{\R P_{>0}}\prod_{f\notin A}(y_f)^{m_f}\,\mathcal K_A(\lambda^A;m_A)\,\Omega_{G/A}.$$
Signs: $\varepsilon_A=\operatorname{sgn}(A,I\setminus A)$ (edge shuffle); $\pi_V=\operatorname{sgn}\big(V_A\setminus r_A,\ (V\setminus V_A\cup r_A)\setminus v_*\big)$ (non-root vertex shuffle); $\chi_X=\operatorname{sgn}\det B_X^{\mathsf T}$ for a tree $X$, $\chi_X=1$ for $n(X)\ge1$.

**Theorem A.** $T\in\{0,1\}$, $H\ge0$, every composite $G$, all $\lambda$, $m$:
$$\boxed{\sum_{A\in\mathcal A(G)} s_A\,\mathcal K_{G/A}[\mathcal K_A]=0,\qquad s_A=\varepsilon_A^{D+1}\,\pi_V^{D}\,(\chi_A\chi_{G/A})^D\,(-1)^{\binom H2\ell(A)(n-\ell(A))}}$$
Normalized kernel $\hat{\mathcal K}_\Gamma=(-1)^{\binom H2\binom n2}\chi_\Gamma^D\mathcal K_\Gamma$ ($\binom n2-\binom\ell2-\binom{n-\ell}2=\ell(n-\ell)$):
$$\sum_{A\in\mathcal A(G)}\varepsilon_A^{D+1}\pi_V^D\,\hat{\mathcal K}_{G/A}[\hat{\mathcal K}_A]=0 .$$
Physical normalization (Axiom origin) $\mathcal F_\Gamma=(-1)^{n(n+1)/2}c^n\mathcal K_\Gamma$: sign $(-1)^{(\binom H2+1)\ell(n-\ell)}$ in place of $(-1)^{\binom H2\ell(n-\ell)}$; trivial for $H\equiv2,3\ (4)$; at $T=1$ only even $\ell$, $n-\ell$ contribute, so trivial for all $H$.

Face classes: $v_*\in V_A$ ($\{\mathcal I^{a},\{\mathcal I^{b},\mathcal O\}\}$, i.e. $Q_aQ_b$); $v_*\notin V_A$ ($\{\mathcal I^{a},\{\mathcal I^{k}\},\mathcal O\}$, QME insertion).

**Corollary B.** Hypotheses: (P1) every contracted letter pair has parity $D+1$; (P2) every vertex weight on superspace (odd coordinates $d\bar z^i$, $dx^\mu$) has parity $D$ (even action, odd BV pairing). Brackets $\{\Phi_1,\dots,\Phi_k,\mathcal O\}^{(n)}$ from Axiom origin with $k=k_n:=(D-1)n+1$ inputs. Then the quadratic $L_\infty$ identities (s09 Axiom `ax:linf`) hold for $T\in\{0,1\}$, all $H$, and with
$$\mathbf Q=\sum_n\hbar^nQ_n,\qquad Q_n\mathcal O=\frac1{k_n!}\{\mathcal I^{k_n},\mathcal O\}^{(n)},\qquad \sum_n\frac{\hbar^n}{(k_n+1)!}\{\mathcal I^{k_n+1}\}^{(n)}=0\ \text{(QME)}$$
one has $\sum_{a+b=n}Q_aQ_b=0$.

## 1. Proof chain

| # | step | status | pointer |
|---|---|---|---|
| 1.1 | $\iota_E\Omega=0$, $L_E\Omega=0$: $\iota_E\psi^i_r=\sum_eC_{re}t_ey^i_e=0$ (KVL), $\iota_EdM=M\Rightarrow\iota_EA=0$, weights $U^{-H-T/2}\sim c^{-n(H+T/2)}$, $\Pf A\sim c^{n/2}$, $\psi\sim c$ | [drv] [chk] | `check_closed.py` (ii) |
| 1.2 | $T=0$: $y=y_\tau+C^{\mathsf T}J$, $J=-M^{-1}Cty_\tau$, $dJ=-M^{-1}\psi$, so $U^{-H}\prod_{i,r}\psi^i_r=(-1)^{nH}\bigwedge_{i,r}dJ^i_r$; closed | [drv] [chk] | (ii) 67/67 |
| 1.3 | $T=1$: $\rho_n=U^{-1/2}\Pf A$ = Euler form of $E_t=\operatorname{im}(t^{1/2}C^{\mathsf T})$ (projection connection), closed | [lit] Chern–Weil, [chk] | (ii) |
| 1.4 | $dy^i_e=\sum_rC_{re}dJ^i_r\Rightarrow dy\wedge\Omega=0\Rightarrow d(e^{-\sum y\cdot z}\Omega)=0$ | [drv] [chk] | (ii) 67/67 |
| 1.5 | $\kappa\ne0$: $L_E\Omega^\kappa=\sum_j(j/2-P)\Omega^\kappa_j$, $d\Omega^\kappa\ne0$; theorem taken at $\kappa=0$; $\kappa$-independence of the local kernel imported | [drv] [chk] [lit] s04 Thm `thm:uv` | (iii) 10/10 |
| 2.1 | composites locally admissible: $\ell(S)\le\ell_A(S\cap A)+\ell_{G/A}(S\setminus A)$ (supermodularity of nullity) $\Rightarrow D\ell(S)\le|S|-1$ | [drv] | — |
| 2.2 | permutohedral (Hepp) compactification $P_G$, facets $F_A\cong P_A\times P_{I\setminus A}$ ($\varnothing\ne A\subsetneq I$); sector coordinates: $y,J$ = polynomial$/\tilde U$, $\tilde U(0)=1$; $\Pi=t^{1/2}C^{\mathsf T}M^{-1}Ct^{1/2}$ smooth in $u=\sqrt x$; $\Omega_G$ smooth on $P_G$ | [drv] | s04 eq. `sector` |
| 2.3 | $t_A=d\,s_A$: $\iota_E\bigwedge dt=\varepsilon_A(-1)^{|A|}d^{|A|-1}dd\wedge\omega_A\wedge\omega_{I\setminus A}$, outward normal $-\partial_d$: $o_A=\varepsilon_A(-1)^{|A|+1}$ | [drv] [chk] via `no_orient` | `check_quadratic.py` |
| 2.4 | Stokes: $0=\int_{P_G}d(e^{-y\cdot z}\Omega_G)=\sum_Ao_A\int_{F_A}e^{-y\cdot z}\Omega_G$; $t_e\to\infty$ faces are $F_A$ with $A\supset I\setminus\{e\}$; no heat-boundary terms at $L=\infty$ | [drv] | — |
| 3.1 | $d\to0$: $y_f\to y^{G/A}_f$, $y_e\to y^A_e(s;\lambda^A)$ | [drv] [lit] s06 Lemma `lem:elimination` | `check_faces.py` |
| 3.2 | adapted lattice basis ($A$-cycles, lifts of $G/A$-cycles; unimodular): $U_G=d^{\ell}(U_AU_{G/A}+O(d))$ | [drv] [chk] | 606/606 |
| 3.3 | $T=0$: $\Omega_G|_{F_A}=\pm\bigwedge dJ^A(s;\lambda^A)\wedge\bigwedge dJ^{G/A}$; $\Omega_{G/A}$ top on $P_{I\setminus A}$ kills $t_{\rm out}$-legs of $dJ^A$ | [drv] [chk] | 86 faces |
| 3.4 | $T=1$: $E_t\to E^A\oplus E^{G/A}$ (angle $O(d^{1/2})$), $\rho_n\to\rho_\ell\wedge\rho_{n-\ell}$; odd $\ell$: $\rho_\ell=0$ | [drv] [chk] | 49 faces |
| 3.5 | sign: $\sigma_A=(-1)^{\binom H2\ell(n-\ell)}[\varepsilon_A\pi_V(-1)^{\ell(|V_{G/A}|-1)}\chi_A\chi_{G/A}]^D$; $\binom H2\ell(n-\ell)$ = reordering $(i\ \text{outer},r\ \text{inner})\to(A\text{-block},G/A\text{-block})$; bracket = $\operatorname{sgn}\det\binom{B^{\mathsf T}}{\tilde C}$ (rows shuffled, Schur complement $\det(G_O+G_p)/\det G_O>0$), basis rule $(\det)^D$ | [drv] [chk] | 135/135, 0 mismatches |
| 3.6 | vanishing faces: disconnected $A$ ($c\ge2$ components: basic for $(\R_{>0})^c$, degree $|A|-1>|A|-c$); non-saturated (degree of $\Omega_{G/A}$ exceeds $\dim P_{I\setminus A}$); non-induced (tadpole: $y=0$, zero row of $A$) | [drv] [chk] | 932/932, 228/228 |
| 3.7 | non-admissible piece ($A\subset B$ both saturated) $\Rightarrow\Omega\equiv0$. $T=0$: cycles of over-saturated $S'$ give $f\bigwedge_{S'}dt$ with $\iota_{E_{S'}}\psi^i_r=0$ (KVL) $\Rightarrow f=0$ | $T=0$ [drv] [chk]; $T=1$ [chk] only | 1906 ($T=0$), 754 ($T=1$) |
| 4.1 | $s_A=o_A\sigma_A$, with $|A|=D\ell+1$, $|V_{G/A}|=(D-1)(n-\ell)+2$: $(-1)^{|A|+1+D\ell(|V_{G/A}|-1)}=1$; Fubini; $\mathcal K_A(\lambda^A)$ polynomial in $y^{G/A}$ $\Rightarrow$ Theorem A | [drv] [chk] | 474/474 |
| 5.1 | ordered Wick weight $W_\Gamma\hat{\mathcal K}_\Gamma$ label-independent: edges $\operatorname{sgn}^{D+1}$ (P1), non-root vertices $\operatorname{sgn}^D$ (P2); $W_G=\varepsilon_A^{D+1}\pi_V^D\,W_{G/A}\circ_{r_A}W_A$ absorbs $s_A$ | [drv] | — |
| 5.2 | ordered/labelled counting $\frac1{N!}\binom N{|A|}=\frac1{|A|!\,(N-|A|)!}$; $\lambda^A$ = Leibniz distribution of the outer momentum at $r_A$ | [drv] [lit] Axiom origin | — |
| 5.3 | quadratic identity + QME $\Rightarrow\mathbf Q^2=0$ | [lit] LLC Lemma b-00452, eqs. 2-46, 2-48 | `sources/LLC_main.tex` |

Uniform: 1.1–1.2, 1.4, 2.1–2.4, 3.1–3.3, 3.5–3.6, 4.1, 5.1–5.2 (all $H$; $T\in\{0,1\}$; any interaction).
Imported: Chern–Weil (1.3), s04 Thm `thm:uv` (1.5), Axiom origin (5.2), LLC algebra (5.3).
$T\ge2$: s05 Cor `cor:vanishing` leaves $n=0$ only; rows $(0,2)$, $(1,2)$, $n=0$ in `check_quadratic.log`.

## 2. Checks

Run from REPO: `python3 subject/atlas/guard.py --rss 2000 --wall 1200 -- python3 subject/foundations/bv/<script>.py`.

| script | content | result | runtime, peak RSS |
|---|---|---|---|
| `check_closed.py` | (i) forms = `htk.brute.density`; (ii) $\iota_E\Omega$, $d\Omega$, $dy\wedge\Omega$ exact at rational points, $(H,T)\in\{(1,0),(2,0),(3,0),(0,1),(1,1),(2,1)\}$; (iii) $\kappa\ne0$ | 16/16; 67/67 (48 nonzero); neg. control (drop $U^{-1/2}$) fails 6/6; 10/10, $d\Omega^\kappa\ne0$ 10/10 | 5.1 s, 95 MB |
| `check_faces.py` | exact limits in $\Q(d)$ on composites, all components $dt_{S_{\rm in}}\wedge dt_{S_{\rm out}}$ (14201) | saturated: 135 sign-matched, 0 mismatches, 244 both sides 0; $U$ factorization 606/606; non-saturated $\to0$ 932/932; disconnected/non-induced $\to0$ 228/228 | 49.2 s, 94 MB |
| `check_quadratic.py` | Theorem A with `htk.kernel_exact` (symbolic $\lambda^A$, then $y^{G/A}$-monomials as insertions), random labels/orientations/edge order, $z=0$ and random insertion words | 474/474 evaluations, 237 graphs, 435 with $\ge2$ nonzero faces, 1198 nonzero faces (Q$_a$Q$_b$-type and QME-type both present) | 119.5 s, 216 MB |

Graph sets in `check_quadratic.py`: $(1,0)$ $n\le3$; $(2,0)$ $n\le3$; $(3,0)$ $n\le2$; $(0,1)$ $n=0,2,4$; $(1,1)$, $(2,1)$ $n=0,2$ (odd $n$ at $T=1$: every term has an odd-loop factor, $\rho_{\rm odd}=0$).

Negative controls (`check_quadratic.log`; fail / variants flipping a proper subset of the nonzero faces):
one face flipped 435/435; without $(-1)^{\binom H2\ell(n-\ell)}$ 22/22; without $\varepsilon_A^{D+1}$ 174/174; without $\pi_V^D$ 193/193; without $\chi$ 113/113; without $(-1)^{|A|+1}$ 48/48. Variants that only flip the global sign (10, 2, 12, 56, 10 cases) are not tests and are listed separately.

Skipped: $(2,0)$, $n=3$, 23 graphs (46 evaluations) with a non-series-parallel piece (outside `kernel_exact`).

## 3. Not covered

1. Step 3.7 at $T=1$: $\Omega\equiv0$ for non-admissible pieces is checked (754 pieces, 3 exact points each), not derived.
2. Corollary B: steps 5.1–5.2 derived, not checked on an operator-level example here; (P1), (P2) are hypotheses on the field content.
3. Axiom origin (position space $\to\mathcal K_\Gamma$, $(-1)^{n(n+1)/2}c^n$) and s04 Thm `thm:uv` ($\kappa$, $\varepsilon\downarrow0$) imported.
4. Finite $L$: heat-boundary faces $t_e=L$ (effective QME at scale $L$) not treated.
5. s09 Def `def:Q` uses $(n+1)!$ and $n+1$ entries, i.e. $k_n$ at $D=2$; general $k_n=(D-1)n+1$ ($D=1$: $k_n=1$).
6. Tree convention inside `htk` is split: `brute.density` gives $\Omega_{\rm tree}=1$, the reduced route of `kernel_exact` gives $\chi^D$; for edge $(1,0)$ and odd $D$ the `check=1` self-check raises (density mismatch $1$ vs $-1$). `check_quadratic.py` uses $\Omega_{\rm tree}=1$ and $\chi^D$ in $s_A$; with $\chi^D$ in the tree kernel ($\det\binom{B^{\mathsf T}}{C}>0$ extended to $n=0$) $s_A$ has no $\chi$.
7. Non-series-parallel pieces (first at $(2,0)$, $n=3$) not evaluated.

## 4. Files

- `bvlib.py`: forms $\Omega_\Gamma$ over $\Q$ / $\Q(x)$, faces, $\varepsilon_A$, $\pi_V$, $\chi$, $\sigma_A$, enumeration of admissible and composite graphs.
- `check_closed.py`, `check_closed.log`; `check_faces.py`, `check_faces.log`; `check_quadratic.py`, `check_quadratic.log`.
- `bv_blocks.tex`: LaTeX blocks (Theorem A, proof steps, Corollary B, calculation).
