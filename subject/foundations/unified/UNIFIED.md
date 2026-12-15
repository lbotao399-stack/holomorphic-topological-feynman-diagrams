# Unified representation and vanishing (F1, F4)

Text: `subject/foundations/text/sections/s04_representation.tex` (Definition def:mixed, Theorem thm:unified,
Corollary cor:T2limit), `s05_vanishing.tex` (Definition def:classes, Theorem thm:unifvanish, Proposition
prop:bdryclass, Corollary cor:fixedvanish corrected).

## 1. Data

$$J^a_e=t_e^{-1}(B\bar z^a)_e,\qquad \Xi=\Big(\bigwedge_eP_e\Big)e^{\rm src}\prod_{e,\,a\ \rm hol}(J^a_e)^{m_{e,a}},\qquad \ell^\sigma_a(A)=|A|-\operatorname{rk}B^{\sigma^a}_b[A,:]$$

$$\Omega^{\rm mix}=2^{-k}\sum_{\sigma\in\Sigma}w_\eta(\sigma)\,\varsigma^\sigma_{\rm fix}\prod_a(U^\sigma_a)^{-w_a}e^{\Phi^\sigma}\prod_{e,a\ \rm hol}(\bar J^a_e)^{m_{e,a}}\,G^\sigma_0\wedge\dots\wedge G^\sigma_{D-1}$$

(MA): $X_f=0$, $dX_f=0$, $\sum_am_a=N-1$, $\sum_a\ell^\sigma_a(A)\le|A|-1$ ($\sigma\in\Sigma$, $\varnothing\ne A\subsetneq I$), $\mu=0$ if $L=\infty$.

$$\mathcal K^{\varepsilon,L}_{\rm mix}=\int_{\partial_{\rm UV}[\varepsilon,L]^I}\int_{X_b}\Xi,\qquad \mathcal K^{\rm mix}=\int_{\mathbb RP^{N-1}_{>0}}\Omega^{\rm mix}\big|_{\kappa=\mu=0}$$

## 2. Theorem thm:unified

$$\int_{X_b}\Xi=\Omega^{\rm mix}\ \ (t\in\mathbb R^I_{>0});\qquad \int_{\mathcal K}\int_{X_b}|\Xi_\omega|<\infty\ (\mathcal K\ \text{compact});\qquad \text{(MA)}\Rightarrow\lim_{\varepsilon\downarrow0}\mathcal K^{\varepsilon,L}_{\rm mix}=\mathcal K^{\rm mix};$$
$$\partial=\varnothing,\ V^a_f=\{v_*\}:\ \text{eq:local}\Rightarrow\text{(MA)},\quad \mathcal K^{\rm mix}=\varsigma^{\rm ext}\mathcal K_\Gamma(\lambda;m).$$

Proof chain.
1. Words: $\int p(\bar z_b)e^{-z^{\mathsf T}A\bar z+\alpha^{\mathsf T}z+\beta^{\mathsf T}\bar z}=p(\partial_\beta)\det A^{-1}e^{\beta^{\mathsf T}A^{-1}\alpha}=p(A^{-1}\alpha)\det A^{-1}e^{\beta^{\mathsf T}A^{-1}\alpha}$, $A^{-1}\alpha=\langle\bar z_b\rangle$, $J\mapsto\bar J$; thm:bdry.
2. Majorant: $\sigma\notin\Sigma$: $[dX_b]$-coefficient $0$; $\sigma\in\Sigma$: $\sum_e|(B^\sigma X)_e|^2/t_e\ge L^{-1}(\tfrac12\lambda_\sigma|X_b|^2-\|B^\sigma_f\|^2|X_f|^2)$, $|c^a_v|\le1$; Tonelli.
3. Basic: $C^\sigma B^\sigma_b=0\Rightarrow\iota_E\bar\psi^\sigma=0$, $\iota_E\mathcal A^\sigma=0$; $t\mapsto ct$: $U^\sigma_a\mapsto c^{m_a}U^\sigma_a$, $\Phi\mapsto c\Phi$.
4. Sectors: $U^\sigma_a=\sum_S\det B^\sigma_b[S,:]^2\prod_{e\notin S}t_e\ge\prod_kx_k^{\ell^\sigma_a(A_k)}$.
5. Slots: $G^\sigma_a=\sum_S\pm\det C[:,S]\,E[\prod_{e\in S}Z_e]dt_S$, $\det C[:,S]\ne0\Rightarrow|S\cap A_k|\ge\ell^\sigma_a(A_k)$; $|\bar J^{\rm hol}_e|\le\sum|\lambda|$, $|(C^{\mathsf T}M^{-1}C)_{ef}|\le(t_et_f)^{-1/2}$, $\kappa^{\mathsf T}A^{-1}\kappa=\sum_et_e|\bar w_e|^2$.
6. Exponent: $(\text{exp of }x_k)+1\ge\tfrac12(k-\sum_a\ell^\sigma_a(A_k))\ge\tfrac12$.
7. Limit: $A^{\rm hol}(s)\succeq B_b^{\mathsf T}B_b$, $|e^{\mu^{\mathsf T}A^{-1}\lambda}|\le e^{L\|(B_b^{\mathsf T}B_b)^{-1}\||\mu||\lambda|}$; dominated convergence; thm:uv step 6.
8. Bulk: $\ell^\sigma_a=\ell$, eq:local, thm:fixed bulk line, eq:uv.

Corollary cor:T2limit: $(H,2)$ rows of calc:controls, $\lim_{\varepsilon\downarrow0}\mathcal K^{\varepsilon,1}_{\rm pos}=\varsigma^{\rm ext}\mathcal K_\Gamma=0$ (Fubini of step 2, bulk line, eq:uv, eq:vanishing). Closes CONTROLS.md section 3 item 3.

## 3. Theorem thm:unifvanish

$X_f=0$, $dX_f=0$; $\mathcal C_F=\{a\notin\partial:V^a_f=F\}$, $D_F=H_F+T_F$, $\Gamma_F=\Gamma/(F\to r_F)$, $B_F=B[:,V\setminus F]$, $n_F=N-|V\setminus F|$, $\ell_F(S)=|S|-\operatorname{rk}B_F[S,:]$;
$k_F(S)=\dim(\operatorname{span}\{\lambda^a\}_{\rm hol}\cap\operatorname{Int}_F(S))+|\{a\ \text{real}:\kappa^a\in\operatorname{Int}_F(S)\}|$, $\Delta(k,m)=\binom k2-\binom{(k-m)_+}2$.

- (Z0) $e\subset V^a_f$; or $a\in\partial$, $|e\cap V^a_f|=1$, $\eta^a_e=(-1)^{[e(0)\in V^a_b]}$; or $a\in\partial$, $\chi^a_v=1$, $\kappa^a_v=0$.
- (Z1) $a$ real ($\partial$ allowed), $\kappa^a=0$, $m_a$ odd.
- (Z2) $a\ne a'\in\mathcal C_F$ real, $\kappa^a=\kappa^{a'}=0$, $n_F\ge1$.
- (Z3) $\varnothing\ne S\subset I$: $\sum_a\ell^\sigma_a(S)+\sum_F\Delta(k_F(S),n_F-\ell_F(S))\ge|S|$ for every $\sigma\in\Sigma$ ($a\in\mathcal C_F$: $\ell^\sigma_a=\ell_F$; $a\in\partial$ allowed).
- (Z4) $n_F\ge1$, hol families of $\mathcal C_F$ dependent.
- (Z5) $T_F=1$, $\kappa=0$, $n_F$ even, $\lambda^a=B_F^{\mathsf T}j$, $\operatorname{supp}j\subset Q$ (thm:A8ser on $\Gamma_F$).

$$\text{(Z0)}\vee\dots\vee\text{(Z5)}\Rightarrow\Omega^{\rm mix}\equiv0;\qquad \text{(MA)},\ (\dots)|_{\kappa=\mu=0}\Rightarrow\lim_{\varepsilon\downarrow0}\mathcal K^{\varepsilon,L}_{\rm mix}=0 .$$

Proof chain.
1. Direction factors $\Theta^\sigma_a$; $a\notin\partial$: $\sigma$-independent.
2. (Z0): $\theta^a_e=0$; $p^a_e=(\eta^a_e-(-1)^{[e(0)\in V^a_b]})P_{t_e}(u_v)=0$; $c^a_v=\tfrac12(1-\chi^a_v)=0$.
3. (Z1): $\bar J^{\sigma,a}=0$, $G^\sigma_a=\operatorname{Pf}(\mathcal A^\sigma_a)$, odd size, every $\sigma$.
4. Class factor: $\bigwedge_{a\in\mathcal C_F}\Theta_a=\pm e^{\sum\mu^{\mathsf T}A_F^{-1}\lambda}\Omega^{\kappa_F}_{\Gamma_F}[H_F,T_F]$ (thm:fixed bulk line on $\Gamma_F$).
5. (Z2): cor:fixedvanish ($m_a=n_F\ge1$); (Z4): $\bigwedge\bar\psi(h\lambda)=(\det h)^{n_F}\bigwedge\bar\psi(\lambda)$, $\bar\psi(0)=0$.
6. (Z3): rows $r\le\ell$ in $S$ (lem:V, thm:A8int steps 1-3): $\deg_S\ge D_F\ell$.
7. (Z3): off $S$, $k$ internal families: $[Z^j_r]_R=(d_RXa^j)_r$, reciprocity $\sum_ra^i_r(d_RXa^j)_r=\sum_ra^j_r(d_RXa^i)_r$; $\dim\le pm-\binom p2\le km-\Delta(k,m)$; $\deg_S\Xi_F\ge D_F\ell+\Delta$.
8. (Z3): $a\in\partial$: $\deg_SG^\sigma_a\ge\ell^\sigma_a(S)$ (thm:unified step 5); $\deg_S(\text{term }\sigma)\ge\sum_{a\in\partial}\ell^\sigma_a+\sum_F(D_F\ell_F+\Delta)\ge|S|$; $\Omega^{\rm mix}=\mathrm{vol}_S\wedge\beta$, $\iota_E\Omega^{\rm mix}=0$ (thm:unified step 3) $\Rightarrow\beta=0$ (lem:V step 5).
9. (Z5): thm:A8ser on $\Gamma_F$; kernel: thm:unified.

Special cases: $\partial=\varnothing$, one class, $\Delta(k,0)=0$: lem:V at every $\kappa$; $\Delta(2,m\ge1)=1$: thm:A8int; $k\ge3$, several classes, $a\in\partial$ terms: new.

Proposition prop:bdryclass (classes do not extend to $\partial$): theta graph $0\text{-}1\text{-}2\text{-}0$, $0\text{-}3\text{-}2$, $1\text{-}4$, $V_f=\{4\}$, $t_e=e+1$, $\kappa=0$, $\partial=\{0\}$, $\eta\equiv-1$:
$$[\Omega^{\rm mix}]_{dt_{0125}}=-\tfrac{12}{1505\sqrt{215\cdot63}}-\tfrac{24}{2513\sqrt{359\cdot63}}\ (H,T)=(0,2);\qquad [\Omega^{\rm mix}]_{dt_{0123}}=\tfrac{1112}{31605\cdot63\sqrt{215}}+\tfrac{88}{17591\cdot63\sqrt{359}}\ (H,T)=(1,1).$$
Bulk ($\partial=\varnothing$): (Z2), (Z3) resp. (Z3), (Z5) hold, $\Omega^{\rm mix}=0$.

Correction: cor:fixedvanish second alternative needs $m_a\ge1$ ($m_a=0$: $\operatorname{Pf}^2=1$).

## 4. Checks

Guard: `G="python3 subject/atlas/guard.py --rss 2000 --wall 1200 --"`, run from REPO with
`PATH=/Users/libotao/MinerU/.venv/bin:$PATH PYTHONPATH=$HOME/Library/Python/3.13/lib/python/site-packages:$PWD/code`.

| check | command | log | result | peak RSS, wall |
|---|---|---|---|---|
| thm:unified (i) exact two-route, 17 pairs $(H,T)$, $D\le6$, $T\le2$ | `$G python3 subject/foundations/unified/check_unified.py 8 4` | `check_unified.log`, `check_unified_cases.log` | formula = route 1 = route 2 exact: 136/136 (8 per pair); graphs with words 111, $\kappa$ 84, $\mu$ 105, hol defects 103, $X_f\ne0$ 135 | 64 MB, 737.3 s |
| negative controls (wrong sign/parity/normalization) | same | same | fail on every eligible case: bc_swap 88/88, chi_wrong 62/62, plain 77/77, no_half 88/88, k_all 78/78, unimodular 4/4, no_cross_sign 49/49, word_nofix 86/86, word_neg 71/71 | |
| word insertion by quadrature | same | same | max rel diff $1.4\cdot10^{-11}$ | |
| proof ingredients of (iii) | same | same | P1 94/94, P2 94/94, P3 94/94, P4a 74/74, P4b 81/81, P4c 94/94 | |
| thm:unifvanish on atlas db.json (33196 entries) | `$G python3 subject/foundations/unified/check_vanishing.py 0 1` | `check_vanishing_atlas.log`, `check_vanishing_atlas_cases.log` | declared 662 (Z1 491, Z3 167, Z4 4), value 0: 662/662; zeros outside hypotheses 404 (402 with $\Omega\ne0$ at a rational $t$) | 1527 MB, 220.6 s |
| thm:unifvanish targeted random ($\kappa$, words, defects, $\partial$) | `$G python3 subject/foundations/unified/check_vanishing.py 30 0` | `check_vanishing.log`, `check_vanishing_cases.log` | Z0, Z1, Z2, Z3a, Z3b, Z3c, Z4, Z5: 30/30 each $\Omega=0$, formula = route 2; controls nonzero 25/25, 12/12, 1/1, 23/25, 13/16, 12/13, 7/8, 21/23 (114/123); Z3a doubled edge, Z3b $k\ge2$ internal families, Z3c $\partial$ term needed | 41 MB, 133.3 s |
| prop:bdryclass | same | same | Dirichlet; Neumann with $e_3,e_4,e_5$ reversed ($(3,0),(2,3),(1,4)$): route 1 = formula = route 2 exact, coefficient $\ne0$, bulk version $=0$; Neumann in the text's orientation: (Z0), $\Omega^{\rm mix}\equiv0$ (v11) | |

## 5. Open

- $\lim_{\varepsilon\downarrow0}$ with $X_f\ne0$ or $dX_f\ne0$; $L=\infty$ with $\mu\ne0$.
- Classes with $a\in\partial$ at kernel level: prop:bdryclass has $\sum_am_a=4<N-1$ (form level only).
- Atlas zeros outside (Z0)-(Z5): 402 with $\Omega\ne0$ (integral-level: $(2,0)$ 170, $(3,0)$ 214, $(1,1)$ 18); 2 with $\Omega\equiv0$ at 5 rational $t$, no hypothesis on any $S$: X01922, X00315 ($(H,T)=(3,0)$, $n=5$); both contain $u\ne u'$, $\deg u=\deg u'=2$, $N(u)=N(u')$, $\operatorname{rk}\{(\lambda^a_u,\lambda^a_{u'})\}_a=1$; random sources with this rank: $\Omega=0$, rank 2: $\Omega\ne0$ (observation, no proof).
- Atlas Z3 scan: $S=I[U]$ only; on all zero entries and a 30% sample of nonzero entries.
- 9/123 random controls outside the hypotheses have $\Omega=0$ (listed in `check_vanishing_cases.log`).

## 6. Notation rows (for s95_notation.tex)

| symbol | meaning | where |
|---|---|---|
| $J^a_e$, $\bar J^a_e$ | $t_e^{-1}(B\bar z^a)_e$, its Gaussian mean | eq:mixed |
| $\Xi$ | mixed integrand $(\bigwedge_eP_e)e^{\rm src}\prod(J^a_e)^{m_{e,a}}$ | eq:mixed |
| $\ell^\sigma_a(A)$ | $\lvert A\rvert-\operatorname{rk}B^{\sigma^a}_b[A,:]$ | eq:mixed |
| $\Omega^{\rm mix}$ | $\int_{X_b}\Xi$, sum over $\sigma\in\Sigma$ | eq:mixed, eq:unified |
| (MA) | $X_f=0$, $dX_f=0$, $\sum_am_a=N-1$, $\sum_a\ell^\sigma_a(A)\le\lvert A\rvert-1$, $\mu=0$ if $L=\infty$ | eq:mixed |
| $\mathcal K^{\varepsilon,L}_{\rm mix}$, $\mathcal K^{\rm mix}$ | regulated mixed kernel, $\int_{\mathbb RP^{N-1}_{>0}}\Omega^{\rm mix}\vert_{\kappa=\mu=0}$ | eq:mixed |
| $\mathcal C_F$, $D_F=H_F+T_F$ | non-boundary directions with $V^a_f=F$, their number | eq:classes |
| $\Gamma_F$, $B_F$, $n_F$ | $\Gamma/(F\to r_F)$, $B[:,V\setminus F]$, $N-\lvert V\setminus F\rvert$ | eq:classes |
| $\ell_F(S)$, $\operatorname{Int}_F(S)$, $k_F(S)$ | $\lvert S\rvert-\operatorname{rk}B_F[S,:]$; vectors supported on $S$-components with zero sums; internal families | eq:classes |
| $\Delta(k,m)$ | $\binom k2-\binom{(k-m)_+}2$ | eq:classes |
