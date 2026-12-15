# Period ring of $T=0$ kernels through five loops (F3)

Text: `subject/foundations/text/sections/s08_periods.tex`, after `calc:ring`: Axiom `ax:linred`, Lemmas `lem:ring-window`,
`lem:ring-weight`, `lem:ring-monomial`, Theorem `thm:ring`, Calculation `calc:ring-cores`.

## 0. Result

$$
w(H,n)=\max\big(0,\ \min(2n-2,(H-1)n+2)+n-3\big),\qquad
\mathcal Z_{\le w}=\operatorname{span}_\mathbb Q\{\zeta(n_1,\dots,n_r):\ n_r\ge2,\ \textstyle\sum n_i\le w\}.
$$

$$
\boxed{\;C\in\mathsf C_{\rm F}:\ \mathcal P_q(C)\subseteq\mathcal Z_{\le|E_C|-2}\ (q\in\mathbb Z);\qquad
n\le5,\ H\ge1:\ R^{\rm F}_{H,0,n}:=\operatorname{span}_\mathbb Q\{[\lambda^\beta]\mathcal K_\Gamma:\ \Gamma\in\mathcal G_{H,0}(n),\ \mathrm{nf}(\Gamma)\notin\mathsf U\}\subseteq\mathcal Z_{\le w(H,n)};\qquad
R^{\rm F}_{H,0,n}=R_{H,0,n}\ (n\le3)\;}
$$

- $\mathsf C_{\rm F}$ (Fubini certificate, $p=1$, §7): $\{K_4,\ W_4,\ \mathrm{prism},\ K_5-e,\ G_{6,10},\ W_5,\ C_{5,4},\ C_{5,5},\ C_{5,6},\ C_{5,7}\}$.
- $\mathsf U$ (simple cores with $h\le5$ outside $\mathsf C_{\rm F}$): $\{K_{3,3},\ K_{3,3}+e,\ C_{5,8},\ C_{5,9},\ C_{5,10},\ C_{5,11},\ Q_3,\ V_8\}$.
- Proved for all graphs: $n\le3$, every $H$. $n=4$: every graph with $\mathrm{nf}(\Gamma)\ne K_{3,3}$. $n=5$: every graph with $\mathrm{nf}(\Gamma)\notin\mathsf U$.
- Ring: $\mathbb Q[R^{\rm F}_{H,0,1},\dots,R^{\rm F}_{H,0,5}]\subseteq\mathcal Z$.
- $w(H\ge3,n)=3n-5$, $w(2,n)=2n-1$ $(n\ge4)$, $w(H\ge2,3)=4$.

## 1. Imported axiom `ax:linred` (Brown 2009 only)

Source: F. Brown, CMP 287 (2009), arXiv:0804.1660 (ar5iv HTML; no PDF stored). Variables $z_1,\dots,z_N$ (Brown: $\alpha_1,\dots,\alpha_N$).

$$
S_{(r)}=\{g_f,\ h_f,\ h_fg_{f'}-g_fh_{f'}\}^{\rm irr}_{f,f'\in S}\ \ (f=g_fz_r+h_f),\qquad
S_{[1\dots k]}=\bigcap_{i\le k}\big(S_{[1\dots\widehat i\dots k]}\big)_{(i)}\ \ (\text{nonlinear terms omitted}),
$$

$$
f=a z_{k+1}+b\in S_{[1\dots k]}\ (0\le k\le N-1):\qquad \deg_{z_{k+1}}f\le1,\qquad
\lim_{z_N\to0}\cdots\lim_{z_{k+2}\to0}(-b/a)\in\{0,-1,\infty\},
$$

$$
\text{Thm. 30: } f\in L(R_k)_{\le n}\Rightarrow\exists!F\in R_k^+\otimes_{R_k}L(R_k)_{\le n+1},\ \partial_{z_k}F=f,\ \mathrm{Reg}_{z_k=0}F=0;\qquad
\text{Thm. 31: } \mathrm{RReg}_{z_k=\infty}F\in\mathcal Z\otimes_\mathbb Q L(R_{k+1}),
$$

$$
\text{§5.5: } f_{k+1}=\mathrm{RReg}_{z_k=\infty}F_k,\quad \int_{(0,\infty)^{N-k+1}}f_k=\int_{(0,\infty)^{N-k}}f_{k+1},\quad
\mathrm{wt}(f_{k+1})\le\mathrm{wt}(f_k)+1,\quad \int_0^\infty f_N\,dz_N=\mathrm{Reg}_{z_N=\infty}F_N\in\mathcal Z.
$$

| item | statement used | numbered |
|---|---|---|
| §4.1–4.2 | $S_{(r)}$; $S_{[r_1,r_2]}=S_{(r_1,r_2)}\cap S_{(r_2,r_1)}$; $S_{[r_1..r_k]}=\bigcap_i S_{[..\widehat{r_i}..](r_i)}$; nonlinear terms omitted | defs |
| Def. 13 | Fubini reducible: some order with every $f\in S_{[r_1..r_k]}$ linear in $\alpha_{r_{k+1}}$ | yes |
| Def. 16 | unramified: iterated limits $\alpha_{r_m}\to0,\dots,\alpha_{r_{k+2}}\to0$ of $\Sigma_{\alpha_k}$ in $\{0,-1,\infty\}$ | yes |
| eq. (37), (39) | $R_k$: polynomials in $\alpha_k,\dots,\alpha_N$ with $\alpha_j^{-1}$ and inverses of the Fubini-set polynomials; (39) $R_k=R_{k+1}[\alpha_k,(\alpha_k-\sigma)^{-1}:\sigma\in\Sigma_k]$ | eq. |
| Defs. 28, 29 | $L(R_k)$; weight $=$ total word length | yes |
| Thm. 30 | primitive $F$ of $f\in L(R_k)$ of weight $n$: unique, $\mathrm{Reg}_{\alpha_k=0}F=0$, weight $\le n+1$ | yes |
| Thm. 31 | $S$ unramified $\Rightarrow$ coefficients of $\mathrm{RReg}_{\alpha_k=\infty}F$ in $\mathcal Z$ | yes |
| §5.5 | algorithm: $f_k\in\mathcal Z\otimes L(R_k)$, identity of the iterated integrals with $f_{k+1}=\mathrm{RReg}F_k$, last step $\mathrm{Reg}_{\alpha_N=\infty}F_N\in\mathcal Z$; "the weight of the integrand increases by at most one at each integration" | no |

Scope:
- Thms. 30, 31 are stated in the setting of §5.2 (a Fubini reducible set $S$; no graph). Thms. 18, 19 concern $I(G)$ with $S_G=\{U_{\tilde G}\}$ only: not imported.
- Eq. (37) as read lists $S_{[\alpha_1..\alpha_k]}$ in $R_k$; used here: inverses of $g\in S_{[1..j-1]}$ (functions of $z_j,\dots,z_N$) in $R_j$, $j\ge k$, the reading compatible with (39).
- Weight bound and the identity of iterated integrals: §5.5 (unnumbered). Every weight statement below inherits this status.
- Hypothesis tested for $k=0,\dots,N-1$: contains every index of Def. 16 (stronger hypothesis).
- Dehomogenization $t_{\sigma_{N_C}}=1$ commutes with $(\cdot)_{(r)}$, factorization (homogeneous irreducibles $\ne t_{\sigma_{N_C}}$ $\leftrightarrow$ irreducibles) and $\cap$; the sets are computed homogeneously, the limits at $t_{\sigma_{N_C}}=1$.
- Not imported (no numbered general statement read): compatibility-graph sets (Brown arXiv:0910.0114 §6, ar5iv HTML ends in §3; Panzer CPC 188 (2015) arXiv:1403.3385 §4.2, unnumbered "upper bound of the Landau varieties"; Moore–Yeats arXiv:1708.01691 Def. 1); letters at roots of unity (Brown Thm. 19 is for $I(G)$ only); Panzer CPC Def. 4.1 (definition only); Panzer thesis arXiv:1506.07243 §3.6 (ar5iv HTML ends in §2.3). Cores certified only by these are in $\mathsf U$.

## 2. Lemma `lem:ring-window` (window supersets)

$$
A_{()}=S,\qquad A_s=\bigcap_{i\in J(s)}\big(A_{s\setminus s_i}\big)_{(s_i)},\qquad J(s)=\{i>k-w:\ A_{s\setminus s_i}\ \text{defined, linear in}\ z_{s_i}\}\ne\varnothing.
$$

$$
S\subseteq S'\Rightarrow S_{(r)}\subseteq S'_{(r)};\qquad S_{[s\setminus s_i]}\subseteq A_{s\setminus s_i}\Rightarrow J(s)\subseteq J_S(s),\quad
A_s\supseteq\bigcap_{J(s)}\big(S_{[s\setminus s_i]}\big)_{(s_i)}\supseteq\bigcap_{J_S(s)}\big(S_{[s\setminus s_i]}\big)_{(s_i)}=S_{[s]}.
$$

Linearity and the limit condition are conditions on each element: $A$ certified $\Rightarrow$ $S$ certified. Code: `reduction.Window` ($w=3$; memo reset at 400 entries, values unchanged).

## 3. Lemma `lem:ring-weight`

$$
f_2\in R_2\subset L(R_2)_{\le0},\qquad \int_{(0,\infty)^{N-1}}|f_2|<\infty:\qquad
\mathrm{wt}(f_k)\le k-2\ (2\le k\le N),\qquad \int f_2=\mathrm{Reg}_{z_N=\infty}F_N\in\mathcal Z_{\le N-1}.
$$

## 4. Lemma `lem:ring-monomial` (convergent monomials)

$T=0$, $\Gamma\in\mathcal G_{H,0}(n)$, $m$ finite, $q'=H(n+1)+|m|$:

$$
\Omega_\Gamma\prod_{(e,i)\in m}y^i_e=Q\,U^{-q'}\iota_E\textstyle\bigwedge_edt_e,\qquad
t^{\alpha-1}\in Q:\ \ \sum_{e\in S}\alpha_e\ge q'h(S)+|S|-Hh(S)\ge q'h(S)+1\quad(\varnothing\ne S\subsetneq I).
$$

$$
Uy^i_e=\sum_{\mathcal T}\prod_{f\notin\mathcal T}t_f\,y^{\mathcal T,i}_e,\qquad \deg_S\prod_{f\notin\mathcal T}t_f\ge h(S),\qquad
\deg_S t^{\alpha-1}\ge(Hn+|m|)h(S),\qquad H\,h(S)\le|S|-c(S).
$$

## 5. Lemma L (core completeness)

$C=\mathrm{nf}(\Gamma)\ne B_2$: simple, $\delta\ge3$, 2-connected (`thm:reach-nf`), $h_C\le n$. Open ear decomposition; last ear one edge $e$;
$C-e$ with degree-2 vertices suppressed: $C'$, $\delta\ge3$, $h_{C'}=h_C-1$; base $B_3$. `atlas_lib.skeletons(h)`, simple members:

$$
\#\{C:h_C=3\}=1,\quad \#\{C:h_C=4\}=3,\quad \#\{C:h_C=5\}=14\quad(h_C=6:\ 99,\ h_C=7:\ 1060).
$$

$$
2|E_C|\ge3|V_C|,\quad |E_C|=|V_C|+h_C-1,\quad |V_\Gamma|=(H-1)n+2:\qquad |V_C|\le\min(2h_C-2,(H-1)n+2),\quad |E_C|-2\le w(H,n).
$$

## 6. Theorem `thm:ring` (proof chain)

$$
0<a=\alpha_{\sigma_1}<q,\quad U_C=At_{\sigma_1}+B,\quad \int_0^\infty t^{a-1}(At+B)^{-q}dt=B(a,q-a)A^{-a}B^{a-q}\in\mathbb Q\cdot A^{-a}B^{a-q},
$$

$$
f_2=B(a,q-a)A^{-a}B^{a-q}\prod_{j\ge2}z_j^{\alpha_{\sigma_j}-1}\in R_2\ \ (A,B\in t^{\mathbb Z_{\ge0}}\textstyle\prod S_{[\sigma_1]}),\qquad
I_q(C;\alpha)\in\mathcal Z_{\le N_C-2}\ \ (\text{lem:ring-window, lem:ring-weight}).
$$

Kernels: `eq:reach-kernel-core` at $T=0$ ($q'\in\mathbb Z$, Beta factors at integers in $\mathbb Q$, $c_{\beta\alpha}\in\mathbb Q$, $\alpha_C$ convergent by §4); $\mathrm{nf}=B_2$: $\mathbb Q$.
Ring: $\mathcal Z_{\le a}\mathcal Z_{\le b}\subseteq\mathcal Z_{\le a+b}$.

## 7. Certificates (`certify_cores.py`, `reduction.py`; logs `certify_h*.log`, data `cores_h*.json`)

Tiers: F1 Fubini $p=1$; C1 compatibility graph $p=1$; F2 Fubini $p=2$; C2 compatibility graph $p=2$; first success recorded.
Suffix `w3`: window sets of §2. $p=1$: final letters $\{0,-1,\infty\}$; $p=2$: $\{0,\pm1,\infty\}$. In scope of the theorem: F1, F1w3.
Order $\sigma$: positions in the canonical edge list; last entry $\sigma_{N_C}$ ($t_{\sigma_{N_C}}=1$). Tries: tier, found, number of linear orders tested.
Runs at `--rss 2800 --wall 1200` (one at a time): $C_{5,10}$ C1w3, C2w3 (no order among 50); $C_{5,8},C_{5,10},C_{5,11},Q_3,V_8$ F1w3 and $C_{5,9}$ F1w3 with 1000 orders: guard kill; C tiers not run at 2800 for $C_{5,8},C_{5,11},Q_3,V_8$ (outside the axiom). Earlier, `--rss 1500`: core 8 exact sets killed (1502 MB, 1134 s), core 10 window killed (1500 MB, 142 s), core 12 window stopped; logs not kept.

| $h$ | # | core | $(\lvert V\rvert,\lvert E\rvert)$ | planar | vw | tier | $p$ | in scope | $\lvert E\rvert-2$ | A4 | order $\sigma$ | final letters | tries | edges |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 3 | 0 | K4 | (4,6) | 1 | 3 | F1 | 1 | yes | 4 | 3 | [0, 5, 1, 2, 3, 4] | ['-1'] | F1 yes (1 orders, 0 s) | 01 02 03 12 13 23 |
| 4 | 0 | W4 | (5,8) | 1 | 3 | F1 | 1 | yes | 6 | 5 | [0, 6, 3, 4, 2, 1, 5, 7] | ['-1'] | F1 yes (1 orders, 1 s) | 01 02 04 13 14 23 24 34 |
| 4 | 1 | prism | (6,9) | 1 | 3 | F1 | 1 | yes | 7 | 5 | [0, 5, 6, 1, 3, 2, 4, 7, 8] | ['-1'] | F1 yes (1 orders, 4 s) | 01 02 03 12 14 25 34 35 45 |
| 4 | 2 | K33 | (6,9) | 0 | 4 | C2 | 2 | no | 7 | 5 | [0, 5, 8, 1, 2, 6, 3, 4, 7] | ['-1', '1'] | F1 no (0 orders, 10 s); C1 no (300 orders, 2 s); F2 no (0 orders, 2 s); C2 yes (1 orders, 1 s) | 01 02 03 14 15 24 25 34 35 |
| 5 | 0 | K5-e | (5,9) | 1 | 3 | F1 | 1 | yes | 7 | 5 | [0, 8, 3, 1, 2, 6, 4, 5, 7] | ['-1'] | F1 yes (1 orders, 5 s) | 02 03 04 12 13 14 23 24 34 |
| 5 | 1 | K33+e | (6,10) | 0 | 4 | C2 | 2 | no | 8 | 7 | [0, 9, 1, 2, 3, 4, 5, 6, 7, 8] | ['-1', '1'] | F1 no (0 orders, 80 s); C1 no (300 orders, 37 s); F2 no (0 orders, 30 s); C2 yes (1 orders, 23 s); certify_h5_10F.log: GUARD KILL: rss 1299 MB, wall 1201 s; certify_h5_11F.log: GUARD KILL: rss 2800 MB, wall 124 s; certify_h5_12F.log: GUARD KILL: rss 2812 MB, wall 126 s; certify_h5_13F.log: GUARD KILL: rss 2809 MB, wall 116 s | 01 02 03 14 15 24 25 34 35 45 |
| 5 | 2 | G610 | (6,10) | 1 | 3 | F1 | 1 | yes | 8 | 7 | [0, 5, 8, 2, 1, 6, 4, 3, 7, 9] | ['-1'] | F1 yes (1 orders, 57 s) | 01 02 04 13 15 24 25 34 35 45 |
| 5 | 3 | W5 | (6,10) | 1 | 3 | F1 | 1 | yes | 8 | 7 | [0, 9, 1, 2, 4, 3, 6, 5, 7, 8] | ['-1'] | F1 yes (1 orders, 31 s) | 01 02 05 13 15 24 25 34 35 45 |
| 5 | 4 | C_{5,4} | (6,10) | 1 | 3 | F1 | 1 | yes | 8 | 7 | [0, 5, 1, 2, 3, 4, 6, 7, 8, 9] | ['-1'] | F1 yes (1 orders, 33 s) | 01 04 05 14 15 23 24 25 34 35 |
| 5 | 5 | C_{5,5} | (7,11) | 1 | 3 | F1 | 1 | yes | 9 | 7 | [0, 5, 8, 1, 2, 6, 7, 3, 4, 9, 10] | ['-1'] | F1 yes (1 orders, 61 s) | 01 02 03 14 15 23 26 36 45 46 56 |
| 5 | 6 | C_{5,6} | (7,11) | 1 | 3 | F1 | 1 | yes | 9 | 7 | [0, 6, 3, 4, 8, 1, 5, 9, 2, 10, 7] | ['-1'] | F1 yes (2 orders, 307 s) | 01 02 03 14 15 24 26 35 36 46 56 |
| 5 | 7 | C_{5,7} | (7,11) | 1 | 3 | F1 | 1 | yes | 9 | 7 | [0, 5, 10, 1, 3, 2, 4, 7, 6, 8, 9] | ['-1'] | F1 yes (1 orders, 191 s) | 01 02 03 12 14 26 35 36 45 46 56 |
| 5 | 8 | C_{5,8} | (7,11) | 0 | 4 | -- | -- | no | 9 | 7 | -- | -- | certify_h5_8F.log: GUARD KILL: rss 2807 MB, wall 142 s | 02 03 04 12 13 15 26 36 45 46 56 |
| 5 | 9 | C_{5,9} | (8,12) | 1 | 3 | C1w3 | 1 | no | 10 | 7 | [5, 6, 0, 11, 1, 2, 3, 4, 7, 8, 9, 10] | ['-1'] | F1w3 no (50 orders, 43 s); C1w3 yes (1 orders, 2 s); certify_h5_9F.log: GUARD KILL: rss 2812 MB, wall 123 s | 01 02 03 12 13 24 35 46 47 56 57 67 |
| 5 | 10 | C_{5,10} | (8,12) | 1 | 3 | -- | -- | no | 10 | 7 | -- | -- | C1w3 no (50 orders, 506 s); C2w3 no (50 orders, 500 s); certify_h5_10F.log: GUARD KILL: rss 1299 MB, wall 1201 s | 01 02 03 12 14 25 34 36 47 56 57 67 |
| 5 | 11 | C_{5,11} | (8,12) | 0 | 4 | -- | -- | no | 10 | 7 | -- | -- | certify_h5_11F.log: GUARD KILL: rss 2800 MB, wall 124 s | 01 02 03 12 14 25 36 37 46 47 56 57 |
| 5 | 12 | cube | (8,12) | 1 | 4 | -- | -- | no | 10 | 7 | -- | -- | certify_h5_12F.log: GUARD KILL: rss 2812 MB, wall 126 s | 01 02 03 14 15 24 26 35 36 47 57 67 |
| 5 | 13 | V8 | (8,12) | 0 | 4 | -- | -- | no | 10 | 7 | -- | -- | certify_h5_13F.log: GUARD KILL: rss 2809 MB, wall 116 s | 01 02 03 14 15 24 26 35 37 47 56 67 |

## 8. Coverage per $(H,T,n)$

| $(H,T,n)$ | normal forms | statement | status |
|---|---|---|---|
| $(1,0,n)$ | $B_2$ | $\mathbb Q$ | proved (text) |
| $(\ge2,0,1),(\ge2,0,2)$ | $B_2$ | $\mathbb Q$ | proved (text) |
| $(\ge2,0,3)$ | $B_2,K_4$ | $R_{H,0,3}\subseteq\mathcal Z_{\le4}$ ($=\mathbb Q+\mathbb Q\zeta(3)$, `cor:lowloop`) | proved, all graphs |
| $(\ge2,0,4)$ | $B_2,K_4,W_4$, prism, $K_{3,3}$ | $\mathcal Z_{\le7}$ for $\mathrm{nf}\ne K_{3,3}$ | proved; $K_{3,3}$: conditional (`thm:three`) |
| $(2,0,5)$ | $h_C\le5$, $\lvert V_C\rvert\le7$ | $\mathcal Z_{\le9}$ for $\mathrm{nf}\notin\mathsf U$ | proved; uncovered: $\{K_{3,3},\ K_{3,3}+e,\ C_{5,8}\}$ |
| $(\ge3,0,5)$ | $h_C\le5$ (all 18) | $\mathcal Z_{\le10}$ for $\mathrm{nf}\notin\mathsf U$ | proved; uncovered: $\mathsf U$ |
| $(\ge2,0,\ge6)$ | includes $K_{3,4}$ (`k34_witness.log`) | none | open |
| $(\ast,\ge2,\ge1)$, $(\ast,1,\text{odd})$ | | $0$ | proved (`cor:vanishing`) |
| $(\ast,1,2)$, $(\ast,1,4)$ | | $\pi\mathbb Q$; $\mathbb Q\pi^2+\mathbb Q\pi^4$ | proved (text) |
| $(\ast,1,\ge6)$ | | none | open (§9) |

Largest $n$ with every graph of $\mathcal G_{H,0}(n)$ covered: $n=3$ ($H\ge2$); $H=1$: every $n$.

## 9. $T=1$

$$
q'=(H+\tfrac12)(n+1)+|m|\in\tfrac12+\mathbb Z\ (n\ \text{even}),\qquad
\Omega_\Gamma=\pm U^{\frac12}\,\mathbb E_\xi\,\Omega^{(H+1,0)}_\Gamma(\lambda,B^{\mathsf T}\xi)\ \ (\text{prop:nspcost, Step 2}).
$$

$U^{-q'}\notin R_1$ for $q'\in\frac12+\mathbb Z$; $\int_0^\infty t^{a-1}(At+B)^{-q}dt=B(a,q-a)A^{-a}B^{a-q}$ keeps half-integer powers.
Needed: an integration theorem for $\prod t^{\alpha-1}U^{-q}$, $q\in\frac12+\mathbb Z$, with values in $\pi^k\mathcal Z$
(known: `thm:half` for $W_n$, prism, $K_{3,3}$; `thm:sp`). Atlas $T=1$ labels per $(n,\text{core})$:

- `n=1 core=B2: {(): 2}`
- `n=2 core=B2: {('pi^1',): 19}`
- `n=3 core=B2: {(): 205}`
- `n=3 core=K4#0: {(): 214}`
- `n=4 core=B2: {('pi^2',): 61, (): 1, ('pi^4',): 9}`
- `n=4 core=K33#2: {(): 13, ('pi^2', 'pi^4'): 9}`
- `n=4 core=K4#0: {('pi^2', 'pi^4'): 8, ('pi^2',): 4}`
- `n=4 core=W4#0: {('pi^2', 'pi^4'): 2, ('pi^2',): 30, (): 1}`
- `n=4 core=prism#1: {('pi^2', 'pi^4'): 147, (): 2}`
- `n=5 core=B2: {(): 12}`
- `n=5 core=G610#2: {(): 6}`
- `n=5 core=K33#2: {(): 1}`
- `n=5 core=K33+e#1: {(): 3}`
- `n=5 core=K4#0: {(): 20}`
- `n=5 core=K5-e#0: {(): 5}`
- `n=5 core=W4#0: {(): 13}`
- `n=5 core=W5#3: {(): 2}`
- `n=5 core=h5|V|6|E|10#4: {(): 2}`
- `n=5 core=h5|V|7|E|11: {(): 1}`
- `n=5 core=h5|V|7|E|11#5: {(): 1}`
- `n=5 core=h5|V|7|E|11#6: {(): 1}`
- `n=5 core=h5|V|7|E|11#7: {(): 1}`
- `n=5 core=prism#1: {(): 2}`
- `n=6 core=h6|V|7|E|12: {(): 1, ('pi^3', 'pi^5'): 2}`

## 10. Beyond $n=5$; non-MZV values

$K_{3,4}$: $|V|=7$, $|E|=12$, $h=6$; chain lengths $a_e\in\{\lfloor\frac{6H+1}{12}\rfloor,\lceil\frac{6H+1}{12}\rceil\}$, $\sum a_e=6H+1$:

$$
f(Q)=H|Q|-H-1+\sum_{e\in S[Q]}(a_e-H)=\sum_{S[Q]}a_e-H(a-1)(b-1)-1\ \ (Q\ \text{spanning}\ K_{a,b}),
$$

$H=2,\dots,16$: $f(Q)\ge0$ for all $Q$, `_check_admissible`, $\mathrm{nf}=K_{3,4}$ (`k34_witness.log`, 15/15);
$H\ge17$: $a_{\min}\ge\frac{6H-10}{12}$, $(3,3)$: $9a_{\min}-4H-1\ge\frac H2-\frac{17}2\ge0$; $(2,4)$: $\ge H-\frac{23}3$; $(2,3)$: $\ge H-6$; $(2,2)$: $\ge H-\frac{13}3$; $(3,4)$: $0$.
$K_{3,4}$: not compatibility-graph reducible (Moore–Yeats).

A non-MZV kernel value at $T=0$ needs all three:
1. a core $C$ and convergent $(q,\alpha)$ with $I_q(C;\alpha)\notin\mathcal Z$; no Feynman period is proved to lie outside $\mathcal Z$ (candidates: $\phi^4$ periods with letters at sixth roots of unity; modular periods at 8 loops, Brown–Schnetz);
2. $\Gamma\in\mathcal G_{H,0}(n)$ with $\mathrm{nf}(\Gamma)=C$ ($n\ge h_C$, $|V_C|\le(H-1)n+2$);
3. $\sum_{\alpha_C}\big(\sum c_{\beta\alpha}\beta_\Gamma(\alpha)\big)I_{q'}(C;\alpha_C)\notin\mathcal Z$ for the combination of `cor:reach-kernel`.

No counterexample is claimed.

## 11. Checks

| check | script | log | result | guard |
|---|---|---|---|---|
| Lemma M, tree formula | `check_monomials.py` | `check_monomials.log` | 9/9 cases, `all cases pass: True` | exit 0, peak rss 699 MB, wall 14.8 s |
| $K_{3,4}$ witness, $H=2..16$ | `k34_witness.py` | `k34_witness.log` | 15/15 | exit 0, peak rss 97 MB, wall 1.0 s |
| certificates | `certify_cores.py` | `certify_h3.log` | #0 K4 tier=F1 | exit 0, peak rss 5 MB, wall 0.5 s |
| certificates | `certify_cores.py` | `certify_h4.log` | #0 W4 tier=F1; #1 prism tier=F1; #2 K33 tier=C2 | exit 0, peak rss 595 MB, wall 19.8 s |
| certificates | `certify_cores.py` | `certify_h5_0.log` | #0 K5-e tier=F1 | exit 0, peak rss 219 MB, wall 6.8 s |
| certificates | `certify_cores.py` | `certify_h5_1.log` | #1 K33+e tier=C2 | exit 0, peak rss 1347 MB, wall 173.3 s |
| certificates | `certify_cores.py` | `certify_h5_2.log` | #2 G610 tier=F1 | exit 0, peak rss 499 MB, wall 59.6 s |
| certificates | `certify_cores.py` | `certify_h5_3.log` | #3 W5 tier=F1 | exit 0, peak rss 418 MB, wall 33.2 s |
| certificates | `certify_cores.py` | `certify_h5_4.log` | #4 tier=F1 | exit 0, peak rss 339 MB, wall 35.0 s |
| certificates | `certify_cores.py` | `certify_h5_5.log` | #5 tier=F1 | exit 0, peak rss 549 MB, wall 63.7 s |
| certificates | `certify_cores.py` | `certify_h5_6.log` | #6 tier=F1 | exit 0, peak rss 798 MB, wall 309.4 s |
| certificates | `certify_cores.py` | `certify_h5_7.log` | #7 tier=F1 | exit 0, peak rss 538 MB, wall 193.6 s |
| certificates | `certify_cores.py` | `certify_h5_9.log` | #9 tier=C1w3 | exit 0, peak rss 1007 MB, wall 47.4 s |
| certificates | `certify_cores.py` | `certify_h5_10.log` | #10 tier=-- | exit 0, peak rss 1304 MB, wall 1008.4 s |
| certificates, F1w3 | `certify_cores.py` | `certify_h5_8F.log` | none (guard kill) | KILL: rss 2807 MB, wall 142 s |
| certificates, F1w3 | `certify_cores.py` | `certify_h5_9F.log` | none (guard kill) | KILL: rss 2812 MB, wall 123 s |
| certificates, F1w3 | `certify_cores.py` | `certify_h5_10F.log` | none (guard kill) | KILL: rss 1299 MB, wall 1201 s |
| certificates, F1w3 | `certify_cores.py` | `certify_h5_11F.log` | none (guard kill) | KILL: rss 2800 MB, wall 124 s |
| certificates, F1w3 | `certify_cores.py` | `certify_h5_12F.log` | none (guard kill) | KILL: rss 2812 MB, wall 126 s |
| certificates, F1w3 | `certify_cores.py` | `certify_h5_13F.log` | none (guard kill) | KILL: rss 2809 MB, wall 116 s |
| atlas, $T=0$ | `check_atlas_ring.py` | `check_atlas_ring.log` | values=32396 (in scope 28072) mzv 32396 core 32396 Hn 32396 A4 32396; uncertified-core values 338; violations 0 | exit 0, peak rss 364 MB, wall 1.6 s |
| tables | `ring_tables.py` | `ring_tables.log` | 18 cores | exit 0, peak rss 94 MB, wall 1.6 s |
| text | scratch copy, `zsh build.sh` | -- | no `!`, no overfull, `prose check passed`, 56 pages | -- |

## 12. Replay (from this folder; one job at a time)

```
export PATH=/Users/libotao/MinerU/.venv/bin:$PATH
export PYTHONPATH=$HOME/Library/Python/3.13/lib/python/site-packages:$(cd ../../.. && pwd)/code
g() { python3 ../../atlas/guard.py --rss 1500 --wall 1200 -- "$@"; }
./run_certify.sh                                   # certify_h*.log, cores_h*.json (window cores at --rss 2800)
g python3 check_monomials.py   > check_monomials.log
g python3 k34_witness.py       > k34_witness.log
g python3 check_atlas_ring.py  > check_atlas_ring.log
g python3 ring_tables.py       > ring_tables.log   # §7 table; LaTeX array of calc:ring-cores
python3 ../../atlas/guard.py --rss 2800 --wall 1200 -- python3 verify_order.py cores_h3_0-1.json cores_h4_0-3.json cores_h5_{0-1,2-3,3-4,4-5,5-6,6-7,7-8}.json > verify_order.log   # stored orders, no search
```

Lead replay 2026-12-14: `verify_order.py` (lead's script: sets along the stored order, linearity, unramified limits, sizes/limits as stored) 11/11 PASS, peak 1427 MB; certificates $h\le4$ and $h=5$ #0, #2–#6 and $K_{3,3}+e$ re-found identically by `certify_cores.py`; search for $C_{5,7}$ under the current `reduction.py` exceeds 2800 MB (original run 538 MB with the earlier version), its stored order verified by `verify_order.py`; `run_certify.sh exact` needs `--rss 2800` for $h=5$ #1, #5, #6; check_monomials, k34_witness, check_atlas_ring identical.

## 13. Open items

- $\mathsf U$: compatibility-graph certificates need an imported numbered theorem for CG sets (Brown 0910.0114 §6–9, Panzer thesis §3.6.4), or an F1 order; $K_{3,3}$: $\mathcal P_q\subseteq\mathbb Q+\mathbb Q\zeta(3)+\mathbb Q\zeta(5)$ conditionally (`thm:three`).
- Weight: rests on Brown §5.5 (unnumbered). The conjectured A4 bound $\min(2h-3,2|V|-5)$ is sharper ($K_4$: $3$ vs $4$).
- $n\ge6$: $K_{3,4}$ and other cores; $K_5$ ($h=6$) appears in the atlas at $(2,0,6)$, uncertified here.
- $T=1$, $n\ge6$: §9.
