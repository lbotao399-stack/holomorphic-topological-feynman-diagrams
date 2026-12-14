# Hypothesis (V) of Theorem `thm:bv` at $T=1$

Conventions: `BV.md`, s02 (`subject/foundations/text/sections/s02_definitions.tex`). $\kappa=0$, $D=H+T$.

## 0. Statement

**Lemma V** (`lem:V`, `V_block.tex`). $T=1$, $H\ge0$, $D=H+1$; $G'$ connected, edges $I'$, $n$ loops, any $\lambda$, any cycle basis; $\varnothing\ne S'\subset I'$, $\ell=\ell(S')=|S'|-|V(S')|+c(S')$:
$$D\,\ell(S')\ge|S'|\ \Longrightarrow\ \Omega_{G'}=U^{-H}\rho_n\wedge\prod_{i,r}\psi^i_r\equiv0\ \ \text{on }\R^{I'}_{>0}\ (\text{hence on }\R P^{|I'|-1}_{>0}).$$
No condition $|I'|=Dn+1$, admissibility, or connectivity/inducedness of $S'$. (V) of `thm:bv` = case $D\ell(S')=|S'|$, $G'$ a piece.

Notation: $\deg_{S'}\alpha\ge k$ $:\Leftrightarrow$ every monomial of $\alpha$ has $\ge k$ factors $dt_e$, $e\in S'$; $\deg_{S'}(\alpha\wedge\beta)\ge\deg_{S'}\alpha+\deg_{S'}\beta$; $R=I'\setminus S'$, $\mathrm{vol}_{S'}=\bigwedge_{e\in S'}dt_e$, $E=E_{S'}+E_R$.

## 1. Proof chain

| # | step | status | check (`check_V.py`) |
|---|---|---|---|
| 1 | $\tau$ = Kruskal tree, $S'$-edges first $\Rightarrow$ $\tau\cap S'$ spanning forest of $S'$, $\lvert S'\setminus\tau\rvert=\ell$; fundamental cycle of $c\in S'\setminus\tau$ lies in $S'$ (ends of $c$ joined in $\tau\cap S'$); $C'$: these $\ell$ rows first; $C'_{re}=0$ ($r\le\ell$, $e\notin S'$); $C'=gC$, $g\in GL_n(\mathbb Z)$ | [drv] | s1 |
| 2 | $M'=gMg^{\mathsf T}$, $U'=(\det g)^2U$, $A'=gAg^{\mathsf T}$; $\frac1{k!}(\frac12\sum(gAg^{\mathsf T})_{ab}\theta_a\theta_b)^k=\frac1{k!}(\frac12\sum A_{cd}f_cf_d)^k=\Pf(A)f_1\cdots f_n$, $f_c=\sum_ag_{ac}\theta_a$, $f_1\cdots f_n=\det g\,\theta_1\cdots\theta_n$ ($A_{cd}$ even) $\Rightarrow\Pf(A')=\det g\Pf(A)$; $\bigwedge_r\psi'^i_r=\det g\bigwedge_r\psi^i_r$ $\Rightarrow$ $\Omega'=\operatorname{sgn}(\det g)(\det g)^{-H}\Omega$ | [drv] | s1 (law with $W\ne0$: n1 cases) |
| 3 | $r\le\ell$: $\psi'^i_r=\sum_{e\in S'}C'_{re}y^i_edt_e$ $\Rightarrow$ $\Phi:=\prod_{i\le H}\prod_{r\le\ell}\psi'^i_r\in\Lambda^{H\ell}\langle dt_{S'}\rangle$ | [drv] | s2 |
| 4 | $A'_{rs}=-\frac12\sum_{e,f}C'_{re}C'_{sf}K'_{ef}\,dt_e\wedge dt_f$, $K'=C'^{\mathsf T}M'^{-1}C'$ $\Rightarrow$ $\deg_{S'}A'_{rs}\ge[r\le\ell]+[s\le\ell]$ | [drv] | s3 |
| 5 | $\Pf(A')=\sum_\mu\operatorname{sgn}\mu\prod_{(r,s)\in\mu}A'_{rs}$, each $r\le\ell$ in one pair of $\mu$ $\Rightarrow$ $\deg_{S'}\Pf(A')\ge\ell$ (bound attained) | [drv] | s4 |
| 6 | $\Xi:=\Pf(A')\wedge\Phi$: $\deg_{S'}\Xi\ge\ell+H\ell=D\ell\ge\lvert S'\rvert$ $\Rightarrow$ $\Xi=\mathrm{vol}_{S'}\wedge\beta$, $\beta\in\Lambda\langle dt_R\rangle$ | [drv] | (s2·s4) |
| 7 | $\iota_EdM'=M'\Rightarrow\iota_EA'=0$; $\iota_E\psi'^i_r=\sum_eC'_{re}t_ey^i_e=0$ (KVL: $ty=B\Lambda^{-1}\lambda$, $C'B=0$) $\Rightarrow\iota_E\Xi=0$ | [drv] (BV 1.1) | s5 |
| 8 | $\iota_E\Xi=(\iota_{E_{S'}}\mathrm{vol}_{S'})\wedge\beta+(-1)^{\lvert S'\rvert}\mathrm{vol}_{S'}\wedge\iota_{E_R}\beta$; part of $S'$-degree $\lvert S'\rvert-1$: $\sum_{e\in S'}\pm t_e\,\mathrm{vol}_{S'\setminus e}\wedge\beta=0$; monomials $\mathrm{vol}_{S'\setminus e}\wedge dt_J$ distinct $\Rightarrow t_e\beta=0\Rightarrow\beta=0\Rightarrow\Xi=0$ | [drv] | s5 (injectivity), s6 |
| 9 | $\Omega'=\pm U'^{-H-\frac12}\,\Xi\wedge\prod_i\prod_{r>\ell}\psi'^i_r=0\Rightarrow\Omega=0$ | [drv] | s7 |

$H=0$: $\ell(S')\le|S'|-c(S')<|S'|$ for loopless $S'\ne\varnothing$; (V) vacuous [drv].
$T=0$: steps 1–9 with $\Pf(A')\to1$, $\deg_{S'}\Phi=H\ell=D\ell$ (reproduces BV 3.7, $T=0$).
Status: (V) at $T=1$ proved for all $H\ge0$; no gap; no imported input.

## 2. Checks

Run from REPO: `python3 subject/atlas/guard.py --rss 2000 --wall 1200 -- python3 subject/foundations/bv/check_V.py`; log `check_V.log`; 9.3 s, peak RSS 134 MB.
Exact over $\Q$ (sympy `QQ`, `bvlib` forms) at one random rational point $(t,\lambda)$ per $(G',S')$; random labels, orientations, edge orders.

| set | content | graphs | $(G',S')$, $n$ even | s1–s7 |
|---|---|---|---|---|
| P | non-admissible pieces $G_A$, $G/A$ of the $T=1$ composites of `check_quadratic.py`, $(1,1)$, $(2,1)$, $n=2$ (same composites and faces as BV 3.7: 754 piece instances) | 154 + 600 | 202 + 822 | all pass |
| T | all tight ($N=Dn+1$) connected loopless multigraphs, min degree $\ge2$, not locally admissible: $(1,1)$ $n=2,4$; $(2,1)$ $n=2$ | 3 + 263 + 8 | 5 + 669 + 20 | all pass |
| R | random hosts around cores: $(1,1)$ double edge, $K_4$ (non-series-parallel), two double edges, $\theta(1,1,1)$; $(2,1)$ triangle, bowtie, $\theta(2,2,2)$, double edge; $(3,1)$ square, triangle, $\theta(2,3,3)$; $N=Dn+1$ and $N\ge Dn+2$ | 54 + 36 + 18 | 108 | all pass |
| total | | 1136 | 1826 | 1826/1826 each |

Cases with odd $n$ ($\rho_n=0$): 114, not counted. Nontrivial ingredients ($\Pf(A')\ne0$ and $\Phi\ne0$): 1163, of which 1148 with $D\ell=|S'|$. $\deg_{S'}\Pf(A')=\ell$ attained in every case with $\Pf(A')\ne0$.
`htk.brute.density` $=0$ on all P and T cases (independent code).

Negative controls:

| # | variant | result |
|---|---|---|
| n1 | $S'$ saturated, $D\ell(S')=\lvert S'\rvert-1$ (incl. $S'=I'$), admissible graphs $(1,1)$ $n=2,4$, $(2,1)$ $n=2$: $\Xi$ basic, $\deg_{S'}\Xi\ge\lvert S'\rvert-1$ | 45 cases: basic 45/45, degree 45/45, $\Xi\ne0$ 41/45, $\Omega_{G'}\ne0$ 41/45, part of $S'$-degree $\lvert S'\rvert-1$ nonzero 41/45; basis law $W'=(\det g)^{1-H}W$ with $W\ne0$: 41/41 |
| n2a | $A\to\tilde A=-\frac12dM\wedge dM$ (no $M^{-1}$, $\iota_E\tilde A\ne0$), 1148 cases | degree bound 1148/1148; $\tilde\Xi$ non-basic and $\ne0$: 1071/1148 |
| n2b | $y\to y+\delta$ in $\Phi$ ($\delta$ random, no KVL) | degree bound 1148/1148; non-basic and $\ne0$: 1092/1148 |

n1: the degree bound alone ($D\ell=|S'|-1$) does not force $\Xi=0$. n2a, n2b: the degree bound without basicness does not force $\Xi=0$.

## 3. Files

- `V_T1.md` (this record), `V_block.tex` (Lemma `lem:V`, steps 1–6, axiomatic.sty macros), `check_V.py`, `check_V.log`.
- Uses `bvlib.py` (`omega`, `network`, `pfaffian`, `wedge`, `iota_E`, `composites`, `faces`, `Face`, `locally_admissible`, `enumerate_admissible`), `htk.Graph.fundamental_cycles`, `htk.brute.density`.
