# Wheels: $\mathcal P_q(W_n)$ at every integer $q$

Tags: [chk] script + log here; [drv]; [src]; [open]. LaTeX: `wheel_sharp.tex` (subsections `periods:ws-closed`, `periods:ws-sharp`). $V_n=\mathbb Q+\sum_{j=2}^{n-1}\mathbb Q\zeta(2j-1)$.

## 1. Sharp threshold [drv; chk]

$$\mathcal P_2(W_n)=\mathbb Q\zeta(2n-3),\qquad \mathcal P_q(W_n)=V_n\quad(q\ge3,\ n\ge3)$$
Strictness: Apéry only.

- $q=3$: $I_3=\Phi(N_0,N_1)$; histograms $H_n=T_n\cup\{(n,0)\}_{n\ge4}$, $T_n=\{1\le N_0,N_1\le n,\ N_0+N_1\ge n+1\}$ [chk check_histograms, $n\le12$].
- Generating function, $p=\sqrt{s^2-4x}$, $r=\sqrt{s^2-4y}$, $\sigma=\sqrt{(1+x+y)^2-4xy}$:
$$\sum x^{N_0-1}y^{N_1-1}F=\frac2{pr}\Big(\frac1{p+r-2}+\frac1{p+r+2}\Big)$$
- Closed form [chk check_closed_form, 292 cases]:
$$\Phi(N_0,N_1)=[x^{N_0-1}y^{N_1-1}]\Big(g_0+\sum_{w\ \rm odd=3}^{2N-5}g_w\zeta(w)\Big)+\tfrac1{12}\tbinom{2N-2}{N-1}\zeta(2N-5)$$
$$g_0=-\tfrac1{12}(2\sigma-1)(\sigma+1),\qquad g_w=\tfrac16\sigma(\sigma^2-1)\big[(\sigma-1)^{w-1}-\sigma^{w-1}\big],\qquad \Phi(N,0)=\tfrac1{12}\tbinom{2N-2}{N-1}(\zeta(2N-5)-\zeta(2N-3))$$
- Even-polynomial lemma (box coefficients vanish ⇒ $f\in\mathbb Q[\sigma^2]$, $\deg f\le n-2$) [drv; chk kernel dim, $n\le24$]; dual argument with odd pivots $[\sigma^w]g_w=(w-1)(w-2)/12$ [drv; chk $w\le59$].
- Formal rank $n-1$ for $n\le24$; $\mathcal P_2=\binom{2n-2}{n-1}\zeta(2n-3)$, $n\le15$; $\sum_TI_3(1+1_{E\setminus T})=P(W_n)$, $n\le8$ [chk check_span].
- Nesting $\mathcal P_3\subseteq\dots\subseteq\mathcal P_6$, ranks $n-1$ [chk check_qmono]. $q=3$ monomials = cotree shifts + radial, $n\le11$ [chk check_cotree].

## 2. Integer-index wheels [drv; chk check_criterion]

Margin $2\mu(S_{ij})=2(q-1)-[(c_i+d_i)-(c_j-d_j)]$; convergence iff $a_i,\rho_i\le q-1$, $\sum\rho_i>q$, $L\le q-2$ (0 disagreements with power counting). Closed value as finite sum of $\zeta(u)$ and harmonic numbers $H^{(u)}_{q-2-h}$. Half-integer $q$: $n$ even, $q\ge5/2$, value in $\pi^{n/2}(\mathbb Q+\dots+\mathbb Q\pi^{n-2})$.

## 3. Literature [src]

Broadhurst PLB 164 (1985) 356: $P(W_n)=\binom{2n-2}{n-1}\zeta(2n-3)$ (abstract; full text not read [open]); OUT-4102-18 = arXiv:1604.08027; Isaev NPB 662 (2003) 461; Borinsky–Schnetz JHEP 08 (2022) 291. No prior closed form for arbitrary integer indices or for the threshold.

## 4. Consequence

The $K_4$ $R_q$ lemma, the 18-row base range and the embedded-$K_4$ construction of Paper I are no longer needed.

## Replay (python-flint on `PYTHONPATH`)

| command | time |
|---|---|
| `./guard.sh check_closed_form.log 1200 3000 python3 check_closed_form.py 22` | 2 s |
| `./guard.sh check_histograms.log 1200 3000 python3 check_histograms.py 12` | 21 s |
| `./guard.sh check_span.log 1200 3000 python3 check_span.py 12 24 24 8` | 3 s |
| `./guard.sh check_qmono.log 1200 3000 python3 check_qmono.py` | 42 s |
| `./guard.sh check_criterion.log 1200 3000 python3 check_criterion.py` | 2 s |
| `./guard.sh check_cotree.log 1200 3000 python3 check_cotree.py 11` | 7 s |

Replayed 2026-12-08: logs equal up to timing lines.
