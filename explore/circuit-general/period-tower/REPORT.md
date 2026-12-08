# The period tower $P_q(G)$ of primitive cores

Tags: [chk] script + log here; [drv]; [src]; [open]. LaTeX for Paper I: `paper_I_replacements.tex` (blocks A–F), `tower_table.tex`.

## 1. Table [chk tower_table.py]

Rank = exact $\mathbb Q$-rank of coefficient vectors in $1,\zeta_3,\zeta_5,\zeta_3^2,\zeta_7,\zeta_3\zeta_5,\zeta_9,\zeta_3^3$ ($\dim_{\mathbb Q}P_q\le$ rank, equality iff these constants are independent; equality of spans unconditional). $w_{\max}=\min(2h-3,2|V|-5)$.

| core | ranks $q=2,3,\dots$ | top span | $q^*$ | $w/w_{\max}$ |
|---|---|---|---|---|
| $K_4$ | 1, 2 ($q\le7$) | $1,\zeta_3$ | 3 thm | 3/3 |
| $W_4$ | 1, 3 | $1,\zeta_3,\zeta_5$ | 3 thm | 5/5 |
| prism | 0, 3 ($q\le9$) | $1,\zeta_3,\zeta_5$ | 3 thm | 5/5 |
| $K_{3,3}$ | 0, 2 ($\zeta_3,\zeta_5$), 3 | $1,\zeta_3,\zeta_5$ | 4 thm | 5/5 |
| $K_5$ | 0, 2, 3 | $1,\zeta_3,\zeta_5$ | 4 thm | 5/5 |
| $K_5-e$ | 0, 3, 3 | $1,\zeta_3,\zeta_5$ | 3 thm (duality) | 5/5 |
| $W_5$ | 1, 4 | $+\zeta_7$ | 3 thm | 7/7 |
| $W_6$ | 1, 5 | $+\zeta_9$ | 3 thm | 9/9 |
| $Z_5$ | 1, 5 | $1,\zeta_3,\zeta_5,\zeta_3^2,\zeta_7$ | 3 obs | 7/7 |
| $K_{3,3}+e$ | 1, 4 | $1,\zeta_3,\zeta_5,\zeta_3^2$ | 3 obs | 6/7 |
| $K_4\oplus_2K_4$, $V_7^{(1)}$ | 1/0, 3 | $1,\zeta_3,\zeta_3^2$ | 3 thm (2-sum) | 6/7 |
| $V_8^{(0)}$ | 0, 0, 3 | | 4 thm (2-sum) | |
| $V_7^{(0,2,3)}$, $V_8^{(1)}$ | 0, 5 | $1,\zeta_3,\zeta_5,\zeta_3^2,\zeta_7$ | | 7/7 |
| $V_8^{(2)}$, cube, Wagner | $q=3$: 4 (no 1), $q=4$: 5 | | 4 obs | |
| six-loop $K_5$-cores 338, 583, 588, 591, 601 | $\ge7$ (partial) | weight 9 $\propto\zeta_9+\tfrac{72}{1063}\zeta_3^3=\tfrac9{1063}P_{6,2}$ | | |

Weight bound and nesting $P_q\subseteq P_{q+1}$ hold on every core.

## 2. Minor monotonicity [drv; chk minors.py]

$$I_{q-1}(G/e;\beta)=(q-1)\sum_{C\ni e}I_q(G;\beta\oplus0_e+1_C),\qquad I_{q-1}(G\setminus e;\beta)=(q-1)\sum_{T\ni e}I_q(G;\beta\oplus(q-1)_e+1_{E\setminus T})$$
(Stokes in $t_e$, Tonelli) + Brylawski–Seymour connected minors ⇒
$$P_q(G')\subseteq P_{q+|E|-|E'|}(G),\qquad P_\infty(G')\subseteq P_\infty(G).$$
Fixed level false: $P_2(K_4)=\mathbb Q\zeta_3\not\subseteq P_2(\text{prism})=0$. 3301 identity checks (prism, $K_{3,3}$, $K_5$, $K_{3,3}+e$, $Z_5$), 0 mismatches; 230 minor pairs, 87 stable checks hold.

## 3. Wheels at $q=3$ [chk wheels_q3.py]

$\mathrm{rank}\,P_3(W_n)=n-1$, $n=3..10$; star–triangle $W_n\to W_{n-1}$: 14,978 equalities, 0 failures. Uniform proof: [wheel-sharp](../wheel-sharp/).

## 4. Finite span via $\mathrm{mot}_G$ [src]

Brown, CNTP 11 (2017), Def. 6.4, Lemma 6.12 (6.15) with $A=q$, $B=0$, Def. 7.3; $\mathrm{mot}_G$ independent of $q$ ⇒ $P_\infty(G)\subseteq\mathrm{Per}(\mathrm{mot}_G)$ (credit Bloch–Esnault–Kreimer, CMP 267 (2006)).

## 5. Three constants [src [../k5-boundary/four_dimensions.md](../k5-boundary/four_dimensions.md)]

$P_q\subseteq\mathbb Q+\mathbb Q\zeta_3+\mathbb Q\zeta_5$ for prism, $K_5-e$, $K_{3,3}$, $K_5$; equality for $q\ge3,3,4,4$; $P_{q\le2}=0$; $P_3(K_{3,3})=P_3(K_5)=\mathbb Q\zeta_3+\mathbb Q\zeta_5$. Inputs: IBP (Chetyrkin–Tkachov, FORCER), G-scheme three-loop masters (Baikov–Chetyrkin), Apéry. Determinants $5/36$, $-67/38880$, $-1/3240$. Corollary ($q=n+2+m$): kernels with core banana, $K_4$, $W_4$, prism, $K_{3,3}$, $K_5-e$, $K_5$ have source coefficients in $\mathbb Q+\mathbb Q\zeta_3+\mathbb Q\zeta_5$.

$K_{3,3}$ plateau: $0=P_2\subsetneq P_3=\mathbb Q\zeta_3+\mathbb Q\zeta_5\subseteq P_4=P_5=\dots$ (strict iff $1\notin\mathbb Q\zeta_3+\mathbb Q\zeta_5$) [open].

## 6. Prism tables at $q=7,8$ [chk xcheck_prism_dual.py]

Graphical functions on the dual $K_5-e$, $\beta=q-\alpha$ (no prism, no relations): $q=7$ 40/40, $q=8$ 30/30.

## 7. $\zeta_3^2$ in five-loop $H=2$ kernels

[chk] `fiveloop/run_d2.jsonl`: kernel #64 ($K_4\oplus_2K_4$) $\zeta_3^2$ coefficient $-76297/6125$; #69 ($V_7^{(1)}$) $8907/4900$ — 2-sums, product of two $K_4$ values.
[chk zeta3sq_channel.py] $K_{3,3}+e$: $\zeta_3^2\ne0$ on 8/18, 215/429, 2217/4662 orbits ($q=3,4,5$); 0 on every star orbit [drv: star relation maps to $K_5$ or $K_5-e$ + parallel pair].
[open] forest-finite-jets core $K_{3,3}+e$ ($q=7$): 10,045 of 12,014 monomials satisfy no star condition; 3-connected cores ($Z_5$, $K_{3,3}+e$, $V_7^{(0,2,3)}$): kernels #49, 51, 53, 54, 57, 58, 61, 65–68.

## Replay (python-flint on `PYTHONPATH`)

| command | time |
|---|---|
| `./guard.sh tower_table.log 1200 3000 python3 tower_table.py` | 47 s |
| `./guard.sh minors.log 1200 3000 python3 minors.py` | 10 s |
| `./guard.sh wheels_q3.log 1200 3000 python3 wheels_q3.py 10` | 3 s |
| `./guard.sh xcheck_prism_q7.log 1150 3000 python3 xcheck_prism_dual.py 7 40 20261207` | 530 s |
| `./guard.sh xcheck_prism_q8.log 1150 3000 python3 xcheck_prism_dual.py 8 30 20261208` | 844 s |
| `./guard.sh zeta3sq_channel.log 1100 3000 python3 zeta3sq_channel.py` | 2 s |

Replayed 2026-12-07 (tower_table, minors, wheels_q3, zeta3sq_channel): logs equal.
