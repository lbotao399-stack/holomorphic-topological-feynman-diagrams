# $(Q^2)_{\hbar^5}=0$ on general matrix-cycle functionals

Tags: [chk] exact; [chk mod p] modulo $p_1=2^{31}-1$ or $p_2=2147483629$; [drv]; [open]. Scripts in `..` (`mc_general.py`, `mc_batch.py`, `mc_multi.py`, `rank_mc.py`, `order_five_ext.py`, `su2_exact.py`), `../../su2_direct.py`, `../../run_nilp5.py`, `explore/six-d-Q3/verify/fifth_order_multi.py`; logs in `logs/`; `guard.sh LOG MAXSEC MAXMB cmd...` caps wall time and RSS. python-flint on `PYTHONPATH`.

## 1. Replay as shipped [chk]

| command (cwd) | output |
|---|---|
| `python3 order_five.py` (`..`) | 148 compositions, 6 nonzero, certificate equal |
| `python3 su2_soft.py` (`..`) | $Q_0Q_4=275302052713/156764160000=-Q_4Q_0$ |
| `python3 controls.py` (`..`) | (336,20) (18720,32); 20; 126; 17376 |
| `python3 explore/six-d-Q3/verify/fifth_order.py` | `5 49 784 2058` |

## 2. Heat marks at independent time vectors [chk at points]

`fifth_order_multi.py`: all 72 graphs of orders 1–5, $K$ independent $(t,\lambda)$:
$$\mathrm{facet}_j=\rho\,t_j,\qquad \rho=(-1)^{\binom{n+1}{2}}\rho_{\rm brute},\qquad y_{\rm SP}=y_{\rm grounded},\qquad \textstyle\sum_{\rm spokes}y=1.$$

| run | $K$ | $t_{\max}$, $\lambda$ | heat marks (order 5 / all) | source-to-spoke (order 5 / all) |
|---|---|---|---|---|
| seed 20261207 | 16 | $10^4$, $\pm50$ | 12544 / 16752 | 32928 / 42208 |
| seed 77 | 8 | $10^9$, $\pm1000$ | 6272 / 8376 | 16464 / 21104 |

24 time vectors per five-loop graph.

## 3. Arbitrary cyclic words [chk mod p]

$\mathfrak{sl}_N$, $N\ge14$, cycle units $E_{12},\dots,E_{14,1}$; pattern $\pi\in\{d,s\}^{14}$ (six inputs, eight outputs), order $\tau$ of $(g_1,g_2,b,b,b,b)$ on the $d$-units, output momenta in $[-9,9]^3$. Shipped functional: $\pi=d^6s^8$, $\tau=(g_1,g_2,b,b,b,b)$. $2m$ boundaries admit trees with up to $m$ leaves.

Inner kernel of a composition, polynomial in the consumed source:
$$I_{\Gamma_b}(P)=\sum_{|k|\le b}c_k\prod_a\binom{P_a}{k_a},$$
Newton interpolation on $\binom{b+3}{3}$ simplex nodes, checked at $(7,-3,5)$, $(-4,6,2)$. Control: shipped functional reproduces `order_five.json` mod $p_1$.

$$R_\varphi=\sum_{a+b=5}\sum\kappa\kappa'E_\varphi=0\quad\text{for every }\varphi.$$

| prime | functionals | patterns (boundaries) | orders $\tau$ | nonzero composition values |
|---|---|---|---|---|
| $p_1$ | 55 | 48: 2 (1), 4 (6), 6 (44), 8 (3), 10 (1) | 25/30 | 5062 |
| $p_2$ | 8 | 6 boundaries | 8 | 742 |

`rank_mc.py` (`logs/rank_mc_p1.log`): $M$ (55 × 148) support 148/148, rank 55 (maximum 147); all 49 $G_5$ reached;
$$\sum_x\kappa_x\big(E(Q_0,G_{5.x})+E(G_{5.x},Q_0)\big)=-\sum_{a,b\ge1}\kappa\kappa'E:\quad\text{rank }49=\text{augmented rank},\quad \kappa_5=\sigma/|\mathrm{Aut}|.$$

Contiguous pattern over $\mathbb Q$ (`order_five_ext.py`): 30 orders × 2 random rational points, 60/60 residuals 0, rank 5 = 6 − 1; one free covector $k_w$ ($w=1..4$), 56 Newton coefficient sums 0 for $\tau_1$–$\tau_4$.

Replayed 2026-12-07 outside the run: `mc_general.py 5 ddddssdsssssds g1,b,g2,b,b,b <seed-2 momenta>` → residual 0, 46 values equal to `logs/mc_batch.jsonl`; `fifth_order_multi.py --K 8 --seed 77` → log equal.

## 4. su(2) at order four, soft functional [chk]

`su2_exact.py soft`: of 44 compositions, nonzero colour only in $Q_0|G_{4.10}$, $G_{1.1}|G_{3.5}$, $G_{2.2}|G_{2.2}$, $G_{3.5}|G_{1.1}$, $G_{4.10}|Q_0$ (69120, 138240, 138240, 138240, 77760 terms); two $T_1$ and ten $T_3$ leaves on ten vertices force a path [drv]. In all 414720 positive–positive terms the constant ghost sits on a zero-source output; zero-source lemma (`controls.py`) ⇒ kernel 0; 40/40 sampled exact kernels 0; control with ghost momentum $(-1,3,-1)$: 20/20 nonzero.
$$(Q^2)_{\hbar^4}=\kappa_{G_{4.10}}\big(E(Q_0,G_{4.10})+E(G_{4.10},Q_0)\big)=0.$$

## 5. Open

- Composition rank 147; polynomial identity in all momenta and jets: [drv] via the QME lemma.
- Direct order five in $\mathfrak{so}_5$, $\mathfrak{su}_3$, $\mathfrak{su}_2$: `run_nilp5.py` on $Q_0|G_{5.1}$ killed at 4.18 GB (chunk 1024) and 1200 s (chunk 32) (`logs/probe5_*`). $\mathfrak{gl}_N\hookrightarrow\mathfrak{so}_{2N}$ makes the $\mathfrak{sl}_N$ functionals $\mathfrak{so}_{28}$ functionals up to a common power of 2 [drv].
- su(2) order four with nonzero positive–positive compositions (~$5.6\times10^5$ exact path integrals).
