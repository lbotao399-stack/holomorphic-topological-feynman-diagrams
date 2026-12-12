# $Q^2=0$ on $\mathbb C^{3|2}$ at every order

Tags: [chk] exact check (script + log here); [drv] derived; [open]. Proof: [all_orders.tex](all_orders.tex).

## 1. Ordered odd Wick weights [drv; chk]

$$Q_n^{\rm heat}=\tfrac1{(2n+1)!}\{I^{2n+1},\cdot\},\qquad I=\tfrac i6\int\Omega\,V(\mathcal C,\mathcal C,\mathcal C),\qquad N=2n+1,\ E=3n+1$$
$$\tfrac1{N!}\tfrac1{E!}\partial_P^E(I^N\mathcal O)=\tfrac1{N!}\sum_{E\text{ pairs}}\prod_p\Delta_p,\qquad \Delta_e=P_e\partial_h\partial_t,\quad \Delta_{\bar e}=\Delta_e,\quad[\Delta_e,\Delta_{e'}]=0$$
$$V(\mathcal C_{\tau1},\mathcal C_{\tau2},\mathcal C_{\tau3})=\mathrm{sgn}(\tau)_{\rm odd}\,\mathrm{sgn}(\tau)_f\,V=V\ \Rightarrow\ \textstyle\prod_v\frac16\cdot6=1$$
$$T_{\pi G}=T_G\ \Rightarrow\ Q_n^{\rm heat}=\sum_\Gamma\frac{T_\Gamma}{|\mathrm{Aut}(\Gamma,r)|}$$
$$(-1)^{\binom{2n+1}{2}}(-1)^{\sum(p-1)}(-1)^{n(n+1)/2}\,i^{2n+1}(8\pi^3)^{-n}\ \Rightarrow\ T_\Gamma=\frac{i}{(8\pi^3)^n}\sigma_\Gamma\hat Q_\Gamma,\qquad \kappa_\Gamma=\frac{\sigma_\Gamma}{|\mathrm{Aut}(\Gamma,r)|}$$
(factor $i$ per vertex: convention reproducing $Q_0=i\hat Q_0$.)

`wick_orbit.py`: $\sigma(L)=\sigma_\Gamma$ on all 3, 120, 13230, 2903040 labelled graphs ($n=1..4$); 200 random labellings per class at $n=5,6,7$ (49, 180, 694 classes).
$$\sum_\Gamma|\mathrm{Aut}|^{-1}=\tfrac12,\ 1,\ \tfrac{21}8,\ 8,\ \tfrac{429}{16},\ 96,\ \tfrac{46189}{128}\quad(n=1..7)$$
Agreement: 8 fitted weights; all 49 in `five_loop_periods.jsonl`; 72 in `fifth_order.json`; unique mod-$p$ solution of [order_five_general](../../physics/6d-nilpotency/matrix_cycle/order_five_general/REPORT.md). Weights through $n=7$: `weights_n7.json`.

## 2. All-order theorem [drv; lemmas chk through n = 6; adversarial check: not refuted]

- Graphs: a cycle avoiding the root vanishes (odd deltas); component bound ⇒ rooted classes $R_n$, $|R_n|=1,2,5,15,49$.
- Marked form: $(-1)^nU^{-3}\mathcal E_j=\sigma_T(-1)^j\det[\partial y_{c,\mu}/\partial t_e]_{(c,\mu),e\ne j}$; `marked_order6.py`: 180 graphs, 3420 heat marks, 10080 source-to-spoke coefficients at $n=6$ (all 784 heat marks $n\le5$ earlier).
- $\{I,I\}=0$; $\{I^k\}$, $k\ge4$: $b_1=(k-2)/2\ge1$ ⇒ cycle ⇒ 0; $\{I^r,\mathcal O\}=0$ for $r$ even; $\frac1{N!}\binom N{2b+1}=\frac1{(2a+1)!(2b+1)!}$.
$$\sum_{a+b=n}Q_aQ_b\mathcal O=0\qquad\forall n,\ \forall\text{ metric Lie algebras},\ \forall\text{ jets}.$$

$\mathbb C^{4|1}$: the [eight-dimensional continuation](../../taxonomy/8d-order-three/all-orders-sign/REPORT.md) fixes $\epsilon_n=(-1)^{n(n-1)/2}$ and weights $\epsilon_n/|\operatorname{Aut}(\Gamma,r)|$ at every order. An individual operator has $3n+1$ bulk vertices; the quadratic identity has $3n+2$ total interaction vertices, with $r\equiv1\pmod3$. The even-dimensional marked-form proof includes the graded heat-mark factor $(-1)^j$ and the exact geometric normalization, including the classical factor $1/2$. Its exact replay covers all 79 rooted classes through order four, with 1,259 nonzero marked comparisons and 18,210 physical parity comparisons. The all-order consequence remains [drv] through the cited heat theorem and face factorization. This continuation supersedes the previously open eight-dimensional sign in `all_orders.tex`.

Gap closure (`all_orders_gaps.tex`, merged into `all_orders.tex`): subgraph bound by the antiholomorphic Euler field + heat-edge degree count (= Wang 2401.08113 Prop. 5, $d=3$); $R_0$ (degree 1, slot factor $\tfrac12$); marked-form lemma proved (Jacobi complementary minors, cotree Jacobian, Gaussian evaluation at the classical currents); common constant derived for all $n\ge0$:
$$Q^{\rm heat}_n=-A_0(8\pi^3A_1)^nQ_n\quad(c_\Omega=8,\ A_0=1:\ Q^{\rm heat}_n=-Q_n)$$
so the order-2, 3, 5 Ward fits are checks of $c_0c_n=c_ac_b$, not inputs; application of Wang Thm 7 ($d=3$, Laman, sign $+1$): odd-delta $\theta$-factorization, face currents, coefficient count; $\{I^k\}$: $k$ odd no term, $k=2$ Jacobi, $k\ge4$ even $b_1\ge1$. [cited, not re-proved] Wang Prop. 9 dictionary; $\widehat Q_0=\tfrac12R_0$ rederived on the $c$ component only.

`verify_enum_rooted.py` (classes $1,2,5,15,49,180$ from the definitions), `verify_marked.py` (all 4467 heat marks $n\le6$; exact Grassmann $n\le3$, cross-product factorization mod $2^{61}-1$ $n\le6$; negative control without $(-1)^j$ fails) [chk].

## 3. Exact order-three certificate [chk]

`exact_rank3.py` ($\mathfrak{so}_5$, four $b$): 5×5 minor
$$\det=\frac{468010953282366586163808184311680353117148203108867982470081333}{13710594150236160000},\qquad 2^{21}3^{21}5^4\ \text{in the denominator},\quad \det\bmod101=6,$$
rank 5, augmented rank 5, solution $(-\tfrac12,\tfrac12,-1,\tfrac18,-\tfrac12)$. Replayed 2026-12-07: log equal.

## Replay

| command | time | peak |
|---|---|---|
| `./guard.sh exact_rank3.log 1200 3000 python3 exact_rank3.py` | 100 s | 86 MB |
| `./guard.sh wick_orbit.log 1200 3000 python3 wick_orbit.py 4 7 200 20261207` | 145 s | 1.3 GB |
| `./guard.sh marked_order6.log 1200 3000 python3 marked_order6.py 20261207 6` | 203 s | 92 MB |

| `./guard.sh verify_enum_rooted.log 1200 3000 python3 -I verify_enum_rooted.py 6` | 22 s | 49 MB |
| `./guard.sh verify_marked.log 1200 3000 python3 -I verify_marked.py 20261208 6 3` | 48 s | 106 MB |

python-flint on `PYTHONPATH`. Replayed 2026-12-08 (verify_enum_rooted, verify_marked): logs equal up to timing.
