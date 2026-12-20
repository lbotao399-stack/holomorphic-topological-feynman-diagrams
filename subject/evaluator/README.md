# evaluate(): single entry point for $K_\Gamma$

[Third review, fixes and replay](review3/README.md) · [bulk](review3/bulk/) · [mixed](review3/mixed/)

[evaluate.py](evaluate.py) · [tests.py](tests.py) → [tests.log](tests.log), [tests_review.log](tests_review.log), [tests_c1.log](tests_c1.log) · [bench.py](bench.py) → [bench.log](bench.log), [bench.json](bench.json) · [review_scan.py](review_scan.py) → [review_scan.log](review_scan.log) · [REVIEW.md](REVIEW.md) · [htk conventions](../../code/htk/CONVENTIONS.md)

The [full suite](tests_all_orders.log) requires `psutil` for the determinant memory guard and the forced-budget tests. The [all-order route](../foundations/periods/check_kernel.log) has a separate exact replay.

```
export PATH=/Users/libotao/MinerU/.venv/bin:$PATH
export PYTHONPATH=$HOME/Library/Python/3.13/lib/python/site-packages:REPO/code
cd REPO/subject/evaluator
python3 ../atlas/guard.py --rss 3000 --wall 1200 -- python3 tests.py > tests.log        # exit 0 iff all PASS (pre-review run)
for g in closed,atlas,t1 kappa,t2,defects,series,errors review; do                        # review run, 3 jobs
  python3 ../atlas/guard.py --rss 2000 --wall 1200 -- python3 tests.py --groups $g      # -> tests_review.log
done
for g in closed,atlas,t1 kappa,t2,defects,series,errors review,c1; do                     # C1 run, 3 jobs
  PYTHONDONTWRITEBYTECODE=1 python3 ../atlas/guard.py --rss 2000 --wall 1200 -- python3 tests.py --groups $g  # -> tests_c1.log
done
python3 ../atlas/guard.py --rss 2000 --wall 1200 -- python3 review_scan.py --shard K/S  # -> review_scan.jsonl
python3 review_scan.py --summary                                                          # -> review_scan.log
for s in 0:20 20:40 40:60 60:80 80:100 100:124; do
  python3 ../atlas/guard.py --rss 3000 --wall 1200 -- python3 bench.py --slice $s       # -> bench.jsonl
done
python3 bench.py                                                                          # -> bench.log, bench.json
```

## 1. API

```python
from evaluate import evaluate, cost_estimate, Result, UnsupportedCase
r = evaluate(edges, H, T, lam, kappa=None, word=None, fixed=None, method="auto", *,
             cutoffs=None, width=None, max_cells=None, period_timeout=180, polynomial_budget=1,
             escalate=True, rss_limit=1500, wall_limit=None, boundary=None, mixed=None)
c = cost_estimate(edges, H, T, lam=None, kappa=None, word=None, fixed=None, method="auto", *,
                  cutoffs=None, width=None, level=None, boundary=None, mixed=None, polynomial_budget=1,
                  escalate=True, rss_limit=1500, wall_limit=None)           # §6.1, nothing integrated
```

| argument | value |
|---|---|
| `edges` | list of $(e(0),e(1))$, vertices $0..nv-1$, $nv=1+\max$ label; or `htk.Graph` |
| `H, T` | nonnegative integral holomorphic and topological dimensions |
| `lam` | $\lambda_v\in\mathbb Q^H$: $nv-1$ non-root rows, or $nv$ rows with $\sum_v\lambda_v=0$, or `{v: row}`; `None` iff $H=0$ |
| `kappa` | $\kappa_v\in\mathbb Q^T$, same formats, $\sum_v\kappa_v=0$; requires $T\ge1$ |
| `word` | bulk: $((e_1,i_1),(e_2,i_2),\dots)$ or `{(e,i): p}`, $e,i\in\mathbb Z$ (integral rationals accepted, as $p$), $0\le i<H$, $p\in\mathbb Z_{\ge0}$, $p=0$ entries dropped (every route); defect: dict (§4) |
| `fixed` | `None` (bulk) or ordered list of fixed vertices (§4) |
| `method` | `auto`, `exact`, `series-parallel`, `periods`, `series`, `g-series`, `boundary`, `oracle` (§3) |
| `cutoffs` | $(\varepsilon,L)$ or $(\varepsilon,$`None`$)$: heat boundary $\min_et_e=\varepsilon$, $t\le L$; `method` $\in\{$`auto`, `boundary`$\}$ |
| `width` | positive exact rational for certified enclosures. Floats and booleans are rejected. |
| `max_cells` | cell budget of the enclosure |
| `period_timeout` | seconds, scalar-period worker |
| `polynomial_budget` | positive integer $k$: `BulkPolynomial` limits $(\texttt{max\_terms},\texttt{max\_total\_terms},\texttt{max\_minors})=k\cdot(10^6,3\cdot10^6,10^5)$ (first exact attempt) |
| `escalate` | after a polynomial budget failure ($k<10$): attempts with `ESCALATION_OPTIONS` $=(10^7,4\cdot10^7,10^6)$, Bareiss then Laplace determinants (§3) |
| `rss_limit`, `wall_limit` | MB, s (`None`: no limit): every exact bulk attempt, `series-parallel`, `oracle` run in a forked child (own process group, period workers included), killed beyond either limit; RSS of the child tree (`ps`, every 0.2 s, every 0.05 s above `rss_limit`/2; parent not counted); both `None`: in process |
| `boundary` | dict: boundary vertices, image propagators, fixed $t$ (§4b); `method` $\in\{$`auto`, `exact`$\}$ |
| `mixed` | ordered axes, position-space heat kernels and real words (§4c) |

`Result`:

| field | value |
|---|---|
| `method` | dispatch label (§3) |
| `kind` | `exact`, `series`, `interval`, `numeric`, `form` (§4b) |
| `route` | htk route string / class |
| `value` | `exact`: `{label: Fraction}`, $K=\sum_{\rm label}q_{\rm label}\cdot{\rm label}$, label $\in\{1,\ \pi^k,\ \sqrt\pi^{\,2k+1},\ \zeta_3,\ \zeta_5,\ \zeta_3^2,\ \pi^k\zeta_m,\dots\}$ written `1`, `pi^k`, `sqrtpi^k`, `z3`, `z3*z3`, `pi^2*z3`; `numeric`: `{"1": float}` |
| `interval` | $(\ell,u)\in\mathbb Q^2$, $\ell\le K\le u$ (certified) |
| `series` | `.enclose(width)` and `.interval(level)`. Local bulk series also have `.terms(last)`. Unbounded positive-loop `fourier-boundary` intervals require `upper_cutoff`. |
| `error` | oracle error estimate (not certified) |
| `phase_power` | `fourier-boundary`: interval bounds the real coefficient of $i^{\,nT\bmod 4}$ |
| `n, N, H, T` | loops, edges |
| `evidence` | htk evidence (route data, fallback reason, enclosure cells) |
| `as_sympy()`, `float()`, `enclose(width)`, `physical(c)` | $K$ in sympy; float; certified enclosure; $F_\Gamma$ |

Exceptions: `ValueError` (input outside the definition of $K_\Gamma$), `UnsupportedCase(NotImplementedError)` (case outside every htk route, message names it). Bulk inputs (`lam`, `word`) are validated by `check_bulk_inputs(G, H, T, lam, word)` (htk `source_vectors`, word slots) before any route, `sparsity-zero` included; shared with `cost_estimate` and `subject/fast`.

## 2. Conventions

$$
B_{ev}=\delta_{v,e(0)}-\delta_{v,e(1)}\ (v<\mathrm{root}=nv-1),\qquad t\,y=B\varphi,\qquad B^{\mathsf T}y=\lambda,\qquad \lambda_{\rm root}=-\sum_{v<\rm root}\lambda_v ,
$$

$$
N=|I|,\qquad n=N-nv+1,\qquad N-1=n(H+T),\qquad M=CtC^{\mathsf T},\quad U=\det M,\quad \det\binom{B^{\mathsf T}}{C}>0,
$$

$$
\Omega_\Gamma=U^{-H}\rho_n(M)^T\wedge\prod_{i=1}^H\prod_{r=1}^n\psi^i_r,\qquad \psi^i_r=\sum_eC_{re}y^i_edt_e,\qquad \rho_n(M)=(\det M)^{-1/2}\mathrm{Pf}\bigl(-\tfrac12dM\,M^{-1}dM\bigr),
$$

$$
K_\Gamma[\text{word}](\lambda)=\int_{\mathbb{RP}^{N-1}_{>0}}\Omega_\Gamma\prod_{(e,i)\in\text{word}}y^i_e=\Bigl(\prod_{(e,i)}-\partial_{z^i_e}\Bigr)K_\Gamma(\lambda;z)\Big|_{z=0},\qquad \mathbb{RP}^{N-1}_{>0}\ \text{oriented by}\ \iota_E\textstyle\prod_edt_e .
$$

| operation | $K_\Gamma\to$ |
|---|---|
| reverse $k$ edges | $(-1)^{(H+T)k}K_\Gamma$, and $(-1)$ per word slot on a reversed edge ($y_e\to-y_e$) |
| permute edge order by $\pi$ | $\mathrm{sgn}(\pi)^{H+T+1}K_\Gamma$ |
| relabel vertices by $\pi$ (root = last label) | $\mathrm{sgn}(\pi)^{H+T}K_\Gamma$ |

Zero loops ($N=1$, $nv=2$): $C$ is empty, $\det\binom{B^{\mathsf T}}{C}=\det B^{\mathsf T}=:\chi=\pm1$ (edge $(0,1)$: $+1$; $(1,0)$: $-1$). The cycle-basis rule of [CONVENTIONS §2.1](../../code/htk/CONVENTIONS.md#21-change-of-cycle-basis), $K_\Gamma=\sigma_T^{H+T}K_\Gamma[C_T]$ with $\sigma_T=\det B$ at $n=0$, fixes

$$
\Omega_{\rm tree}=\chi^{H+T},\qquad K_{\rm tree}[\text{word}]=\chi^{H+T}\prod_{(e,i)}y^i_e ,
$$

the only $n=0$ normalization for which the three rules above hold. The sign is included once in htk. At finite cutoffs $\min t=\varepsilon$ fixes the single time, so the result for Fourier momentum $\kappa_0$ on vertex 0 is
$$
K_{\rm tree}[\text{word}]\exp\left(-\varepsilon\|\kappa_0\|^2\right).
$$
It has no tail and is independent of $L\ge\varepsilon$. [Orientation checks](check_orientation.py).

Topological momenta: local value ($\varepsilon\to0$) $K_\Gamma(\lambda,\kappa)=K_\Gamma(\lambda,0)$; with `cutoffs`

$$
K^{\varepsilon,L}_\Gamma=\int_{\min_et_e=\varepsilon,\ t\le L}D_\kappa(t)\,\iota_E\textstyle\bigwedge_edt_e,\qquad D_\kappa\propto e^{-P}U^{-H-T/2},\quad P=\operatorname{tr}(\kappa^{\mathsf T}\Lambda^{-1}\kappa),
$$

`interval` bounds $\mathrm{Re}\,(i^{-\,nT\bmod4}K^{\varepsilon,L}_\Gamma)$ ([bulk-fourier](../../explore/circuit-general/bulk-fourier/README.md), [bulk-fourier-api](../../explore/circuit-general/bulk-fourier-api/README.md)).

Physical normalization ([CONVENTIONS §3](../../code/htk/CONVENTIONS.md#3-relation-to-the-source-notes)): `r.physical(c)`

$$
F_\Gamma=(-1)^{n(n+1)/2}\,c^n\,K_\Gamma,
$$

| source | $(H,T)$ | $c$ (`htk.conventions.raw_factor(source,1)`) |
|---|---|---|
| S1 | $(2,0)$ | $-1/(8\pi^2)$ |
| S2 | $(3,0)$ | $-1/(8\pi^3)$ |
| S3 | $(5,1)$ | $-i/(64\pi^{11/2})$ |

## 3. Dispatch and supported domain

`method="auto"`, `fixed=None`; $D=H+T$; all routes retain every source component and every word slot.

| $T$ | $n$ | graph | $\kappa$ | `method` label | `kind` | value |
|---|---|---|---|---|---|---|
| any | $0$ | single edge | any | `single-edge` (every `method`) | exact | $\chi^{H+T}\prod_{(e,i)}y^i_e$ |
| any ($D\ge2$) | $\ge1$ | tight, not admissible | $0$ | `sparsity-zero` (every `method`) | exact | $0$ (Cor. 9.5) |
| any | any | `boundary` given | any | `half-space-images` | form | Thm 4.7 fibre integral at fixed $t$ (§4b) |
| $\ge2$ | $\ge1$ | admissible | any | `local-vanishing` | exact | $0$ |
| $1$ | odd | admissible | any | `local-vanishing` | exact | $0$ |
| $1$ | even | series-parallel | any | `series-parallel` | exact | $\sum_kq_k\pi^k$ |
| $1$ ($H=1$) | $4$; $6$ | prism, $K_{3,3}$ ($|{\rm word}|\le1$); subdivided $K_{3,4}$ (word $=\emptyset$) | any | `saved-source-polynomial` | exact | $\sum_kq_k\pi^k$ |
| $1$ ($H=1$) | $\ge6$ | odd source symmetry / parallel paths | any | `odd-symmetry-zero`, `parallel-paths` | exact | $0$; $\sum_kq_k\sqrt\pi^{\,k}$ |
| $1$ | even | non-SP, polynomial within an attempt's budget, periods known | any | `scalar-periods` | exact | $\pi^k$, $\zeta$ |
| $1$ | even, $\le5$ (proof scope) | otherwise | any | `local-fourier-circuit` | series | certified $[\ell,u]\ni K$ |
| $0$ | $\ge1$ | series-parallel | — | `series-parallel` | exact | $\mathbb Q$ |
| $0$ | $\ge1$ | non-SP, polynomial within an attempt's budget, periods known | — | `scalar-periods`, `zero-polynomial`, `series-fibre-zero`, `series-fibres` | exact | $\mathbb Q+\mathbb Q\zeta_3+\mathbb Q\zeta_5+\mathbb Q\zeta_3^2$ |
| $0$ | $\ge1$ | otherwise | — | `holomorphic-cube-series` | series | certified $[\ell,u]\ni K$ |
| $\ge1$ | $\ge1$ | admissible, `cutoffs` | any | `fourier-boundary` | series | certified $[\ell,u]\ni\mathrm{Re}\,i^{-nT}K^{\varepsilon,L}$ |

Exact attempts ($n\ge1$, $T\le1$, no zero route): `evaluate_bulk` in a guarded child per attempt (`rss_limit`, `wall_limit`); `BulkPolynomial` determinants of size $\le$ `LAPLACE_MAX` $=8$ by Laplace expansion (`LaplaceBulkPolynomial`, same polynomial as Bareiss, recipe of [build_values_computed.py](../atlas/build_values_computed.py)) except in attempt 2:

| attempt | `polynomial_options` | determinant | runs if |
|---|---|---|---|
| 1 | `polynomial_budget` $k$ | Laplace | always |
| 2 | `ESCALATION_OPTIONS` $=(10^7,4\cdot10^7,10^6)$ | Bareiss (htk) | `escalate`, $k<10$, attempt 1: budget exceeded or killed |
| 3 | `ESCALATION_OPTIONS` | Laplace | `escalate`, $k<10$, attempt 2: budget exceeded or killed |

A killed `auto` attempt on a series-parallel graph is repeated with `route="periods"` (global polynomial instead of `sp_reduce`). Missing period or no attempt left: `holomorphic-cube-series` / `local-fourier-circuit` (built in process) with `evidence["reason"]`; `evidence["guard"]` lists every attempt (route, stage, status, peak MB, seconds).

Explicit `method`:

| `method` | action |
|---|---|
| `exact` | `auto`; `UnsupportedCase` if only a series exists or every attempt was killed |
| `series-parallel` | `spred.sp_reduce(G, D).integrate` (2 random density controls) in a guarded child; `UnsupportedCase` if not SP or killed |
| `periods` | attempts 1–3 with `evaluate_bulk(route="periods")`: `BulkPolynomial` + scalar periods, no SP / saved-bank shortcut; `UnsupportedCase` if no exact value |
| `series` | `evaluate_bulk(route="circuit")`: `HolomorphicCubes` ($T=0$), `ExactLocalFourierKernel` ($T=1$, $n$ even); exact zero routes unchanged |
| `g-series` | [Rational coefficient series](../foundations/periods/ALL_ORDERS.md) at every loop order, with or without local Fourier momenta. No finite heat cutoffs or fixed vertices. |
| `boundary` | `ExactFourierBoundary` (requires `cutoffs`) |
| `oracle` | `htk.oracle.kernel` lattice rule in a guarded child, $T\in\{0,1\}$, $\kappa=0$; numeric, not certified |

Admissibility: $(D-1)|I_S|\le D|V_S|-D-1$ on every subgraph ([atlas](../atlas/README.md)) $\iff$ $(D-1)\Gamma$ $(D,D+1)$-tight. $D\ge2$, $\kappa=0$, no `cutoffs`: $(D,D+1)$ pebble game on $(D-1)\Gamma$ first (`sparsity_tight`, [pebble.py](../foundations/checks/pebble.py) `pebble_tight`); not tight → `sparsity-zero`, `route="sparsity (Cor. 9.5)"`, before any other method. The htk check uses endpoint capacities for arbitrary graph size, including finite cutoffs.

Charge $D-1$ copies of each processed edge to its endpoints with capacity $D$ per vertex. Orient a copy from the charged endpoint. Before adding an edge $uv$, move all charges off $u,v$ by reversing paths from either endpoint to spare capacity elsewhere. On success charge the new copies to $u$. Any vertex set containing both endpoints has at most $D-1$ charges on that pair and $D$ on each other vertex, which proves its inequality. Other sets keep their old internal edges. If blocked, take all vertices reachable from the pair. Every charge there is internal, every vertex except $u,v$ is full, and the pair retains at least one charge. The new edge would give at least $D(|V_S|-2)+1+(D-1)=D|V_S|-D$ internal copies, proving rejection. Each transfer removes at least one charge from the pair. This gives at most $2DN$ searches of the oriented support. At $D=1$ the inequality is automatic.

For $D=1$ the only connected tight graphs have two vertices. Let $m_e$ count slots of edge $e$ in the word, $|m|$ their total, and $R$ the set of reversed edges relative to $0\to1$. For `auto` and `exact` the two evaluations cost $O(N+|m|)$ arithmetic operations.

* At $(1,0)$ the conductances $1/t_e$ normalized to sum to one are the fractions of the total current. Their simplex measure is the positive current Jacobian times $\lambda_0^n$ in the all-forward orientation. Dirichlet integration gives
$$
K=(-1)^{|R|+\sum_{\substack{e\in R\\\mathrm{reversed\ edges}}}m_e}
  \lambda_0^{n+|m|}\frac{\prod_e m_e!}{(n+|m|)!}.
$$
* At $(0,1)$ the [heat primitive](../foundations/bv/marked/tqm.md) gives $(-1)^{|R|}\pi^{n/2}$ at even $n$ and zero at odd $n$. The local result is independent of balanced Fourier momenta.

The [Fourier implementation](../../code/htk/bulk_fourier_boundary.py) prepares both the bare polynomial and every current insertion in one budget. Failure in either step selects the complete circuit for `auto`. An explicit `polynomial` request propagates the budget exception.

### 3.1. Rational enclosures at all loop orders

For the local bulk limit with rational balanced momenta and a
finite holomorphic word, `method="g-series"` bypasses the
period table. It uses the pebble
test for $D\ge2$, including when $\kappa\ne0$. In that case
non-admissible graphs are rejected. Local Fourier independence
does not hold for the finite heat integral.

From this directory, with python-flint,

```python
from evaluate import evaluate, cost_estimate
from fractions import Fraction

edges = [(0, 1), (1, 3), (0, 2), (2, 3), (0, 3)]
args = dict(H=1, T=1, lam=[[1], [1], [1]], kappa={0: [2]}, method="g-series")
r = evaluate(edges, **args)
width = Fraction(1, 2**32)
j = r.series.required_order(width, max_cells=100)
cost = cost_estimate(edges, level=j, **args)["bound"]
lo, hi = r.enclose(width, max_cells=cost["series_cells"])
assert hi - lo <= width
```

The exact result here is $-\pi/3$. A positive-loop series is
lazy until preparation, enclosure or iteration. The tree,
sparsity and parity rules can return `kind="exact"` directly.
The object `r.series` exposes `prepare()`, `interval(level)`,
`terms(last)` and `enclose(width)`. Levels begin at zero.
`required_order` uses a rational error formula without computing
polynomial moments. The returned order suffices without any
empirical convergence criterion.

In [the cost bound](../foundations/periods/cost.md), read
`samples` as the exact number of Newton nodes, `periods`
as an upper bound after all chain integrations, and
`series_cells` at a specified level as samples plus an upper
bound on the number of ordered sector coefficients.
`max_cells` checks this work count with the actual number of
surviving periods once known. A rejected call may be retried
with a higher cap. These counters do not limit RAM. Use
`cost_estimate` before attempting a large graph. The number of
orders of the remaining edges can be factorial.
[Tests and replay](../foundations/periods/cost.md#replay).

## 4. Fixed vertices (line defects), $(H,T)=(3,0)$

`fixed=[d_1,..,d_{m+1}]`; graph = caterpillar: bulk spine $s_1-\dots-s_{m+1}$, spokes $s_i-d_i$; $d_i$ on one holomorphic line $\{z^2=z^3=0\}$; `lam=None`, `kappa=None`. Edge order and orientation are not used.

| `word` | $m$ | `method` label | value | source |
|---|---|---|---|---|
| `{"hol": (r,t,m,n), "bar": (k,h,l,j), "tangent": (p,q)}` (default `tangent` $(1,0)$) | $1$ | `defect-gauge-box` | $\pi^2(w-z)\mathcal M/d\bar z_0=\sum_jc_j\,w^{p+q-j}z^j$ as `{"w^a*z^b": c}`; $d_1=(w,0,0)$, $d_2=(z,0,0)$; `hol`, `bar`: transverse exponents $(x^1,x^2,y^1,y^2)$ at the bulk vertices $X\sim d_1$, $Y\sim d_2$; longitudinal insertion $(x^0)^p(y^0)^q$ | [chain.py](../../explore/line-defects/chain.py) `gauge_box`, Fernández (C.2) |
| `{"r": (r^1,r^2), "t": (t^1,t^2), "outputs": [k_1,..,k_{m+1}]}` | $\ge1$ | `defect-ordered-fan` | $f^{(m)}_{(r,t)}(k_1,..,k_{m+1})$ as `{"pi^-2m": q}`; $k_i$ attached at $d_i$, $d_1$ at the $P$ end | [higher_f/interval.py](../../explore/line-defects/higher_f/interval.py) `ordered`, Fernández–Paquette |

$$
\binom{|r|}{r^1}\binom{|t|}{t^1}(16\pi^2)^mf^{(m)}_{(r,t)}=[P^rQ^t]\Bigl(-[P,Q]^m\!\!\int_{1>u_1>\dots>u_{m+1}>0}\prod_i\frac{(|k_i|+1)!}{k_i!}\bigl(u_iP+(1-u_i)Q\bigr)^{k_i}du\Bigr).
$$

## 4b. Boundary vertices (`boundary=`), Theorem 4.7

Boundary $u=x^R=0$ in a real direction; $v\in V_b$ on $[0,\infty)$, $v\in V_f$ at prescribed heights; edge $e$: $P_{t_e}(u_{e(0)}-u_{e(1)})+\eta_eP_{t_e}(u_{e(0)}+u_{e(1)})$, $\eta_e=+1$ Neumann, $-1$ Dirichlet; $\chi_v=(-1)^{{\rm out}(v)}\prod_{e\ni v}\eta_e$, $c_v=\frac12(e^{2i\kappa_vu_v}-\chi_ve^{-2i\kappa_vu_v})$; fixed $t$; measure $\pi^{-1/2}du$. Formula and checks: [BOUNDARY.md](../foundations/boundary/BOUNDARY.md), `check_boundary.formula_total` (imported unchanged). `method` $\in\{$`auto`, `exact`$\}$; `method="boundary"` (heat-boundary `cutoffs`, §3) is unrelated.

| form | keys | directions |
|---|---|---|
| short | `t` ($N$ positive rationals); `eta` ($\pm1$ or $N$-tuple); `vertices` (list: height $0$, or `{v: height}`); `direction` $j$ ($0\le j<T$, default $0$) | $0..H-1$ holomorphic, root fixed at $0$, sources `lam`; $H+j$ boundary, `vertices` fixed, others on $[0,\infty)$, sources `kappa`; other real: root fixed at $0$, sources `kappa`. `lam`: $nv-1$ or $nv$ rows or dict; `kappa`: $nv$ rows or dict; no balance condition; $T\ge1$ |
| full | `t`; `directions`: list of `{"kind": "hol"/"real", "fixed", "source", "anti", "eta"}` (BOUNDARY.md §0) | as given; `lam = kappa = None`; #`hol` $=H$, #`real` $=T$ |

$$
\int_{X_b}\Big(\bigwedge_eP_e\Big)e^{\rm src}=\sum_{(U,\Phi)\in\texttt{value}}\prod_aU_a^{-w_a}\,e^{\Phi}\sum_{{\rm mask}}c_{\rm mask}\,\omega_{\rm mask},\qquad w_a=1\ (\text{hol}),\ \tfrac12\ (\text{real}),\quad c,\Phi\in\mathbb Q(i).
$$

`value` $=\{(U,\Phi):\{{\rm mask}:c\}\}$; $\omega_{\rm mask}$: wedge of `evidence["bits"]` (`dt e`, `du[a,v]`, `dzb[a,v]`) in increasing bit order; `as_sympy()`: one commuting symbol per wedge. `evidence`: `w`, `bits`, `boundary_directions`, `k` $=\sum_{a\in\partial}|V^a_b|$, `sign_patterns` $=\sum_{a\in\partial}2^N+\#\{a\notin\partial\}$, `nonunimodular_patterns`. Bubble $(0,1),(1,0)$, $(H,T)=(0,1)$, $\kappa=0$: $\eta/2$ (Calc. 4.8).

## 4c. General mixed kernels and real currents (`mixed=`)

[Derivation, convergence, cost and two defect measurements](mixed.md) · [implementation](mixed_heat.py) · [checks](check_mixed.py) · [replay](check_mixed.log).

```python
from fractions import Fraction
from evaluate import evaluate, cost_estimate
data = dict(edges=[(0, 1), (1, 2)], H=1, T=1, lam=None,
            mixed={"directions": [
                {"kind": "hol", "fixed": {0: (0, 0), 2: (0, 0)}, "source": {1: 1}},
                {"kind": "real", "fixed": {2: 0}}]})
local = evaluate(**data, width=Fraction(1, 10**6))
assert local.interval[0] <= -1 <= local.interval[1]
data["mixed"]["domain"] = "uv"
data.update(cutoffs=(1, 2), word={(0, 1): 2})
bound = cost_estimate(**data, level=100)["bound"]
square = evaluate(**data, width=Fraction(1, 10**10))
assert square.interval[1] < 0
```

Pass `lam=None`, with `fixed`, `kappa` and `boundary` omitted. Give `mixed["directions"]` in the full §4b format. Each fixed set, source and anti-source is a dictionary keyed by integer vertex. Give sources only on integrated vertices. Use exact rational values, or Gaussian rationals as pairs on holomorphic axes. The supplied direction order sets the wedge orientation **and** the component labels of `word`. A wall word uses its own signed difference on each image and the [corresponding parity projection](mixed.md#direct-elimination). Choose `method="auto"`.

| `mixed["domain"]` | data | answer |
|---|---|---|
| `fibre` | `mixed["t"]`, one positive rational per edge | exact form as in §4b, every finite real and holomorphic word |
| `local` (default) | (MA) in [UNIFIED](../foundations/unified/UNIFIED.md), zero fixed positions, no fixed differentials, holomorphic word | projective integral in position-space orientation, with the prescribed UV specialization of Fourier and anti-sources |
| `box` | top-level `cutoffs=(epsilon,L)`, both finite and positive in increasing order | integral over all times |
| `uv`, `ir` | same cutoffs | sum over faces at minimum epsilon or maximum L, respectively, both oriented radially |

For integrated results choose `mixed["part"]` as `real` (default) or `imag`. At finite cutoffs select any compatible fixed exterior component with `mixed["exterior"]`, a set of (axis, fixed vertex) pairs, default empty. The basis order is times first, then pairs in increasing order. All finite-cutoff domains retain every source, all real-current contacts and nonzero fixed positions. They require the total form degree to equal the number of free times plus the chosen exterior degree. No renormalized local limit of a divergent word is assigned.

The response is a series with `.series.interval(level)` returning a bound object, or an interval if `width` is given. A cell is one chart at one coefficient order. The optional `max_cells` bounds these steps after symbolic preparation. This route runs in process. Consult `cost_estimate(..., level=...)` before large inputs. The local subset test runs in evaluation. The returned costs bound the work even if the test rejects a graph.

## 5. Unsupported (`UnsupportedCase`)

The table below describes the original bulk, `fixed=` and `boundary=` routes. See [§4c](mixed.md) for the mixed domains.

| case | message names |
|---|---|
| word slot $(e,a)$ with $H\le a<H+T$ (topological-current insertion) | `topological-current insertion` |
| tight non-admissible graph (UV subdivergence) at $\kappa\ne0$ or with `cutoffs` ($\kappa=0$: `sparsity-zero`, §3) | `non-admissible graph` |
| `method="exact"`/`"periods"` where htk has only a series, or every attempt killed | `no exact value` (+ `rss_limit` / `wall_limit`) |
| `method="series-parallel"`, `"oracle"`: child killed | `stopped`, `rss_limit` / `wall_limit` |
| `method="series-parallel"` on a non-SP graph | `not series-parallel` |
| `method="oracle"` at $T\ge2$ or $\kappa\ne0$ | `oracle` |
| `boundary` with a current word | `current word` |
| `boundary`: integrated boundary vertex with $\chi_v=+1$, $\kappa_v=0$ ($c_v=0$; erf terms, BOUNDARY.md §7.1) | `chi = +1` |
| fixed vertices: $(H,T)\ne(3,0)$; $\kappa$; `lam`; graph not a caterpillar; gauge box at $m\ge2$; other numerators (e.g. `chain.integrated` gravity boxes, wilson-cubic, 4d-cs-crossing) | `fixed vertices`; `gauge-box numerator` |

Not in the API: $K_\Gamma(\lambda;z)$ at $z\ne0$ beyond Taylor coefficients (`word`); non-tight graphs ($N-1\ne n(H+T)$, `ValueError`); Schwinger integration of `boundary` graphs (BOUNDARY.md §7.6).

`ValueError` also for: word power $\notin\mathbb Z_{\ge0}$; word slot index not an integer; `cutoffs` with `method` $\notin\{$`auto`, `boundary`$\}$; `polynomial_budget` not a positive integer; `rss_limit`, `wall_limit` $\le0$; self-loops; isolated vertex labels; `boundary` with `cutoffs`, `fixed`, `method` $\notin\{$`auto`, `exact`$\}$, short form at $T=0$, `t` not $N$ positive rationals, $\eta\notin\{\pm1\}$, `eta` in a holomorphic direction, full form with `lam`/`kappa` or direction kinds $\ne(H,T)$ (`TypeError`: float/bool data).

`auto` with default arguments on values.json entries without an exact value before the review (`tests.atlas_case` sources; [review_scan.log](review_scan.log); pre-review results: [tests.log](tests.log), [bench.log](bench.log)):

| vid | id | `auto` | attempts | wall, peak |
|---|---|---|---|---|
| V0750, V0756 | D5n3-94, D5n3-10 | `scalar-periods` $=$ stored | 1 | 0.7 s, 97 / 109 MB |
| V0535, V0555, V0430 | D3n4-87, D3n4-42, D3n5-5538 | `scalar-periods` $=$ stored | 2 | 157 / 65 / 33 s, 833 / 806 / 973 MB |
| V0603, V0659, V0451 | D3n4-50, D2n6-380, D3n5-5633 | series, `complete polynomial exceeds max_terms` | 1–3 | 311 / 390 / 169 s, 1185 / 1063 / 1094 MB |
| V0444 | D3n5-220 | series, attempts 2, 3 stopped at `rss_limit` | 1–3 | 204 s, 1734 MB |
| V0319 | D3n5-4892 | series; `sp_reduce` stopped at `rss_limit`, `route="periods"`: budget, attempts 2, 3 stopped | 1 (×2)–3 | 235 s, 1591 MB |
| V0598 | D3n4-215 | series, attempts 2, 3 stopped at `rss_limit` | 1–3 | 383 s, 1507 MB |
| V0212, V0101 | D2n5-13, D2n5-6 | series, `Z5 at q=7 not tabulated` | 1 | 2.7 / 1.7 s, 140 / 117 MB |

## 6. Cost

Measured with the pre-review evaluator (git `8e7677d`: Bareiss determinants only, no escalation, no child process); the attempts of §3 change the `scalar-periods` and `holomorphic-cube-series` rows (review scan below). `bench.py` (124 cases, each in its own process; wall and CPU of the `evaluate()` call incl. requested enclosure, imports excluded; RSS = max(`ru_maxrss` self, children); cases < 5 s: median of 3 runs). Table: per (method, kind, $T$, $n$) median over cases, peak RSS = max over cases. Defects: $n=m=|\texttt{fixed}|-1$. Raw rows: [bench.log](bench.log), [bench.json](bench.json); [bench.jsonl](bench.jsonl) holds every run (cases 0–39 and 60–92 re-measured at load average $\approx17$; last row per case used).

| method | kind | T | n | cases | median wall [s] | max wall [s] | median CPU [s] | peak RSS [MB] |
|---|---|---|---|---|---|---|---|---|
| defect-gauge-box | exact | 0 | 1 | 3 | 0.015 | 0.015 | 0.013 | 99 |
| defect-ordered-fan | exact | 0 | 1 | 1 | 0.001 | 0.001 | 0.001 | 98 |
| defect-ordered-fan | exact | 0 | 2 | 1 | 0.001 | 0.001 | 0.001 | 98 |
| defect-ordered-fan | exact | 0 | 3 | 1 | 0.001 | 0.001 | 0.001 | 98 |
| defect-ordered-fan | exact | 0 | 4 | 1 | 0.001 | 0.001 | 0.001 | 98 |
| defect-ordered-fan | exact | 0 | 5 | 1 | 0.001 | 0.001 | 0.001 | 98 |
| defect-ordered-fan | exact | 0 | 6 | 1 | 0.001 | 0.001 | 0.001 | 98 |
| defect-ordered-fan | exact | 0 | 7 | 1 | 0.001 | 0.001 | 0.001 | 97 |
| defect-ordered-fan | exact | 0 | 8 | 1 | 0.001 | 0.001 | 0.001 | 98 |
| defect-ordered-fan | exact | 0 | 9 | 1 | 0.001 | 0.001 | 0.001 | 98 |
| fourier-boundary | interval | 1 | 1 | 2 | 0.284 | 0.434 | 0.281 | 98 |
| fourier-boundary | series | 1 | 3 | 1 | 0.024 | 0.024 | 0.024 | 103 |
| fourier-boundary | series | 2 | 2 | 1 | 0.020 | 0.020 | 0.020 | 103 |
| holomorphic-cube-series | interval | 0 | 1 | 2 | 3.259 | 6.406 | 3.168 | 98 |
| holomorphic-cube-series | series | 0 | 3 | 1 | 0.637 | 0.637 | 0.632 | 214 |
| holomorphic-cube-series | series | 0 | 4 | 3 | 3.388 | 5.434 | 3.257 | 402 |
| holomorphic-cube-series | series | 0 | 5 | 4 | 1.924 | 8.053 | 1.910 | 385 |
| holomorphic-cube-series | series | 0 | 6 | 2 | 12.391 | 16.296 | 12.060 | 307 |
| local-fourier-circuit | interval | 1 | 2 | 3 | 11.094 | 60.143 | 10.953 | 98 |
| local-vanishing | exact | 1 | 3 | 1 | 0.000 | 0.000 | 0.000 | 98 |
| local-vanishing | exact | 2 | 1 | 2 | 0.000 | 0.000 | 0.000 | 98 |
| local-vanishing | exact | 2 | 2 | 4 | 0.000 | 0.000 | 0.000 | 98 |
| local-vanishing | exact | 3 | 1 | 1 | 0.000 | 0.000 | 0.000 | 97 |
| oracle-lattice | numeric | 0 | 1 | 1 | 0.055 | 0.055 | 0.054 | 101 |
| oracle-lattice | numeric | 0 | 2 | 1 | 3.375 | 3.375 | 3.359 | 184 |
| oracle-lattice | numeric | 0 | 3 | 1 | 32.276 | 32.276 | 31.770 | 1729 |
| oracle-lattice | numeric | 1 | 2 | 1 | 0.174 | 0.174 | 0.174 | 102 |
| saved-source-polynomial | exact | 1 | 4 | 4 | 0.005 | 0.006 | 0.004 | 99 |
| scalar-periods | exact | 0 | 3 | 11 | 0.079 | 0.489 | 0.075 | 124 |
| scalar-periods | exact | 0 | 4 | 7 | 0.583 | 1.276 | 0.574 | 152 |
| scalar-periods | exact | 0 | 5 | 3 | 7.438 | 8.180 | 7.193 | 219 |
| scalar-periods | exact | 1 | 4 | 5 | 1.290 | 1.415 | 1.219 | 166 |
| scalar-periods (polynomial_budget=6) | exact | 0 | 3 | 1 | 2.549 | 2.549 | 2.002 | 301 |
| scalar-periods (polynomial_budget=6) | exact | 0 | 4 | 1 | 105.243 | 105.243 | 98.329 | 790 |
| series-fibre-zero | exact | 0 | 4 | 1 | 0.029 | 0.029 | 0.028 | 99 |
| series-parallel | exact | 0 | 1 | 5 | 0.004 | 0.011 | 0.004 | 98 |
| series-parallel | exact | 0 | 2 | 12 | 0.018 | 0.117 | 0.018 | 100 |
| series-parallel | exact | 0 | 3 | 3 | 0.672 | 1.405 | 0.665 | 282 |
| series-parallel | exact | 0 | 4 | 3 | 0.011 | 0.024 | 0.011 | 98 |
| series-parallel | exact | 0 | 5 | 4 | 0.140 | 0.348 | 0.139 | 112 |
| series-parallel | exact | 1 | 2 | 12 | 0.082 | 0.308 | 0.082 | 102 |
| series-parallel | exact | 1 | 4 | 5 | 0.104 | 1.496 | 0.090 | 137 |
| zero-polynomial | exact | 1 | 4 | 1 | 1.168 | 1.168 | 1.155 | 149 |

cases 124; error/killed 3; load average (1 min) at case start: median 17.2, max 150.0 (14 cores); import-only RSS median 97 MB.

| method | case | cells | wall [s] |
|---|---|---|---|
| `holomorphic-cube-series` (interval) | $C_3$ $(2,0)$, width $1/2$; $1/10$ | 255; 16383 | 0.11; 6.4 |
| `holomorphic-cube-series` (interval) | $\theta(1,2,2)$ $(2,0)$ $n=2$; subdivided tetrahedron $(2,0)$ $n=3$; width $1/2$ | $>4\cdot10^5$ (`HolomorphicCubeBudgetExceeded`) | 132; 76 |
| `local-fourier-circuit` (interval) | $\theta(1,1,1)$ $(0,1)$, width 64; 16; 8 | 1083; 8748; 46128 | 1.1; 11.1; 60.1 |
| `fourier-boundary` (interval) | bigon $(0,1)$, $\kappa=1$, $(\varepsilon,L)=(2,14)$ width $1/100$; $(2,\infty)$ width $1/8$ | 512; 1152 | 0.13; 0.43 |
| `fourier-boundary` (series) | $n=3$ $(1,1)$, $n=2$ $(1,2)$: `interval(0, bits=96)` | 7 faces | 0.02 |
| `scalar-periods` | atlas V0319 D3n5-4892 $(3,0)$ | — | GUARD KILL 3092 MB, 948 s |

`holomorphic-cube-series` (series): construction only (failed `BulkPolynomial` + atlas), no enclosure. Wall times of `scalar-periods` include the period worker process.

Review scan (this evaluator, `review_scan.py`, default arguments): every `values_computed.json` entry with $n\le4$, sources `sources[:-1]`, one forked process per entry; wall incl. fork and case setup; peak RSS of the entry process tree (guarded children included) sampled every 0.2 s (0: finished before the first sample); load average 8–90 on 14 cores.

| $D$ | $n$ | $T$ | entries | exact $=$ stored | median wall [s] | max wall [s] | peak RSS [MB] |
|---|---|---|---|---|---|---|---|
| 2 | 1 | 0 | 1 | 1 | 0.2 | 0.2 | 31 |
| 2 | 1 | 1 | 1 | 1 | 0.2 | 0.2 | 0 |
| 2 | 2 | 0 | 1 | 1 | 0.2 | 0.2 | 25 |
| 2 | 2 | 1 | 1 | 1 | 0.2 | 0.2 | 32 |
| 2 | 3 | 0 | 3 | 3 | 0.2 | 0.2 | 29 |
| 2 | 3 | 1 | 3 | 3 | 0.2 | 0.2 | 0 |
| 2 | 4 | 0 | 13 | 13 | 0.7 | 27.3 | 195 |
| 2 | 4 | 1 | 13 | 13 | 0.7 | 2.6 | 135 |
| 3 | 1 | 0 | 1 | 1 | 0.2 | 0.2 | 30 |
| 3 | 1 | 1 | 1 | 1 | 0.2 | 0.2 | 0 |
| 3 | 2 | 0 | 2 | 2 | 0.2 | 0.2 | 31 |
| 3 | 2 | 1 | 2 | 2 | 0.3 | 0.3 | 11 |
| 3 | 3 | 0 | 16 | 16 | 0.2 | 0.5 | 37 |
| 3 | 3 | 1 | 16 | 16 | 0.2 | 0.3 | 0 |
| 3 | 4 | 0 | 90 | 90 | 0.2 | 115.1 | 1214 |
| 3 | 4 | 1 | 75 | 75 | 3.4 | 362.1 | 581 |
| 4 | 3 | 0 | 42 | 42 | 0.3 | 0.8 | 96 |
| 4 | 3 | 1 | 42 | 42 | 0.2 | 0.6 | 10 |
| 5 | 3 | 0 | 116 | 116 | 1.2 | 2.5 | 261 |
| 5 | 3 | 1 | 116 | 116 | 0.2 | 0.3 | 12 |
| 6 | 3 | 0 | 242 | 242 | 4.3 | 79.6 | 1562 |
| 6 | 3 | 1 | 242 | 242 | 0.2 | 0.3 | 12 |

### 6.1 Stated cost per route (`cost_estimate`)

`cost_estimate(edges, H, T, ...)` (arguments of `evaluate`; `level`: series order $\ell$) $\to$ `{route, kind, statement, bound, measured, guard, fallback, n, N, D}` before evaluation; graph recognition only (pebble game, `sp_reduce` plan, `ExactFourierBoundary` segments), nothing integrated. `measured`: same class in [review_scan.jsonl](review_scan.jsonl) ($D,n,T$), else [bench.json](bench.json) (method, $n$, $T$). `guard`: `attempts`, `rss_limit`, `wall_limit`, `wall_bound_s` $=$ attempts $\times$ `wall_limit`. Inputs `evaluate` rejects: same exception class (same checks, same order: arguments, `boundary`, `fixed`, bulk inputs, tightness, `sparsity-zero`, admissibility, then the route).

| route | stated cost, every $n$ | `bound` | c1 test |
|---|---|---|---|
| `single-edge` | $1+|w|$ multiplications for the sign and current slots | `operations` | route |
| `sparsity-zero` | $(D-1)N$ pebble insertions, each $\le D+2$ searches over $|V|+(D-1)N$ | `pebble_insertions`, `pebble_steps` | route |
| `local-vanishing` | admissibility by the pebble game and two capacity checks, each with at most $2DN$ searches | `pebble_insertions`, `capacity_searches` | route |
| `worldline`, `conductance-simplex` | closed forms at $D=1$ | `edges`, `slots`, `factorial_argument_max` | route |
| `series-parallel` | Prop. 8.10: $\le\binom{nq'-1}{N-1}$ periods, each $N-2$ Beta factors and one bigon factor; $q'=H(n+1)+\frac T2(n+1)+|w|$ | `q'`, `periods`, `beta_factors_per_period`, `beta_factors` | 6 graphs: `sp_reduce` $N-1$ coordinates; $P/t_0=\mathcal D\,U^{q'-{\rm power}}$: monomials $\le$ `periods`, degree $nq'-N$ |
| `holomorphic-cube-series` | ${\rm cells}(\ell)=\tau(\Gamma)\,n!\,2^{\ell(N-1)}$, levels $0..\ell$ refined; one interval determinant of size $nH$ per cell | `charts`, `cells`, `cells_cumulative` | $C_3$ width $\frac12$, $\frac1{10}$: 255, 16383 $=$ measured |
| `local-fourier-circuit` | ${\rm cells}(\ell)=N(s2^\ell)^{N-1}$, $\varepsilon=1$, $L=\lceil8\,{\rm tail}(1)/\text{width}\rceil^4$, $s$ dyadic segments of $[1,L]$ | `cells`, `segments`, `upper_cutoff` | $\theta(1,1,1)$ width 64, 16: 1083, 8748 $=$ measured |
| `fourier-boundary` | ${\rm cells}(\ell)=N(s2^\ell)^{N-1}$; $s=1$ (finite $L$), dyadic segments of $[\varepsilon,L(\text{width})]$ ($L=\infty$) | `cells`, `segments`, `upper_cutoff` | bigon $(2,14)$, $(2,\infty)$: 512, 1152 $=$ measured |
| `exact-attempts` (non-SP: `scalar-periods`, `zero-polynomial`, `series-fibre*`, `saved-source-polynomial`, ...) | a priori bound `bound` (foundations text Proposition 8.11, [COST](../fast/COST.md)): numerator degree $\mathfrak d$, $\#\alpha\le b^{3n-3}$, monomials $\le\binom{\mathfrak d+N-1}{N-1}$, determinant cost; guard: wall $\le$ attempts $\times$ `wall_limit`, RSS $\le$ `rss_limit`; measured class; `fallback`: series cells | `guard`, `measured`, `fallback` | D2n3-1, D3n3-2, D2n4-1: run within guard and class |
| `oracle-lattice` | $\le2\cdot6\cdot10^7$ lattice points, $N-1$ coordinates | `lattice_points` | route |
| `half-space-images` | $\sum_{a\in\partial}2^N+\#\{a\notin\partial\}$ sign patterns, each one exact elimination and the Wick expansion of $m_a=N-|V^a_b|$ rows | `sign_patterns`, `eliminations`, `m` | 3 cases: `sign_patterns`; form degree $=\sum_am_a$ |
| `defect-*` | closed forms; measured | — | route |

### 6.2 Fast exact route (`subject/fast`)

`fast.evaluate_fast(edges, H, T, lam)` ([FAST.md](../fast/FAST.md)): word $=\emptyset$ (power-0 entries only), $n\ge1$; inputs by `check_bulk_inputs` (same exceptions as `evaluate`); $T=1$ non-SP with $n\notin\{2,4\}$: `NotImplementedError`; determinant over budget: `fast.DeterminantBudget` (FAST.md 1.3); same exact values on the 1039 computed entries $n\le4$ (replayed 1039/1039, $\Sigma$ 573 s against 3789 s, $6.6\times$; after the REVIEW2.md fixes 1039/1039, $\Sigma$ 201 s, $18.8\times$; $(T,n,H)=(1,4,2)$ K4 with $k=2$: $186$–$295\times$ per entry); $n=5$: 99/99 stored values.

## 7. Tests

`tests.py` (seed 20261214); `tests.log` (pre-review evaluator): 152 tests, 152 PASS, 0 FAIL, 826.8 s wall, peak RSS 938 MB (load average 70–170 on 14 cores during the run). `tests_review.log` (this evaluator, 3 guarded jobs `--rss 2000 --wall 1200`): 234 tests, 234 PASS, 0 FAIL (closed, atlas, $T=1$: 92, 188 s, 749 MB; $\kappa$, $T\ge2$, defects, series, errors: 60, 353 s, 1315 MB; review: 82, 174 s, 1032 MB). `tests_c1.log` (this evaluator with §3 `sparsity-zero`, §4b, §6.1; 3 concurrent guarded jobs `--rss 2000 --wall 1200`): 341 tests, 341 PASS, 0 FAIL (closed, atlas, $T=1$: 92, 117 s, 808 MB; $\kappa$, $T\ge2$, defects, series, errors: 60, 254 s, 1271 MB; review, c1: 189, 165 s, 976 MB). `tests_review2.log` (after the [REVIEW2.md](REVIEW2.md) §5 fixes; 5 sequential guarded jobs `--rss 2000 --wall 1200`): 371 tests, 371 PASS, 0 FAIL (closed, atlas, $T=1$: 92, 115 s, 1357 MB; $\kappa$, $T\ge2$, defects, series, errors: 60, 248 s, 1399 MB; review, c1: 189, 136 s, 1159 MB; cost: 15, 33 s, 869 MB; review2: 15, 62 s, 772 MB). Changed expectations (inputs kept): errors banana$_3$ $(2,0)$ and review rejections dbl at $(3,0)$, $(2,1)$, $(1,2)$: `UnsupportedCase` → exact $0$ by `sparsity-zero`; at $(2,1)$, $(1,2)$ also $\kappa\ne0$ → `UnsupportedCase` (unchanged).

| group | tests | content |
|---|---|---|
| closed forms | 13 | $C_{H+1}$, $H=2..5$, 3 random rational sources each: $K=(-1)^H\det(\lambda_0..\lambda_{H-1})/H!$; $\theta(1,1,1)$ at $(0,1)$: $K=\pi$ |
| atlas | 47 | values.json, 3 per family (16 families), excluded V0659–61, V0603, V0598 (no exact value), V0383, V0353 (validate.log guard kills); 46 recomputed $=$ `to_htk`$\cdot$value (21 `series-parallel`, 23 `scalar-periods` incl. V0535 (escalation attempt 2), V0750, 2 `zero-polynomial`); V0444: dispatch to `holomorphic-cube-series` (`escalate=False`) |
| $T=1$ | 35 | 16 thetas $(H,1)$, $H=0..5$: $K=s\frac{D_\theta}2\frac{\prod_P\Gamma(H+\frac32-n_P)}{\Gamma(H+\frac32)\prod_P(n_P-1)!}$; 15 atlas theta entries at $T=1$; 5 SP graphs of D2n4 at $(1,1)$: `auto` $=$ `series-parallel`; $C_{H+2}$ at $(H,1)$: $0$ |
| $\kappa\ne0$ | 13 | $K_{3,3}$ $(1,1)$, $\kappa=(2,-1,3,1,-2)$: README value $\frac{2243}{4725}\pi^2-\frac{121}{2520}\pi^4$, 50 archived outputs (integrated.json), 10 of them again by `method="periods"`; subdivided tetrahedron: $0$; bigon boundary $(\varepsilon,L)=(2,14)$, $(2,\infty)$: interval $\ni$ analytic/archived primitive bounds; 2 archived complete boundaries: `interval(0, bits=96)` $=$ archived endpoints; thetas $(2,1)$: $K(\kappa)=K(0)$ |
| $T\ge2$ | 13 | polygons and thetas, $(H,T)\in\{(0,2),(1,2),(2,2),(0,3),(1,3),(3,2),(2,3),(0,4)\}$, $\kappa\ne0$, words: $K=0$ |
| fixed vertices | 7 | gauge box $(2w+z)/96$; 336 coefficients $=$ Fernández (C.10) closed form (`check_gauge.published`); relabelled path; ordered fan $m=1$: $1/(32\pi^2)$; $m=2$: $\frac1{60(16\pi^2)^2}$, reversed $-\frac1{40(16\pi^2)^2}$; zero modes $m=1..7$: $\frac{(-1)^{m+1}}{(16\pi^2)^m(m+1)!}$; 100 coefficients $=$ published recurrence (`coefficients.coefficient`) |
| series / oracle | 5 | cube series $C_3$: $[\ell,u]\ni\frac12$; local Fourier circuit $\theta(1,1,1)$: $[\ell,u]\ni\pi$; V0603 `auto` → `holomorphic-cube-series` after 3 attempts; V0603 `exact` (`escalate=False`) → `UnsupportedCase`; oracle $C_3$ |
| errors | 19 | §5 and `ValueError` paths; non-admissible banana$_3$ subgraph $(2,0)$: `sparsity-zero` |
| review: $n=0$ | 8 | $(H,T)\in\{(1,0),(2,0),(3,0),(0,1),(1,1),(2,1),(4,1),(2,2)\}$, edges $(0,1)$, $(1,0)$, every `method`: $K=\chi^{D}\prod y$ |
| review: covariance | 16 | single edge (5 $(H,T)$), D2n1-1, D2n2-1 ×2, D2n3-1, D2n3-2, D3n2-1, D3n2-2, D3n3-2, D4n2-1, D2n4-1, $\theta(1,1,1)$; 2 random $(\pi,\sigma,R)$, root moved, words $\le2$: $K'=\mathrm{sgn}(\pi)^D\mathrm{sgn}(\sigma)^{D+1}(-1)^{D|R|+\#w\cap R}K$ |
| review: scaling | 6 | $K(c\lambda)=c^{nH+|w|}K(\lambda)$, $c=-\frac32$, $n=0,2,3,4$ |
| review: conservation | 6 | $\sum_eB_{ev}K[w,(e,i)]=\lambda^i_vK[w]$, every vertex (root included) and component |
| review: zeros | 10 | $T\ge2$ atlas graphs, 5 methods, $\kappa\ne0$, words; $T=1$ odd $n$: $0$ $=$ `brute.density` at 2 rational $t$ |
| review: $\kappa$ | 6 | formats ($nv-1$ rows, $nv$ rows, dict) on non-SP D2n4-1 $(1,1)$: $K(\kappa)=K(0)$; 4 rejections; oracle at $\kappa=0$ |
| review: rejections | 16 | non-tight, non-admissible ($T=0,1,2$: `sparsity-zero`; $\kappa\ne0$: rejected), self-loop, isolated vertex, word powers, float sources, sources at $H=0$, `cutoffs` + `method`, $\varepsilon>L$, `rss_limit`, `polynomial_budget`; power $0$ |
| review: methods | 8 | `auto` $=$ `exact` $=$ `series-parallel` $=$ `periods` on 6 SP graphs; non-SP D2n3-1: `auto` $=$ `periods` $=$ unguarded; exact vs `oracle` on 3 graphs |
| review: exact routes | 6 | `LaplaceBulkPolynomial` $=$ Bareiss on 5 graphs; values_computed C0174, C0432, C0697, C0895 $=$ stored; refusal at `rss_limit=150`, `wall_limit=0.5` |
| c1: sparsity | 15 | $(D,n)\in\{2,3,4\}\times\{1,..,4\}$: 3 random non-admissible graphs each (spanning tree $+$ extra edges, $N=Dn+1$): brute-force $(D,D+1)$-sparsity false, `_check_admissible` rejects, $T=0..\min(D,2)$, methods cycled, words $\le2$: exact $0$; `brute.density` $=0$ at 2 rational $t$ ($T=0$, $N\le13$; $T=1$, $N\le11$; 120 densities); 225 random graphs: pebble $=$ brute force $=$ `_check_admissible`; 5 admissible atlas graphs: route unchanged, density $\ne0$; $\kappa\ne0$, `cutoffs`: rejected |
| c1: boundary | 68 | 48 random graphs (check_boundary chk2 replay, seed 20261214): `evaluate` $=$ route 1 (half-line, residue $0$) $=$ route 2 (unfolded), keys/terms $=$ check_boundary_cases.log; 52 zero draws; bubble $\eta/2$ (3 $t$, short and full form), $\kappa\ne0$ closed form; wrong $\eta$: $\ne$ route 1 in 46/48, 2 refused ($\chi=+1$), bubble $-\frac12$; edge reversal with $\eta_e\to-\eta_e$: $(-1)^D$ 48/48; short form $=$ route 1 $=$ route 2 (3); 13 errors |
| c1: cost | 24 | SP (6): route, $N-1$ coordinates, monomials of $P/t_0$ $\le\binom{nq'-1}{N-1}$, degree $nq'-N$; cube cells 255, 16383; Fourier cells 1083, 8748; boundary cells 512, 1152 ($=$ measured); exact non-SP (3) within guard and measured class; 6 route predictions; boundary (3): `sign_patterns`, form degree $\sum_am_a$ |
| review2: findings 1–8 | 10 | REVIEW2.md §1 reproducers: banana $(0,1)^7$ $(0,1)$: fast default $=$ `sp` $=$ `evaluate` $=\pi^3$; non-SP $T=1$, $n=6$: `NotImplementedError`; invalid `lam` on a non-admissible graph: rejection class of $C_3$; non-integer word slots: `ValueError`; `{(0,0): 0}`: empty word (boundary, fast); fast validation $=$ `evaluate` (5 inputs); `cost_estimate` vs `evaluate`: 13 rejected inputs (same class), 2 routes; $T=1$ degenerate sources (5): $0$; prism $(1,1)$, $|a_v|\sim10^{40}$: fast $=$ `evaluate` $=$ symbolic; `_ratrec`, 1250-bit modulus |
| review2: finding 9 | 5 | D3n4-67 $(3,0)$, 6 labellings: $<5$ s, $<600$ MB, $=\varepsilon\,K$; C0329 $(2,1)$, 4 labellings: $<30$ s, $<800$ MB, $=$ stored; $P/\mathrm{den}$ equal over 6 bases (3 graphs); Laplace $\leftrightarrow$ Bareiss fallback, `DeterminantBudget` (both routes, block product); D2n6-335 $(2,0)$: `DeterminantBudget` at 0.3 s |
