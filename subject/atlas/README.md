# Atlas of admissible graphs

## Definition

$$
(D-1)|I| = D|V| - D - 1,\qquad (D-1)|I_S| \le D|V_S| - D - 1\quad \forall\, S\subseteq V,\ I_S\neq\emptyset ,
$$

$$
|I| = Dn+1,\qquad |V| = (D-1)n+2 .
$$

$\Gamma$ = subdivision of a skeleton $S$ (2-connected loopless multigraph, $\min\deg\ge 3$, rank $n$, $|V(S)|\le 2n-2$); chain lengths $a_e\in[1,D]$.

Certificate: $\mathrm{cert}(\Gamma)=\min_{\pi}\ \mathrm{sort}\{(\min(\pi u,\pi v),\max(\pi u,\pi v))\}$, $\pi$ over the leaves of individualization–refinement; $|\mathrm{Aut}|=\#\{\pi:\ \text{minimum attained}\}$.

ID: `D{D}n{n}-{k}`, $k$ = 1-based position of $\mathrm{cert}$ in lexicographic order within $(D,n)$.

## graphs.json

| key | value |
|---|---|
| `bounds` | `{"D2":7,"D3":5,"D4":4,"D5":3,"D6":3}` = stored $n_{\max}$ |
| `counts["D{D}n{n}"]` | `total, SP, CH, cubic, nonSP` (+ `YD` for $D=2$) |
| `counts_only` | `D5n4`, `D6n4`: `total, SP, cubic, nonSP` (graphs not stored) |
| `graphs[]` | one record per graph |

| field | value |
|---|---|
| `id, D, n, nv, ne` | $nv=|V|$, $ne=|I|$ |
| `edges` | $\mathrm{cert}(\Gamma)$: canonical labels, $u<v$, sorted |
| `aut` | $|\mathrm{Aut}\,\Gamma|$ |
| `sp` | `htk.catalog.is_sp` |
| `chain_reducible` | `htk.catalog.chain_reducible(G, D)` |
| `yd_reducible` | `htk.catalog.yd_reducible(G)` for $D=2$, else `null` |
| `max_degree` | $\max_v \deg v$ (cubic: $\le 3$) |
| `skeleton` | `htk.catalog.describe(G)` |
| `chains` | `[u, v, a]`: skeleton vertices $u,v$ (canonical labels), chain length $a$ |

## values.json

`values[]`, `skipped[]` (empty).

| field | value |
|---|---|
| `vid` | `V0000`… |
| `id` | canonical ID |
| `family` | source family (table below) |
| `H, T` | $H+T=D$ |
| `graph` | `{nv, edges}` in source labelling and orientation; `htk.Graph(nv, edges)`, root $nv-1$ |
| `kind` | `fixed` or `det_sum` |
| `sources` | (`fixed`) $\lambda_v\in\mathbb Q^H$, $v=0..nv-1$, $\sum_v\lambda_v=0$ |
| `support` | (`det_sum`) vertices with $\lambda_v\neq 0$ allowed; last = $-\sum$ of the others |
| `value` | `fixed`: `{label: q}`; `det_sum`: `[{coeff: {label: q}, factors: [f]}]` |
| `to_htk` | $c$ in $K_{\mathrm{htk}} = c\cdot$ `value` |
| `normalization` | source normalization |
| `to_canonical` | $\ell$: source vertex $v\mapsto$ canonical vertex $\ell(v)$ |
| `sign_to_canonical` | $\varepsilon$ |
| `provenance` | `file, lines, section, status` (+ `replay`, `source_form`, `regeneration`) |
| `name, marked, source_index` | source-side identifiers |

$$
K = \sum_{\text{label}} q_{\text{label}}\,\cdot\text{label},\qquad \text{label}\in\{1,\ \pi^k,\ \sqrt\pi^{\,k},\ \zeta_3,\ \zeta_5,\ \zeta_3\zeta_3\}\ (\texttt{"1","pi\^{}k","sqrtpi\^{}k","z3","z5","z3*z3"}).
$$

`det_sum`: factor $f$ = list of columns, column = list of blocks, block = `{v: c}`;

$$
\mathrm{col}_j = \bigoplus_{b}\ \sum_v c_{b,v}\,\lambda_v\ \in\mathbb Q^{H\cdot\#b},\qquad
\text{value}(\lambda)=\sum_t \mathrm{coeff}_t\prod_{f\in t}\det\big[\mathrm{col}_1\cdots\mathrm{col}_m\big]_f .
$$

Transport (CONVENTIONS.md §2.2):

$$
K_{\mathrm{htk}}[\Gamma_{\mathrm{can}}](\lambda') = \varepsilon\,K_{\mathrm{htk}}[\Gamma_{\mathrm{src}}](\lambda),\qquad \lambda'_{\ell(v)}=\lambda_v,
$$

$$
\varepsilon = \operatorname{sgn}(\ell)^{D}\,\operatorname{sgn}(\sigma)^{D+1}\,(-1)^{D r},
$$

$\sigma$ = source edge order $\to$ canonical edge order, $r$ = number of edges reversed; canonical graph = `htk.Graph(nv, edges)`, root $nv-1$.

## values_computed.json

`values[]` (entry schema of values.json), `skipped[]` (`id, T, H, status, reason, peak_mb, wall, record`).

| field | value |
|---|---|
| `vid` | `C0000`… |
| `family` | `computed-bare-T0`, `computed-bare-T1` |
| `graph` | graphs.json `{nv, edges}`; `to_canonical` = identity, `sign_to_canonical` = 1, `to_htk` = 1 |
| `kind` | `fixed`; $\kappa=0$, no current word |
| `provenance` | `file, lines, section, status, script, date` (2026-12-14), `method, normalization` (`htk K`), `route, evidence, second_route, seconds, wall, peak_mb, stages` |
| `second_route` | `checked, agree, engine_checked, checks[]`, check = `{method, agree, …}` |

Classes: $D=2$, $n\le5$; $D=3$, $n\le4$; $D=4,5,6$, $n=3$; $(H,T)=(D,0),\ (D-1,1)$.

Sources (canonical labels, root $nv-1$):

$$
\lambda_v^a=\big((v+2)^{a+1}\bmod 23\big)-11\quad(0\le v\le nv-2,\ 0\le a\le H-1),\qquad \lambda_{nv-1}=-\sum_{v<nv-1}\lambda_v .
$$

$$
K=\texttt{evaluate\_bulk}\big(\texttt{Graph}(nv,\texttt{edges}),\lambda,H,T\big),\qquad \texttt{polynomial\_options}=\{\texttt{max\_terms}:10^7,\ \texttt{max\_total\_terms}:4\cdot10^7\},
$$

polynomial determinants of size $\le 8$ by Laplace expansion (`LaplaceBulkPolynomial`); labels $\texttt{sqrtpi\^{}}2k\to\texttt{pi\^{}}k$; series-parallel graph whose auto route fails: `route="periods"`, recorded as `provenance.fallback_from`.

| check | entries | comparison |
|---|---|---|
| `periods` | route `series-parallel`, `complete source polynomial` | `evaluate_bulk(..., route="periods")` = value |
| `plan` | route `series-parallel`, `periods` without exact value | `sp_reduce(G, D, prefer="large").integrate(λ, T)` = value |
| `transport` | other routes | `evaluate_bulk(G', λ')` $=\varepsilon\,$value; $G'$ = $G$ relabelled by $\pi$, edge order $\sigma$, edges $R$ reversed (seed `transport-{id}-T{T}`), $\lambda'_{\pi v}=\lambda_v$, $\varepsilon=\operatorname{sgn}(\pi)^D\operatorname{sgn}(\sigma)^{D+1}(-1)^{D\lvert R\rvert}$ |
| `transport-fixroot` | `transport` without exact value | `transport` with $\pi(nv-1)=nv-1$, seed `transport-fixroot-{id}-T{T}` |
| `transport-periods` | primary `route="periods"` | `transport` with `route="periods"` |
| `brute-zero` | $T=1$, $n$ odd | `brute.density(G, t, λ, T=1)` = 0 at three rational $t$ |
| `stored` | `det_sum` entry of values.json with the same (`id`, $H$, $T$) and `support` = all vertices | $\varepsilon\,c\,$value$(\lambda_{\ell(\cdot)})$ = value |

| $D$ | $n$ | $T$ | graphs | values | second route agrees | skipped |
|---|---|---|---|---|---|---|
| 2 | 1 | 0 | 1 | 1 | 1 | 0 |
| 2 | 1 | 1 | 1 | 1 | 1 | 0 |
| 2 | 2 | 0 | 1 | 1 | 1 | 0 |
| 2 | 2 | 1 | 1 | 1 | 1 | 0 |
| 2 | 3 | 0 | 3 | 3 | 3 | 0 |
| 2 | 3 | 1 | 3 | 3 | 3 | 0 |
| 2 | 4 | 0 | 13 | 13 | 13 | 0 |
| 2 | 4 | 1 | 13 | 13 | 13 | 0 |
| 2 | 5 | 0 | 70 | 29 | 29 | 41 |
| 2 | 5 | 1 | 70 | 70 | 70 | 0 |
| 3 | 1 | 0 | 1 | 1 | 1 | 0 |
| 3 | 1 | 1 | 1 | 1 | 1 | 0 |
| 3 | 2 | 0 | 2 | 2 | 2 | 0 |
| 3 | 2 | 1 | 2 | 2 | 2 | 0 |
| 3 | 3 | 0 | 16 | 16 | 16 | 0 |
| 3 | 3 | 1 | 16 | 16 | 16 | 0 |
| 3 | 4 | 0 | 230 | 90 | 86 | 140 |
| 3 | 4 | 1 | 230 | 75 | 74 | 155 |
| 4 | 3 | 0 | 42 | 42 | 42 | 0 |
| 4 | 3 | 1 | 42 | 42 | 42 | 0 |
| 5 | 3 | 0 | 116 | 116 | 116 | 0 |
| 5 | 3 | 1 | 116 | 116 | 116 | 0 |
| 6 | 3 | 0 | 242 | 242 | 242 | 0 |
| 6 | 3 | 1 | 242 | 242 | 242 | 0 |
| all | | | 1474 | 1138 | 1133 | 336 |

Skipped: wall or memory budget of the stage (`skipped[]` records reason, peak MB, wall). Validator replay 2026-12-14: structure PASS, coverage PASS, sample 42/42 PASS, 338 s ([validate_computed_replay.log](validate_computed_replay.log)).

## Counts

| D | n | $|V|$ | $|I|$ | graphs | SP | CH | YD | cubic | non-SP |
|---|---|---|---|---|---|---|---|---|---|
| 2 | 1 | 3 | 3 | 1 | 1 | 1 | 1 | 1 | 0 |
| 2 | 2 | 4 | 5 | 1 | 1 | 1 | 1 | 1 | 0 |
| 2 | 3 | 5 | 7 | 3 | 2 | 2 | 3 | 1 | 1 |
| 2 | 4 | 6 | 9 | 13 | 5 | 5 | 11 | 2 | 8 |
| 2 | 5 | 7 | 11 | 70 | 12 | 12 | 57 | 0 | 58 |
| 2 | 6 | 8 | 13 | 608 | 39 | 39 | 412 | 0 | 569 |
| 2 | 7 | 9 | 15 | 7222 | 136 | 136 | 3648 | 0 | 7086 |
| 3 | 1 | 4 | 4 | 1 | 1 | 1 | — | 1 | 0 |
| 3 | 2 | 6 | 7 | 2 | 2 | 2 | — | 2 | 0 |
| 3 | 3 | 8 | 10 | 16 | 10 | 10 | — | 9 | 6 |
| 3 | 4 | 10 | 13 | 230 | 66 | 64 | — | 50 | 164 |
| 3 | 5 | 12 | 16 | 6856 | 618 | 579 | — | 410 | 6238 |
| 4 | 1 | 5 | 5 | 1 | 1 | 1 | — | 1 | 0 |
| 4 | 2 | 8 | 9 | 3 | 3 | 3 | — | 3 | 0 |
| 4 | 3 | 11 | 13 | 42 | 22 | 19 | — | 27 | 20 |
| 4 | 4 | 14 | 17 | 1798 | 317 | 228 | — | 633 | 1481 |
| 5 | 1 | 6 | 6 | 1 | 1 | 1 | — | 1 | 0 |
| 5 | 2 | 10 | 11 | 4 | 4 | 4 | — | 4 | 0 |
| 5 | 3 | 14 | 16 | 116 | 60 | 50 | — | 83 | 56 |
| 6 | 1 | 7 | 7 | 1 | 1 | 1 | — | 1 | 0 |
| 6 | 2 | 12 | 13 | 5 | 5 | 5 | — | 5 | 0 |
| 6 | 3 | 17 | 19 | 242 | 111 | 78 | — | 185 | 131 |
| 5 | 4 | 18 | 21 | 10605 | 1626 | — | — | 4777 | 8979 |
| 6 | 4 | 22 | 25 | 42699 | 5099 | — | — | 22834 | 37600 |

Stored: 17236 graphs. Last two rows: `counts_only`.

Reference checks (build_graphs.log, 52/52 agree): `results/graph_counts.txt`; `explore/circuit-general/atlas/REPORT.md` §2; `htk.catalog.enumerate_tight` classes, flags, $|\mathrm{Aut}|$ ($|V|\le 8$); `catalog.tight_ok` ($|V|\le 12$); `_check_admissible` (all); Henneberg I/II for $D=2$; `explore/circuit-general/fiveloop/enum_d3.json` for $(3,5)$.

## Coverage

| D | n | graphs | IDs with values | entries | families |
|---|---|---|---|---|---|
| 2 | 1 | 1 | 1 | 1 | polygon |
| 2 | 2 | 1 | 1 | 2 | theta |
| 2 | 3 | 3 | 1 | 3 | nonSP-C2-n3 |
| 2 | 4 | 13 | 13 | 28 | full_ward-C2-n4, catalogue-C2-n4, nonSP-C2-prism |
| 2 | 5 | 70 | 54 | 200 | forest-census-C2-n5 |
| 2 | 6 | 608 | 3 | 3 | K5-C2-n6 |
| 2 | 7 | 7222 | 0 | 0 | — |
| 3 | 1 | 1 | 1 | 1 | polygon |
| 3 | 2 | 2 | 2 | 4 | theta |
| 3 | 3 | 16 | 14 | 29 | nonSP-C3-n3, atlas-e3-twistor3-C3-n3 |
| 3 | 4 | 230 | 135 | 135 | atlas-e3-bulk3-C3-n4, atlas-e3-twistor4-C3-n4 |
| 3 | 5 | 6856 | 177 | 229 | twistor-sp-C3-n5, bulk3-sp-C3-n5, bulk3-completion-C3-n5, sixdQ3-rooted-C3-n5 |
| 4 | 1 | 1 | 1 | 1 | polygon |
| 4 | 2 | 3 | 3 | 6 | theta |
| 4 | 3 | 42 | 0 | 0 | — |
| 4 | 4 | 1798 | 0 | 0 | — |
| 5 | 1 | 1 | 1 | 1 | polygon |
| 5 | 2 | 4 | 4 | 8 | theta |
| 5 | 3 | 116 | 111 | 111 | tenD-order3-C5-n3 |
| 6 | 1 | 1 | 1 | 1 | polygon |
| 6 | 2 | 5 | 5 | 10 | theta |
| 6 | 3 | 242 | 0 | 0 | — |
| all | | 17236 | 528 | 773 | |

| family | (H,T) | kind | entries | IDs | file | status |
|---|---|---|---|---|---|---|
| polygon | (D,0) | det_sum | 5 | 5 | explore/taxonomy/one-loop/REPORT.md §1 | [drv; chk polygon.log] |
| theta | (D,0), (D−1,1) | det_sum | 30 | 15 | papers/II_supercharges/sec2_setup.tex, tab:theta | untagged |
| nonSP-C2-n3 | (2,0) | det_sum | 3 | 1 | explore/nonSP/README.md l.7–12; results_nonSP_C2.json | untagged |
| full_ward-C2-n4 | (2,0) | det_sum | 13 | 13 | explore/nonSP/verify/full_ward/polynomials.json | untagged |
| catalogue-C2-n4 | (2,0) | fixed | 13 | 13 | explore/nonSP/verify/prism_forcer/catalogue.json | untagged |
| nonSP-C2-prism | (2,0) | det_sum | 2 | 1 | explore/nonSP/results_nonSP_C2.json | untagged |
| nonSP-C3-n3 | (3,0) | fixed | 6 | 6 | explore/nonSP/results_nonSP_C3.json | untagged |
| forest-census-C2-n5 | (2,0) | fixed | 200 | 54 | explore/circuit-general/five-loop-forest-census/certificate.json | [chk] (PLAN.md l.206) |
| twistor-sp-C3-n5 | (3,0) | fixed | 85 | 85 | explore/circuit-general/fiveloop/d3_sp_twistor.jsonl | [chk] (fiveloop/REPORT.md l.265) |
| bulk3-sp-C3-n5 | (3,0) | fixed | 3 | 3 | explore/circuit-general/fiveloop/d3_sp_bulk3.jsonl | [chk] (fiveloop/REPORT.md l.265) |
| bulk3-completion-C3-n5 | (3,0) | det_sum | 92 | 92 | explore/circuit-general/five-loop-completion/certificate.json | [chk] (PLAN.md l.44) |
| atlas-e3-twistor3-C3-n3 | (3,0) | fixed | 23 | 14 | explore/circuit-general/atlas/e3_twistor3.log | [chk] (atlas/REPORT.md l.350) |
| atlas-e3-bulk3-C3-n4 | (3,0) | fixed | 50 | 50 | explore/circuit-general/atlas/e3_bulk3_s{0,1}.log | [chk] (atlas/REPORT.md l.352) |
| atlas-e3-twistor4-C3-n4 | (3,0) | fixed | 85 | 85 | explore/circuit-general/atlas/e3_twistor4_s{0,1}.log | [chk] (atlas/REPORT.md l.353) |
| sixdQ3-rooted-C3-n5 | (3,0) | fixed | 49 | 49 | explore/six-d-Q3/five_loop_periods.jsonl | untagged |
| K5-C2-n6 | (2,0) | fixed | 3 | 3 | explore/circuit-general/series-fibres/six_loop_k5*.json | untagged |
| tenD-order3-C5-n3 | (5,0) | fixed | 111 | 111 | explore/taxonomy/10d-order-three/rooted.jsonl | untagged |

`to_htk` $\neq 1$: sixdQ3-rooted-C3-n5, $I^{S_2} = (-1)^{n(n+1)/2}K_{\mathrm{htk}}$, $n=5$.

## Validation

`validate.py` (seed 20261214, 6 entries per family, `evaluate_bulk`; validate.log):

| check | PASS | FAIL |
|---|---|---|
| counts: re-enumeration = stored IDs, ID sequence, certificate idempotent, `_check_admissible`, `enumerate_tight`, graph_counts.txt, atlas REPORT §2 | 133 | 0 |
| cross-file: full_ward polynomial at catalogue source, transported by $\ell,\varepsilon$ = catalogue.json value | 13 | 0 |
| values | 75 PASS + 6 PASS-SRC | 0 |

| status | meaning |
|---|---|
| PASS | $K_{\mathrm{htk}}[\Gamma_{\mathrm{src}}](\lambda)=c\cdot$value and $K_{\mathrm{htk}}[\Gamma_{\mathrm{can}}](\lambda')=\varepsilon\,c\cdot$value |
| PASS-SRC | first equality; `evaluate_bulk` on $\Gamma_{\mathrm{can}}$ returns `ExactHolomorphicCubeSeries` |
| PASS-CAN | second equality; `evaluate_bulk` on $\Gamma_{\mathrm{src}}$ returns `ExactHolomorphicCubeSeries` |
| NOVALUE | `ExactHolomorphicCubeSeries` on both: 5 (K5-C2-n6 ×3, atlas-e3-twistor4-C3-n4 ×2) |
| SKIP | guard limit: 2 (V0383 RSS, V0353 wall 300 s) |

`det_sum` entries: $\lambda$ = randint$(-4,4)$ on `support`, seed `"{seed}-{vid}"`.

## Replay

```
cd subject/atlas
export PYTHONPATH=$HOME/Library/Python/3.13/lib/python/site-packages   # python-flint 0.9.0
python3 guard.py --rss 3000 --wall 1200 -- python3 build_graphs.py > build_graphs.log 2>&1
python3 guard.py --wall 600 -- python3 build_values.py > build_values.log 2>&1
python3 guard.py --rss 9000 --wall 1200 -- python3 validate.py           # -> validate.log
python3 guard.py --rss 2500 --wall 300 -- python3 validate.py --one V0477
export PATH=/Users/libotao/MinerU/.venv/bin:$PATH PYTHONPATH=$PYTHONPATH:../../code
python3 guard.py --rss 3000 --wall 1200 -- python3 build_values_computed.py run --shard K/S --groups G --wall W [--cpu C] [--retry-killed] [--sp-fallback] [--complete-checks]   # -> values_computed_work/
python3 guard.py --rss 3000 --wall 1200 -- python3 build_values_computed.py assemble    # -> values_computed.json, build_values_computed.log
python3 guard.py --rss 3000 --wall 1200 -- python3 validate_computed.py                # -> validate_computed.log
python3 guard.py --rss 3000 --wall 300 -- python3 build_values_computed.py --worker D3n3-2 0 primary
```

`guard.py [--rss MB] [--wall S] -- cmd`: kills the process tree at RSS or wall limit.
