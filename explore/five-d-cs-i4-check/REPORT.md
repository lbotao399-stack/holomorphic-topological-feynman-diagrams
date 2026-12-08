# Fourth-order counterterm $i_4$ (5d CS on $\mathbb R\times\mathbb C^2$): independent checks

Tags: [chk] script + log here; [drv]; [open]. Paper II: Remark `rem:general-n`, Theorem `thm:i4`, Table `tab:bare4`, eq. `four-bare-sum`.

## 1. Heat constant at every $n$ [drv; chk]

Tight graph at $(2,1)$: $N=3n+1$, $|V|-1=2n+1$, $N-|V|+1=n$; per edge $t_e^{5/2}t_e^{-1/2}t_e^{-2}=1$;
$$(4\pi^{5/2})^{-N}\bigl(4(4\pi)^{5/2}\bigr)^{|V|-1}4^{2n}32^{-N}=2^{-7n+4n}\pi^{-5n/2}=(8\pi^{5/2})^{-n},$$
$$\varsigma^{\rm ext}s_1s_2=(-1)^{\binom{3n+1}2}(-1)^{2n}=(-1)^{n(n-1)/2}.$$
Pointwise $\Phi_j=(-1)^{n(n-1)/2}(8\pi^{5/2})^{-n}D_{\rm htk}(t)(-1)^jt_j$ on every facet:

| $n$ | graphs | facets × points | nonzero | ratio |
|---|---|---|---|---|
| 2 | 4 | 7 × 3 | 77 | $-1/(64\pi^5)$ |
| 3 | 3 | 10 × 2 | 0 | both sides 0 |
| 4 | 50 | 13 × 3 | 1911 | $+1/(4096\pi^{10})$ |
| 6 | subdivided Petersen | 19 × 1 | 19 | $-1/(262144\pi^{15})$ |

Facet extension of `raw_four`: 50 graphs × 13 pivots × 5 points, 3250 checks (3185 nonzero), equal to `vcore.density_slice`.

## 2. Bare four-loop values without master reduction [chk]

Periods $\int\prod_et_e^{\alpha_e-1}U^{-11/2}\Omega$ by three-point position integrals (prism, $K_{3,3}$), tetrahedron with one half-integer edge (doubled-edge graphs), gamma factors (series-parallel); 5374 periods; all four rows of Tab. bare4 and
$$\sum=-\tfrac{172}{945}+N^2\Bigl(\tfrac{139229}{48600}-\tfrac{35701\pi^2}{120960}\Bigr)+N^4\Bigl(\tfrac{760981}{3402000}-\tfrac{130727\pi^2}{5806080}\Bigr);$$
117/117 graph-rank cells equal the archived values.
Numerators: fibre integrals of exact pointwise densities = inherited $\prod R^hP_k(R)/(\mathrm{den}\cdot U^5)$, ratio 1 in all 89 nonzero cells; absent cells 0 = 0.
Independent `BulkPolynomial` route: graphs 0, 3, 11 equal. [open] $K_{3,3}$ graphs exceed the term budget (6M); covered by the numerator and period checks.

## 3. Assembly [chk]

$$\tfrac{21221N^4+85304N^2+192480}{3628800}+\tfrac1{16}\sum,\qquad \tfrac{192480}{3628800}-\tfrac{172}{16\cdot945}=\tfrac1{24},$$
reproduces the bracket of Thm i4. Inputs not re-derived: $\epsilon U=1$ [drv]; `verify_four_point.py` not rerun.

## Replay (`PYTHONPATH=<python-flint>`)

```
./guard.sh heat_constant_n4a.log 1200 3000 python3 heat_constant.py --n 2 3 4 --points 3 --graphs 0,...,24 --json heat_constant_n4a.json   # 154 s
./guard.sh heat_constant_n4b.log 1200 3000 python3 heat_constant.py --n 4 --points 3 --graphs 25,...,49 --json heat_constant_n4b.json      # 186 s
./guard.sh heat_constant_n6.log 1150 3000 python3 heat_constant.py --n 6 --points 1 --json heat_constant_n6.json                          # 719 s
./guard.sh raw_four_ext.log 1200 3000 python3 raw_four_ext.py --points 5 --json raw_four_ext.json                                         # 131 s
./guard.sh cyclic_threepoint.log 1200 3000 python3 cyclic_threepoint.py                                                                  # 6 s
python3 numerator_check.py --graphs 0-24 --points 1    # 1010 s (also 25-37, 38-40, 41-43, 44-46, 47-49)
python3 bare_independent.py --graphs 0,3,11 --mode both   # 85 s
python3 assemble_check.py                                 # 3 s
```
Replayed 2026-12-08: `cyclic_threepoint.py` (JSON byte-identical), `assemble_check.py` (all equal), `numerator_check.py --graphs 41-43` (records identical), `raw_four_ext.py --points 5` (JSON byte-identical).
