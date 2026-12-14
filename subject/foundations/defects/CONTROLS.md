# Controls: circuit representation (htk) vs direct integration, $H+T\le6$, $T\le2$

$$
\mathcal K_{\rm pos}=\varsigma^{\rm ext}\mathcal K_{\rm htk},\qquad \varsigma^{\rm ext}=(-1)^{\binom N2\binom D2+nD+(|V|-1)n\binom D2}\quad(\texttt{code/htk/CONVENTIONS.md}\ \S4).
$$

Environment (all runs, 2026-12-14):

```
cd REPO && export PATH=/Users/libotao/MinerU/.venv/bin:$PATH PYTHONPATH=$HOME/Library/Python/3.13/lib/python/site-packages:$PWD/code PYTHONDONTWRITEBYTECODE=1
G="python3 subject/atlas/guard.py --rss 3000 --wall 1200 --"          # from REPO
g="python3 ../../atlas/guard.py --rss 3000 --wall 1200 --"            # from subject/foundations/defects
```

## 1. Existing controls (rerun)

| file / command | $(H,T)$ | graph | method | result | time, peak RSS |
|---|---|---|---|---|---|
| `$G python3 code/tests/verify_independent.py exact1` | (2,0) (3,0) (4,0) | triangle; box, polygon(4); pentagon | own Schwinger density, exact Dirichlet simplex integration vs `htk.kernel_exact` | 24/24 exact | 114.5 s, 140 MB |
| `$G python3 code/tests/verify_independent.py integrals` | (2,0) | triangle, fan2, box | own density, log lattice vs `kernel_exact` | 13.3, 9.7, 11.5 digits; then **GUARD KILL** (3219 MB, 381 s) before theta(1,2,2) H1T1, banana(3) H0T1 | — |
| `$G python3 code/tests/verify_independent.py semianalytic1` | (1,1) (2,1) | theta(1,2,2); theta(1,3,3), theta(2,2,3) | own density, exact path-simplex Dirichlet + mpmath tanh-sinh | 17.4, 17.4; 15.8, 15.8, 14.7, 15.8 digits | 455.8 s, 101 MB |
| `$G python3 explore/circuit-general/bulk-fourier/checks.py` | (0,1) (1,1) | bigon $\kappa\neq0$, $(\varepsilon,L)=(2,14)$; tetrahedron, $K_{3,3}$ | analytic finite-cutoff integral inside htk intervals (subdivisions 1–256); exact coefficients | PASS; 50 archived outputs agree | 1.0 s, 102 MB |
| `explore/twoloop-universal/verify/v4_numerics.py` | — | — | — | not run (writes into `explore/`) | — |

Log: `existing_runs.log`. The existing controls integrate independently implemented Schwinger densities; the position-space integral itself is not integrated there.

## 2. New controls (`controls.py`, `posspace.py`)

Position side: vertex positions integrated against $P_e$ (DEFECT.md §0) with $V^a_f=\{v_*\}$, $X_f=0$: sequential one-vertex Gaussian elimination, edge-space Isserlis, incidence minors (no $C$, no $\rho_n$, no $\operatorname{Pf}A$); this $X$-integration is checked against mpmath position quadrature in `check_defect.py` chk1. Schwinger integral:

$$
T=0:\ \ \mathcal K=\int_{\Delta^{N-1}}D_{\rm pos},\ \text{Grundmann–Möller, two exact degrees }(3,5)\ N\le4,\ (5,7)\ N=5,6,\ (7,9)\ N=7\ (\text{rational nodes});
$$

$$
T=1:\ \ \text{theta}(1,D,D),\ t_{P,j}=x_{P,j}/w_P,\ w_A=s^2,\ w_B=(1-s^2)\sin^2\phi,\ w_C=(1-s^2)\cos^2\phi,\ \text{GL}(s,\phi)\times\text{GJ (stick-breaking)};
$$

$$
T=2:\ \ \mathcal K^{\varepsilon,L}=\sum_e\varepsilon\int_{[\varepsilon,L]^{N-1}}D|_{t_e=\varepsilon},\ (\varepsilon,L)=(\tfrac14,1),\ \text{GL in }\log t;\ \ \text{htk: }\texttt{FourierBulkKernel.interval},\ \texttt{ultraviolet\_kernel}.
$$

Pointwise identity $D_{\rm pos}(t)=\varsigma^{\rm ext}D_{\rm htk}(t)$, exact rationals, all 17 graphs $\times$ 3 points: `$g python3 pointwise.py 3` — all identical, 6.8 s, 96 MB (`pointwise.log`).

| $(H,T)$ | graph | method | $\mathcal K_{\rm pos}$ | $\varsigma^{\rm ext}\mathcal K_{\rm htk}$ | agreement | command | time |
|---|---|---|---|---|---|---|---|
| (1,0) | polygon(2) | GM exact | $-5$ | $-5$ | exact | `$g python3 controls.py 1,0` | 0.01 s |
| (2,0) | polygon(3) | GM exact | $1/6$ | $1/6$ | exact | `… controls.py 2,0` | 0.03 s |
| (3,0) | polygon(4) | GM exact | $-911/162$ | $-911/162$ | exact | `… controls.py 3,0` | 0.13 s |
| (4,0) | polygon(5) | GM exact | $2015/576$ | $2015/576$ | exact | `… controls.py 4,0` | 1.55 s |
| (5,0) | polygon(6) | GM exact | $37/30$ | $37/30$ | exact | `… controls.py 5,0` | 2.98 s |
| (6,0) | polygon(7) | GM exact | $-158369/933120$ | $-158369/933120$ | exact | `… controls.py 6,0` | 23.9 s |
| (0,1) | theta(1,1,1) | GL×GJ | 3.141592653589794 | $\pi$ | 15.5 digits | `… controls.py 0,1` | 0.01 s |
| (1,1) | theta(1,2,2) | GL×GJ | −2.356194490192342 | $-3\pi/4$ | 14.9 digits | `… controls.py 1,1` | 0.03 s |
| (2,1) | theta(1,3,3) | GL×GJ | 0.9453866781635918 | $65\pi/216$ | 14.5 digits | `… controls.py 2,1` | 0.13 s |
| (3,1) | theta(1,4,4) | GL×GJ | 0.7500760237737486 | $361\pi/1512$ | 14.2 digits | `… controls.py 3,1` | 0.37 s |
| (4,1) | theta(1,5,5) | GL×GJ | −0.5221147680141702 | $-3768425\pi/22674816$ | 14.0 digits | `… controls.py 4,1` | 2.17 s |
| (5,1) | theta(1,6,6) | GL×GJ | −0.8162009482201276 | $-240004793\pi/923788800$ | 14.2 digits | `… controls.py 5,1` | 22.2 s |
| (0,2) | polygon(3) | heat boundary, GL $m=6,10,14$ | 0.012860427372078867 | sub 64: [0.0126249, 0.0131016] | in interval; GL $m$=10 vs 14 identical | `… controls.py 0,2` | 2.0 s |
| (1,2) | polygon(4) | GL $m=6,9,12$ | 0.00579155266074965 | sub 12: [0.004936, 0.006831]; sub 24: [0.005343, 0.006286] | in both intervals; GL 15.2 digits | `… controls.py 1,2` | 2.3 s |
| (2,2) | polygon(5) | GL $m=6,8,10$ | 0.022361795619294564 | sub 6: [0.01429, 0.03607]; sub 12: [0.01781, 0.02829] | in both intervals; GL 13.2 digits | `… controls.py 2,2` | 13.6 s |
| (3,2) | polygon(6) | GL $m=5,7,9$ | 0.042520413081997825 | sub 4: [0.01892, 0.1049]; sub 8: [0.02804, 0.06603] | in both intervals; GL 11.2 digits | `… controls.py 3,2` | 52.2 s |
| (4,2) | polygon(7) | GL $m=4,6,8$ | −0.00012767281497212788 | sub 3: [−5.862e−4, −3.399e−5]; sub 6: [−2.670e−4, −6.428e−5] | in both intervals; GL 8.9 digits | `… controls.py 4,2` | 356.3 s |

Runs: `$g python3 controls.py` (12 pairs without a complete existing control: (1,0) (5,0) (6,0) (0,1) (3,1) (4,1) (5,1) (0,2)…(4,2)) → `controls.jsonl`, 480.2 s, 964 MB; `$g python3 controls.py 2,0 3,0 4,0 1,1 2,1` → `controls_validation.jsonl`, 4.5 s, 122 MB; finer intervals: `$g python3 controls.py --interval 1,24 2,12 3,8 4,6` → `controls_intervals.jsonl`, 144.2 s, 122 MB. $T=2$: htk density on the same GL nodes agrees with $D_{\rm pos}$ to 14.7–16 digits (pointwise identity); sources and momenta in the jsonl files.

$T=2$, $\varepsilon\to0$ at $L=1$ (position side, finest $m$; $|\Delta_m|$ = difference of the two GL orders); htk: `ultraviolet_kernel` $=0$ (exact bulk vanishing) for all five graphs.

| $(H,T)$ | $\varepsilon=4^{-1}$ | $4^{-2}$ | $4^{-3}$ | $4^{-4}$ | $4^{-5}$ | $4^{-6}$ | $4^{-7}$ | local exponent $\log_4(\mathcal K_j/\mathcal K_{j+1})$ | max $\lvert\Delta_m\rvert$ |
|---|---|---|---|---|---|---|---|---|---|
| (0,2) | 0.01286 | 0.01359 | 0.007009 | 0.002738 | 9.365e−4 | 2.975e−4 | 9.023e−5 | −0.04, 0.48, 0.68, 0.77, 0.83, 0.86 | 8e−17 |
| (1,2) | 0.005792 | 0.01095 | 0.007035 | 0.003032 | 1.091e−3 | 3.570e−4 | 1.104e−4 | −0.46, 0.32, 0.61, 0.74, 0.81, 0.85 | 6e−12 |
| (2,2) | 0.02236 | 0.07705 | 0.06196 | 0.02945 | 0.01114 | | | −0.89, 0.16, 0.54, 0.70 | 4e−10 |
| (3,2) | 0.04252 | 0.2347 | 0.2225 | 0.1129 | | | | −1.23, 0.04, 0.49 | 8e−10 |
| (4,2) | −1.277e−4 | −1.276e−3 | −1.505e−3 | −8.382e−4 | | | | −1.66, −0.12, 0.42 | 2e−8 |

## 3. Failures and limits

1. `verify_independent.py integrals`: killed by the guard (3219 MB > 3000 MB at 381 s); its $T=1$ cases not reached. Replaced by the (0,1), (1,1) rows above.
2. `v4_numerics.py`: not run (output path inside `explore/`).
3. $T=2$, $\varepsilon\to0$: monotone decrease after a turnover at $\varepsilon\approx4^{-2}$–$4^{-3}$, local exponents increasing (0.86 at $\varepsilon=4^{-7}$ for $D=2$); for $D=5,6$ only one or two steps past the turnover within the run. Numerical evidence for the limit $0$, not a proof; the first run at $(\varepsilon,L)=(1,2)$ with momenta up to $5$ was still before the turnover at $\varepsilon=1/64$.
4. $T=2$ htk intervals for $D\ge4$ are wide (first-order cells); the independent digit-level comparison there is the pointwise identity plus GL convergence.
5. $T=1$ controls use only theta$(1,D,D)$ (one free $x$-node suffices: $m_x=1$ and $m_x=2$ identical for (1,1)).
