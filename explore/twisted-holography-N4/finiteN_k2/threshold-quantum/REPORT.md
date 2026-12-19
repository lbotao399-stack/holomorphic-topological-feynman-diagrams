# Quantum fate of the rank-two threshold class $\mathcal O_0$

Tags: [chk] script + log here; [drv]; [src]; [open]. Paper III: Proposition `prop:Qcompletion`, Proposition `prop:spin` (refined).

## 0. Setup [chk t1_checks, t2_symmetry, t3_nilpotency]

$X_{a,b,S}$: coefficient of $z_1^az_2^b\theta^S$ in $C$, $Q_0C=C^2$, $2J_L(X_{a,b,S})=|S|+a+b-1$. $\mathbf Q=Q_0+\sum_n\nu_n\hbar^nQ_n$, $Q_n$ the LLC fan; $Q_n:(q;n_+,n_-)_\ell\to(q-n(1,1,1);n_++n,n_-+n)_{\ell+1-n}$, lowers $2J_L$ by 1, preserves level.
Level-24 ranks $1,5,47,105,123,103,40,14,0$, $H=0,0,1,1,4,0,4,0,1$ (= prop:bdry). $\{Q_0,Q_1\}=0$ on 4614 cochains; $Q_1^2+\nu_2\{Q_0,Q_2\}=0$ (1995), $\nu_3\{Q_0,Q_3\}+\nu_2\{Q_1,Q_2\}=0$ (564): $\nu_n=(-2)^{n-1}$, $n\le3$. Sign variants fail. $[Q_0,\mathfrak{gl}(3)_\theta\oplus\mathfrak{sl}(2)_z]=0$, $[Q_1,\mathfrak{gl}(3)_\theta]=0$.

## 1. Selection rule [drv; chk s1_spin_counts]

$$2J_L(\mathcal O)+\#_c(\mathcal O)<2n-1\ \Rightarrow\ Q_n\mathcal O=0$$
(Berezin: $\sum_j|S_j|\ge3n$ over $n+1$ spokes; $2J_L(c)=-1$.) $2J_L(\mathcal O_0)=5$, $\#_c=0$ ⇒ $Q_{n\ge4}\mathcal O_0=0$ (LLC b-00096: $n>5$).

## 2. Index [chk s1_spin_counts; drv U(2)]

Sectors $(4-m,4-m,4-m;m,m)$, level 24, $m=0..4$: $\chi_{SU(2)}=9-291+792-234+5=281$, $\chi_{U(2)}=-3+24+206+53-1=279$. $\mathbf Q_{U(2)}=\mathbf Q_{SU(2)}\otimes1$.

## 3. Completion [chk s2_targets, s4_chain, s5, s6_exact_lift, s7_multiprime]

| $r$ | target | $H(Q_0)$ | singlets |
|---|---|---|---|
| 1 | $(3,3,3;1,1)_7$ | 0 | – |
| 2 | $(2,2,2;2,2)_6$ | 632 | 38 |
| 3 | $(1,1,1;3,3)_5$ | 0 | – |
| 4 | $(0,0,0;4,4)_4$ | 4 (exact) | 1 |

$Q_1\mathcal O_0\ne0$ (2553 terms), $Q_2\mathcal O_0\ne0$, $Q_3\mathcal O_0=0$, $Q_4\mathcal O_0=0$.
$$Q_0\mathcal O_m+\sum_{j=1}^m\nu_jQ_j\mathcal O_{m-j}=0,\quad m=1..4,\qquad \mathrm{supp}\,\mathcal O_m=2122,4391,1397,19$$
Solved mod 6 primes, CRT + rational reconstruction ($\le68$-bit entries), verified over $\mathbb Q$ on full component polynomials, residual 0. Exact $\mathcal O_1..\mathcal O_4$: `s6_O_exact.json`.
$k\ge5$: sector $q<0$ empty ⇒ $\mathbf Q\mathcal O=0$ to all orders. Non-exact: $P_{-n}$ would have $n_\pm<0$ ⇒ $\mathcal O_0=Q_0P_0$, contradiction. $d_2=d_4=0$ by computation, not by counting.

## 4. Comparison [src]

BMV 2306.04693 fn. 5 (one-loop survival): agrees at $\hbar^1$. Chang–Lin 2510.24008 (survival from absent partners): $E_1$ targets are nonzero (632, 4); conclusion agrees. Choi–Lee 2511.09519 (Konishi $Q_K$, $Q_0$-exact): different deformation. Budzik–Kulp 2512.07771: survival scheme-independent ($\nu_2,\nu_3$ fixed by $\mathbf Q^2=0$).

[chk] $[Q_1\mathcal O_n]\ne0$ for every $n\ge1$ in the [boundary calculation](../../../../subject/physics/bps/tower/). [open] Brane-side operation on $\Xi_k$.

## Replay (python-flint on `PYTHONPATH`; caches rebuilt in scratch)

```
./guard.sh s1_spin_counts.log 1200 3000 python3 s1_spin_counts.py                 # 5 s
./guard.sh t1_checks.log 1200 3000 python3 t1_checks.py                           # 23 s
./guard.sh t2_symmetry.log 1200 3000 python3 t2_symmetry.py                       # 27 s
./guard.sh t3_nilpotency.log 1200 3000 python3 t3_nilpotency.py                   # 1031 s, 324 MB
./guard.sh s2_m1.log 1200 3000 python3 s2_targets.py 1 2147483647 3,4,5,6,7,8,9,10,11   # 25 s, 1.26 GB
./guard.sh s2_m3.log 1200 3000 python3 s2_targets.py 3 2147483647                 # 5 s
./guard.sh s5_exactQ_small.log 1200 3000 python3 s5_exactQ_small.py               # 1 s
P=2147483647; for st in "solve 1" "images 1 1 0 7000" "solve 2" "images 2 1 0 7000" "images 1 2 0 7000" "solve 3" "images 3 1 0 7000" "images 2 2 0 7000" "images 1 3 0 7000" "solve 4"; do ./guard.sh tmp.log 1200 3000 python3 s4_chain.py $P ${=st}; done
for jm in "0 1" "0 2" "0 3" "0 4" "1 0" "2 0" "3 0" "1 1" "2 1" "3 1" "1 2" "2 2" "1 3"; do ./guard.sh tmp.log 1200 3000 python3 s7_multiprime.py exact ${=jm}; done
./guard.sh s7_solve.log 1200 3000 python3 s7_multiprime.py solve 2147483647 2147483629 4611686018427387847 4611686018427387817 4611686018427387787 4611686018427387761
./guard.sh s6_exact_lift.log 1200 3000 python3 s6_exact_lift.py 2147483647 2147483629 4611686018427387847 4611686018427387817 4611686018427387787 4611686018427387761   # 238 s, 325 MB
```
Replayed 2026-12-08: s1_spin_counts, t1_checks, t2_symmetry, s5_exactQ_small, s2_m3 equal up to timing.
