# Stable lift: proof of surjectivity; injectivity data

Tags: [chk] script + log here; [drv]; [src]; [open]. Paper III: Theorem `thm:stable` [P+C], Section `sec:inj`, Conjecture `conj:onset`, Supplement S.3 (`supp:stable` = `stable_proof.tex`).

## 1. Stable surjectivity [drv; chk diagram_checks, native_checks]

$G^\pm_A(t)=\sum_{\pi\in S_A}(\pm1)^{|A|-\#\mathrm{cyc}\pi}t^{\#\mathrm{cyc}\pi}\pi=\prod_i(t\pm J^A_i)$ (Jucys), on $V_\lambda$: $\prod_\square(t\pm c(\square))$ (Murphy).
$\Psi(\sigma,\mu)=(\sigma G^-_{A(\mu)}(k),\mu)$, $\Psi\Delta_1=d\Psi$; $k\ge s$ ⇒ $G^-_A(k)$ invertible, $S=\Psi^{-1}s_0\Psi$, $\Delta_1S+S\Delta_1=1-\mathrm{pr}_{\text{all }y}$.
$$t(\rho,x^s)=(-1)^s\bigl(\rho\,G^+_{[s]}(N)\,G^-_{[s]}(k)^{-1},y^s\bigr)$$
order-independent; $\ker G^+_{[s]}(N)=\bigoplus_{\ell(\lambda)>N}$ = rank-$N$ trace identities (Procesi, Razmyslov) ⇒ $t(Q_0C_0)=0$.
$$\Xi=\sum_{j\le L-\ell_{\min}}(-HQ_0)^j(\det m)^N\tilde c,\qquad \int\Xi=Z_k(N)\,c,\quad Z_k(N)=\prod_{j=0}^{k-1}\frac{(N+j)!}{j!}$$
$k\ge L$: $\int$ surjective; one-sided subcomplex $\simeq(C_N,Q_0)$. $\cO_n$: $L=12+6n$.

Exact checks $s\le6$: Jucys factorization (all orders), central characters, Weingarten inverses, Gram ranks ($30651$ entries), homotopy identity on all $3^s$ mark patterns ($2184$), terminal term along all $s!$ orders ($s\le5$, $918$ orders), regularity (divisibility in $\mathbb Z[m_{ab}]$, non-regular controls detected); $4788$ native operator identities; complete lifts ($k=3,4,6$; $\tr(\beta_2\beta_1^2)$ at $(k,N)=(6,1)$: terms $1,528,4242,6073$, residual $0$).

## 2. Injectivity [chk full_scan, onesided_scan, injectivity_runs]

Reduction [drv]: $\mathrm{ml}_s$ clean for $s\le L$ ⇒ $\int$ quasi-iso in every sector with $\le L$ letters ($S_\mu$-invariants, letter-number filtration).

| $(k,N)$ | $H(\mathrm{ml}_s)$, $s=1..6$ | $(k+1)(N+k+1)$ |
|---|---|---|
| (1,0) | 0,0,0,{-3:4},{-3:50},{-3:468} | 4 |
| (1,1) | 1,1,1,1,1,{0:1,-3:25} | 6 |
| (1,2) | 1,2,5,14,42,132 | 8 |
| (1,3) | 1,2,6,23,103,513 | 10 |
| (2,0) | 0×5 | 9 |
| (2,1) | 1×5 | 12 |
| (2,2) | 1,2,5,14 | 15 |
| (3,0) | 0×4 | 16 |
| (3,1) | 1,1,1 | 20 |

One-matrix $x^n$: onset $x^{(k+1)(N+k+1)}$, one class at $g=1-(k+1)^2$, for $(k,N)=(1,0),(1,1),(1,2),(1,3),(1,4),(2,0)$; $(2,1)$ none through $x^8$.
One-sided complex: clean for $s\le N+k$, unclean at $s=N+k+1$.
Mod $p$ ⇒ $\mathbb Q$: $\int$ onto at $g=0$ ($Q_0=0$ on $\mathrm{ml}_s$), $\dim H_{\mathbb Q}\le\dim H_{\mathbb F_p}$.

[open] Conjecture onset: quasi-iso below $(k+1)(N+k+1)$ letters; first kernel $V_\lambda\otimes V_\lambda$, $\lambda=(k+1)\times(N+k+1)$ rectangle, $g=1-(k+1)^2$; identification with the $(k+1)$-giant-graviton term (Budzik–Gaiotto (120)). For $N=2$: $(4,4,4;0,0)$ at $k=2$ clean; $\cO_1$ lifts at $k\ge3$.

## 3. Not computed

Expanded level-36 columns at $k=18$; $k=1$ lift of $\cO_1$ ($\dim V_{T,-9}=2.6\times10^{13}$, `sizes_level36_k1.log`); $(2,2)$ $x^8$ (>1150 s); $\mathrm{ml}_6$ at $k\ge2$.

## 4. Literature [src, `refs_verified.json`]

Jucys RMP 5 (1974) 107; Murphy J. Alg. 69 (1981) 287; Collins IMRN 2003; Collins–Śniady CMP 264 (2006) 773; Procesi Adv. Math. 19 (1976) 306; Razmyslov Math. USSR-Izv. 8 (1974) 727; Howe TAMS 313 (1989) 539.

## Replay

```
./guard2.sh diagram_checks_n6.log 1150 2400 python3 diagram_checks.py 6 5                     # 38 s, 89 MB
PYTHONPATH=<python-flint> ./guard2.sh native_checks.log 1150 2400 python3 native_checks.py   # 28 s, 132 MB
./scan_ml.sh k N smax          # multilinear H, per (k,N); full_scan.log
python3 onesided.py ...        # onesided_scan.log
./replay_injectivity.sh        # onematrix runs; injectivity_runs.log
```
Replayed 2026-12-08: `diagram_checks.py 6 5`, `native_checks.py` JSON equal.
Two exploratory $\mathrm{ml}_7$ runs at $(1,0),(1,1)$ exceeded the 3000 MB cap (3.6, 4.1 GB) before the guard killed them; no results from them are used.
`bgk` is a local build artefact (not committed).
