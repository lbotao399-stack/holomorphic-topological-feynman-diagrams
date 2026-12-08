# Single-trace spectator fan at every order and genus

Tags: [chk] script + log here; [drv]; [src]. Paper III: Proposition `prop:handles`, Definition `def:fanmodel`, Lemmas `lem:fanmodel`, `lem:gaps`, Proposition `prop:B1all`, Theorem `thm:fanclosed`, Corollary `cor:fanclosed`.

## 1. Model [drv; chk physical_wick, $n\le8$]

$m=n+1$, $c(g)=g+1$, $\sigma\in C_m$, $\pi=\sigma c$, $P_n=\sum_\sigma w(\sigma)N^{\kappa(\pi)-1}$, $w=L+\sum_{d=1}^{L-1}d(-1)^{k_d}\binom m{k_d}$; equals $[\operatorname{tr}DEF]\langle\operatorname{tr}(X^mF)\operatorname{tr}(\mathrm{ad}_Y^m(D)E)\rangle$ per $\sigma$.

## 2. One handle [drv; chk]

$$B_{n,1}=\binom{n+3}4+1-\bigl(1-(-1)^n\bigr)(n-1)=\binom{n+2}4+n(n-1)+\binom n3+2+(-1)^n(n-1),\quad n\ge2.$$

## 3. All genera [drv; chk hook_weingarten $m\le40$, fan_enum $n\le13$]

$\Delta_k=(N^{\overline k}-N^{\underline k})/k!$:
$$n\ \text{even}:\ (N^2-1)P_n=(n+1)!\,(\Delta_{n+3}-1),\qquad n\ \text{odd}:\ (N^2-1)(N^2-4)P_n=(n+1)!\,\bigl(N^2\Delta_{n+3}-2N\Delta_{n+2}-N(N^2-2)\bigr).$$
Proof: hook expansion of $\sum_{C_m}$, $\hat\chi$ generating function, Weingarten inversion on $S_3,S_2$, closed $\Psi_{m,r}$, Vandermonde sums.
Corollaries: Stirling form of $B_{n,h}$; $[N^0]P_n=(n+1)!$ ($n$ even), $[N^1]P_n=(n+1)!/2$ ($n$ odd); $\mathcal E(x)=(1-x)^{-N}-(1+x)^N$ generating functions (cf. Harer–Zagier); $(N^2-1)P_n=U_{n+2}-(n+1)!$, $U_m=\sum_{C_m}N^{\kappa(\sigma c)}$.

| $n$ | $B_{n,h}$, $h=0,1,\dots$ |
|---|---|
| 10 | 1 716 89519 2731444 20859840 39916800 |
| 11 | 1 982 170929 7411128 82391040 239500800 |
| 12 | 1 1366 356721 25894376 565545488 3527347968 6227020800 |
| 13 | 1 1797 625415 61566847 1863638324 16518470976 43589145600 |

## Replay

```
cc -O2 -o fan_enum fan_enum.c && ./guard.sh logs/fan_enum_2_12.log 1200 3000 ./fan_enum 2 12   # 24 s
./guard.sh logs/fan_enum_13.log 1200 3000 ./fan_enum 13 13                                   # 304 s
./guard.sh logs/physical_wick.log 1200 3000 python3 physical_wick.py 8                       # 13 s
./guard.sh logs/hook_weingarten.log 1200 3000 python3 hook_weingarten.py 12 40               # 102 s
./guard.sh logs/reduce_handles.log 1200 3000 python3 reduce_handles.py 3 40                  # 1 s
./guard.sh logs/closed_form.log 1200 3000 python3 closed_form.py 40                          # 7 s (reads the logs above)
```
Replayed 2026-12-08: fan_enum 2–12, physical_wick 8, hook_weingarten 12 40, closed_form 40 — equal up to timing.
