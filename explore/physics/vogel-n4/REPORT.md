# The detector $n_4=\operatorname{Tr}_{\mathfrak g\otimes\mathfrak g}(P\Omega_{\rm ad}^4)$ in Vogel parameters

Tags: [chk] script + log here; [drv]; [src]. Paper II: eqs. `vogel-traces`, `vogel-dim`, `vogel-detector`, Table `tab:vogel`.

## Derivation [drv; chk derive_n4]

$\kappa$ Killing, $C_{\mathfrak g}=1$, $\Omega|_R=\tfrac12C_R-1$, $\operatorname{Tr}(P\,X\otimes Y)=\operatorname{Tr}(XY)$:
$$\operatorname{Tr}\Omega=0,\ \operatorname{Tr}P\Omega=d,\ \operatorname{Tr}\Omega^2=d,\ \operatorname{Tr}P\Omega^2=\tfrac d2,\ \operatorname{Tr}\Omega^3=-\tfrac d4;\qquad \Omega|_{X_2}=0.$$
[src] $S^2\mathfrak g=\mathbb C\oplus\bigoplus_iY_2(v_i)$, $C_{Y_2(v_i)}=2-v_i/t_V$ (Vogel, Landsberg–Manivel, MSV).
$\hat\Omega=2t_V\Omega$, $S_k=\sum_iy_iv_i^k$: $S_1=-t_V(d+2)$, $S_2=t_V^2(3d-4)$, $S_3=t_V^3(d-8)$;
$$\sum_iy_i\prod_j(v_i-v_j)=0\ \Rightarrow\ \sigma_3d=(v_1-2t_V)(v_2-2t_V)(v_3-2t_V)\quad\text{(dimension formula, derived)}$$
$$(2t_V)^4n_4=16t_V^4+S_4-t_V^4d=-3d\,t_V(t_V\sigma_2+\sigma_3),\qquad n_4=-\frac{3d(t_V\sigma_2+\sigma_3)}{16t_V^3},$$
$$8n_4-3d=-\frac{3d\,(t_V+v_1)(t_V+v_2)(t_V+v_3)}{2t_V^3}.$$

## Verification [chk verify_n4]

Exact $\operatorname{Tr}(P\Omega^4)$ from structure constants (weight-block form; dense $d^2\times d^2$ for $d\le52$): sl2–sl8, so5–so12, sp4–sp12, G2, F4, E6, E7, E8 (Frenkel–Kac cocycle; G2, F4 by folding), D4/B3/C3 by separate constructions. All 25 algebras: direct = formula = Table `tab:vogel`. Per algebra: low traces, $\Omega(\Omega+\tfrac12)(1-P)=0$, $(\Omega+1)\prod_i(\Omega+v_i/2t_V)(1+P)=0$ (checks the [src] input), $S^2$ multiplicities = Landsberg–Manivel dimensions (E8: $1+3875+27000$).

## Replay

```
./guard.sh derive_n4.log 1200 3000 python3 derive_n4.py                                   # 1 s
PYTHONPATH=<python-flint> DENSE_MAX=52 ./guard.sh verify_all.log 1200 3000 python3 verify_n4.py sl2 sl3 sl4 sl5 sl6 sl7 sl8 so5 so6 so7 so8 so9 so10 so11 so12 sp4 sp6 sp8 sp10 sp12 G2 F4 E6 E7 E8 D4fk B3fold C3fold   # 17 s, 458 MB
```
Replayed 2026-12-08: both logs equal up to timing fields.
