# GKW bitriangle formula (eq. 109) against $\epsilon_2=-1$, $N_2$, $N_4$

Tags: [src] GKW = Gaiotto–Kulp–Wu, *Higher Operations in Perturbation Theory*, arXiv:2403.13049v1 (HTML v1: equation tag (109) carries the bitriangle $\omega$ with prefactor $-\pi^2/4$; $\alpha_{\rm bitri}=1/(8\pi)$ earlier in the same section); [chk] `check_bitriangle.py` → `check_bitriangle.log` (sympy); [rep] `replay_repo_epsilon2.py` → `replay_repo_epsilon2.log` (python-flint, imports `../epsilon2_sign.py` read-only); [drv].

## 0. Verdict

Misprint in GKW eq. 109: prefactor $-\pi^2/4$ → $+1/(8\pi)$. No convention map. Repo: $\epsilon_2=-1$ ($\iota_E$), $N_2=\hbar^2/16\pi^2$, $N_4=N_2^2$. No downstream change.

## 1. Conventions [src]

$$\mathrm{dVol}=\frac{dx^{\mathbb C}}{2\pi i},\quad \int\pi^{-T/2}e^{-x^{\mathbb R}\cdot x^{\mathbb R}-x^{\mathbb C}\bar x^{\mathbb C}}\mathrm{dVol}\,d\bar x^{\mathbb C}dx^{\mathbb R}=1\quad(48,49)$$
$$I_\Gamma=\int\Big[\prod_{v\ne v_*}\mathrm{dVol}_ve^{\lambda_vx_v^{\mathbb C}}\Big]\prod_e\mathcal P(x_{e(0)}-x_{e(1)};t_e),\quad \mathcal P=\pi^{-T/2}e^{-s^2-x^{\mathbb C}y}dy\,ds,\ y=\bar x^{\mathbb C}/t,\ s=x^{\mathbb R}/t^{1/2}\quad(59,60)$$
$$\omega_\Gamma=\alpha_\Gamma^T\prod_i\rho_\Gamma[\lambda^i;z^i]$$
Edges $12,23,24,31,43$ = repo $(0,1),(1,2),(1,3),(2,0),(3,2)$, $v_*=4$ = repo root 3; $\lambda_{1,2,3}$ = repo $\lambda_{0,1,2}$.
$$U=t_{12}t_{23}+t_{12}t_{24}+t_{23}t_{24}+t_{23}t_{31}+t_{24}t_{31}+t_{12}t_{43}+t_{23}t_{43}+t_{31}t_{43}$$

## 2. Direct pushforward, $(H,T)=(1,1)$ [drv; chk; rep]

$$dy_e\,ds_e=t_e^{-7/2}(t_ed\bar z_e-\bar z_edt_e)(t_edu_e-\tfrac12u_edt_e)$$
$$\int\prod_v\mathrm{dVol}_vd\bar z_v\,e^{\sum_vz_v(\lambda_v-(L\bar z)_v)}g(\bar z)=\frac{g(L^{-1}\lambda)}{\det L},\qquad \pi^{-5/2}\!\int d^3u\,e^{-u^{\mathsf T}Lu}g=\frac{\mathbb E[g]}{\pi\sqrt{\det L}},\ \mathbb E[u_vu_w]=\tfrac12L^{-1}_{vw},\ \det L=\frac{U}{\prod t}$$
$$\text{cofactor}(\widehat{dt_e})=-\frac{(-1)^et_e}{8U}\Big(\prod t\Big)^2\lambda_1(\lambda_1+\lambda_2+\lambda_3),\qquad \text{prefactor }\frac{1}{\pi(\prod t)^2U^{3/2}}$$
$$\omega^{\rm dir}=-\frac{\lambda_1(\lambda_1+\lambda_2+\lambda_3)}{8\pi U^{5/2}}\iota_E(dt_{12}dt_{23}dt_{24}dt_{31}dt_{43})$$
[chk] 4 rational $t$-points, symbolic $\lambda$; [rep] all $t,\lambda$: `derive()` = committed `epsilon2_sign.json`.

## 3. Printed eq. 109 [src; chk]

$$d\mathrm{Vol}_t=-\iota_E/\textstyle\prod t,\qquad \omega^{109}|_{z=0}=-\tfrac{\pi^2}{4}U^{-5/2}(\prod t)\lambda_1(\lambda_1+\lambda_2+\lambda_3)d\mathrm{Vol}_t=+\tfrac{\pi^2}{4}\tfrac{\lambda_1(\lambda_1+\lambda_2+\lambda_3)}{U^{5/2}}\iota_E=-2\pi^3\omega^{\rm dir}$$
(equality of 4-forms; orientation-free)

## 4. Same paper, same conventions [chk]

| GKW | direct/printed |
|---|---|
| $\alpha_{\rm bitri}$ (0,1) | 1; $\alpha^2=0$ |
| $\omega^{\rm dir}/(\alpha\wedge\rho)$ | 1 |
| $\omega_{\Gamma_C}$ (1,1) | $-1$ |
| $\omega_{\Gamma_A}$ (0,2) | $-1$ |
| $\omega^{109}$ | $-1/(2\pi^3)$ |

$\int_{i\mathbb R}\frac{dx}{2\pi i}e^{xw}=\delta(w)\Rightarrow\rho\in\mathbb Q(t,\lambda)$; $\alpha\propto(8\pi)^{-1}\Rightarrow\omega\propto\pi^{-1}$.
$$\alpha\sim c_T^5,\ \omega_{\Gamma_C}\sim c_Hc_T^3,\ \omega_{\rm bitri}\sim c_H^3c_T^5;\quad |c_T^5|=|c_Hc_T^3|=1\Rightarrow|c_H^3c_T^5|=1\ne2\pi^3$$
Corrected: $\omega_{\rm bitri}|_{z=0}=\frac{1}{8\pi}U^{-5/2}(t_{12}t_{23}t_{31}t_{24}t_{43})\lambda_1(\lambda_1+\lambda_2+\lambda_3)d\mathrm{Vol}_t$. Same line: typo `\lambda\,,_2`.

## 5. $\epsilon_2$, orientation [drv; chk]

$$\omega^{\rm dir}/K^{\rm htk}=-\tfrac1{4\pi},\quad \omega^{109}/K^{\rm htk}=+\tfrac{\pi^2}{2},\quad K^{\rm htk}=\tfrac{\lambda_1(\lambda_1+\lambda_2+\lambda_3)}{2U^{5/2}}\iota_E$$

| $(H,T)$, $E$ | $\iota_E$-integral | GKW | ratio |
|---|---|---|---|
| (0,1), 1 | 1 | 1 | 1 |
| (0,1), 3 | 0.25 (float) | 1/4 | 1 |
| (1,0), 1 | 1 | 1 | 1 |
| (1,0), 2 | $-\lambda$ | $\lambda$ | $-1$ |
| (1,0), 3 | $\lambda^2/2$ | $\lambda^2/2$ | 1 |

$$\mathcal P=dt\,B+K:\ \int_0^\infty B\,dt=-\tfrac12\operatorname{sign}u\ (T),\ -\tfrac1x\ (H)\ \Rightarrow\ \text{ratio }(-1)^{E-1};\ E=5:\ +1$$

## 6. Downstream

$$N_2=-\epsilon_2\tfrac{\hbar^2}{16\pi^2}=\tfrac{\hbar^2}{16\pi^2},\qquad N_4=\epsilon_4\tfrac{\hbar^4}{256\pi^4}=N_2^2$$

| result | depends on | change |
|---|---|---|
| $N_2$ (notes/3d-supercharge eq:normalization, eq:densities; ../README.md) | $\epsilon_2$, $1/4\pi$ | none |
| $N_4=N_2^2$ | $\epsilon_4$, $(4\pi)^{-2}$ | none |
| $\{Q_0,Q_2\}=0$, $(Q^2)_{\hbar^4}=0$, rk $d_2$, $E_3$, GL(2)+1F $J_w=20$, tadpole moments | invariant under $N_2\to-N_2$ | none |
| eq:lift $Q(x-N_2w)=0$, closed_lifts.py; $Q(-\tfrac12B^2\partial c+B\partial\phi\psi)=\tfrac12N_2\partial c\partial^2c$ | sign, size of $N_2$ | none |
| notes/flagship/flagship.tex GKW bitriangle | quotes $-\pi^2/4$ | prefactor is the misprint; $t$-dependence stands |

eq. 109 adopted: $N_2\to-\pi\hbar^2/8$, contradicts $N_4=N_2^2$, $|N_4|=\hbar^4/256\pi^4$.

## 7. Replay

```bash
python3 -I check_bitriangle.py                 # sympy only, ~40 s
PYTHONPATH=<python-flint site-packages> python3 replay_repo_epsilon2.py
```
