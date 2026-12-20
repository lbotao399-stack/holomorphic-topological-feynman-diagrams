# Commutative 5d CS on the Costello branch; twist origin; C; locality

Tags: [chk] script + log here; [drv]; [src]; [open]. LaTeX: `costello_branch.tex`, `twist_identification.tex`, `locality.tex`. Imports `deepen/deform/code/ce.py`, `deepen/o3/code/data/theta.pkl` read only.

## 1. Branch [chk branch_check.py]

$\varepsilon U=1$, $\varepsilon\pi\nu=-1/(64\pi^4)$, $\mathfrak{gl}_N$, $N\ge3$, $J_1=e\,j_M+t\,\pi^*D_{\mathfrak{sl}}$.
$$\tfrac12\{J_1,J_1\}-dJ_2+\varepsilon\pi\nu\hbar^2o'=\Big(t^2+et-\frac{N^2\hbar^2}{256\pi^4}\Big)\frac{F_{223}}{12N^2},\qquad[F_{223}]\ne0$$
$$\alpha:=\tfrac e2+t,\qquad 4\alpha^2=e^2+\Big(\frac{N\hbar}{8\pi^2}\Big)^2$$
$$\{J_1,J_2\}-dJ_3+\varepsilon\pi\nu\hbar^2\alpha\,\theta'(d)=0\quad\text{identically}$$
$$J_2=\Big(\frac{e^2}8+\frac{(3N^2+10)\hbar^2}{1280\pi^4}\Big)[p_0p_1]^2f,\qquad J_3=\alpha\Big(\frac{e^2}{24}+\frac{(2N^2+5)\hbar^2}{1920\pi^4}\Big)\pi^*D_3+\frac e6\Big(\frac{e^2}8+\frac{(3N^2+10)\hbar^2}{1280\pi^4}\Big)(D_3-\pi^*D_3)+z'S_{0,3}$$
The [weight-four scalar calculation](../line-defects/m2-fusion/projection.md) fixes $z'=-e\hbar^2/(1280\pi^4)$. The positive $1/2560$ in the old branch fragment belongs to the unprojected coefficient.

$e=0$: $\alpha=\pm N\hbar/(16\pi^2)$ = paper's $a$, $i_2$, $i_3$. $\hbar=0$: Moyal $s_e$ through $e^3$.
$|\hbar|<8\pi^2|e|/N$: $t=\frac e2(\sqrt{1+x^2}-1)=\frac{N^2\hbar^2}{256\pi^4e}-\frac{N^4\hbar^4}{65536\pi^8e^3}+\dots$, $x=\frac{N\hbar}{8\pi^2e}$;
$[J_3]_{D_3}=\frac{e^3}{48}+\frac{(21N^2+40)e\hbar^2}{30720\pi^4}+\frac{N^2(27N^2+80)\hbar^4}{7864320\pi^8e}+O(\hbar^6/e^3)$; odd powers of $\hbar$ absent. Agrees with `deepen/moyal` (`check_laurent.py`, `solve_laurent.py 2` replayed).
$\alpha=\frac{\mathrm{sgn}\,e}2\sqrt{e^2+(N\hbar/8\pi^2)^2}$ is real analytic separately for $e>0$ and $e<0$.  $\lim_{e\to0\pm}\alpha=\pm N|\hbar|/(16\pi^2)$; $e_{\rm eff}=\pm N\hbar/(8\pi^2)$.
Mechanism: $\{j_M,\pi^*D_{\mathfrak{sl}}\}=F_{223}/(12N^2)+(\tfrac12+\tfrac2{N^2})\beta$.
Normalization [src Costello 1705.02500 §§5,7, Prop. 9.3.1, Lemma 11.0.1, Thm 16.0.1]: $\hbar=\hbar_{\rm QFT}$, $e=c$, $\hbar_{\rm QFT}=2^5\pi^2\hbar_{\rm comb}+f_2(\kappa)\hbar_{\rm comb}^2$; $4\alpha^2=e^2+16N^2\hbar_{\rm comb}^2$.
$i_2$ does not fix the $\kappa$-linear part of $f_2$ [drv]; multi-trace pole term $-8NS_1+16S_0$ vs `explore/line-defects/costello_f2` [open].

## 2. Twist identification [src; drv]

ESW Thm 9.4 / Yoo Prop. 2.22(d): minimal twist of 5d N=2 SYM = BF theory $T^*[-1]\mathrm{Map}(\mathbb C^2\times\mathbb R_{dR},\mathfrak g/\mathfrak g)$; $N_B^{\rm ext}=1-L\Rightarrow L\le1$, one-loop contacts vanish ⇒ quantizes for every $\mathfrak g$. The single-field theory is Costello's Ω-background twisted 7d theory (1610.04144 §§8.1, 8.4; Prop. 6.0.2, Thm 8.4.1; TN$_k$). Triholomorphic $U(1)$ exists only for cyclic $\Gamma$; O6 forces $e=0$ ⇒ D/E give the commutative, obstructed theory. $\int CS_5=-3F_D$ [chk repo `notes/interpretation/cs_restriction_check.py`]; cubic CS only for $SU(N\ge3)$ [src IMS §2.2].

## 3. Charge conjugation $C(X)=-X^{\mathsf T}$ [chk locality_check.py; drv]

$Cf=f$, $CD=-D$, $CS_1=-S_1$, $CS_0=-S_0$, $Co'=o'$, $C\theta'(d)=-\theta'(d)$; $H^3(C_{\mathfrak g})^C=\mathbb C[s_0]$ ($N=7$, eight bidegrees). $N\ge3$: no $C$-invariant local quantization through $\hbar^2$; $C^*S_a=S_{-a}$. Orientifolds $\mathfrak{so}_N$, $\mathfrak{sp}_N$: obstructed except $\mathfrak{so}_3$, $\mathfrak{so}_4$, $\mathfrak{so}_6\cong\mathfrak{sl}_4$.

## 4. Locality [drv; chk bookkeeping]

$\Gamma_0=\{(r,ru_1,ru_2)\}$, $\delta(w)=w_\tau+2w_{\bar1}+2w_{\bar2}$. $\{V^{[\chi]},V^{[\chi']}\}\subset V^{[\chi\chi'\det]}$; $V^{[\det^{n-1}]}$ cohomology $\psi_UH(C_{\mathfrak g})_{(n,n)}$; $\mathrm{ev}=\psi_U^{-1}\circ$(no $\partial_\tau,\partial_{\bar z}$) chain map, $[X]=\psi_U[\mathrm{ev}X]$ (replaces η-equivariance). No-go for simple $\mathfrak g\ne\mathfrak{sl}_N$ with arbitrary translation-invariant local counterterms (homotopy invariance cited to Costello 0706.1533 §§12–13, location not re-verified). [open] uniqueness with counterterm components $w\ne0$, $\delta(w)=0$.

## Replay

```
./guard.sh branch_check.log 1200 3000 python3 branch_check.py        # ALL_PASS 2 s
./guard.sh locality_check.log 1200 3000 python3 locality_check.py    # ALL_PASS 1 s
./guard.sh replay_check_laurent.log 600 3000 python3 ../../deepen/moyal/check_laurent.py
./guard.sh replay_solve_laurent.log 900 3000 python3 ../../deepen/moyal/solve_laurent.py 2
```
Replayed 2026-12-07 (branch_check, locality_check): logs equal.
