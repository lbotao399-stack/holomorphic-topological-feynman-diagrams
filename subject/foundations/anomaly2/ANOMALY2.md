# Two-loop anomaly at $T=0$

Text: `subject/foundations/text/sections/s09_quantization.tex`, blocks after Corollary `cor:anom`:
`prop:G2`, `thm:theta`, `lem:rank`, `lem:weight`, `thm:omega2`, `cor:anomall`, `calc:anom2`.

## A. Graphs — `prop:G2`

$$
\mathcal G_{H,0}(2)=\{\Theta_{\ell_1\ell_2\ell_3}:\ 1\le\ell_1\le\ell_2\le\ell_3\le H,\ \ell_1+\ell_2+\ell_3=2H+1\},\qquad
|\mathcal G_{H,0}(2)|=p_{\le3}(H-1)=\lfloor (H+2)^2/12+1/2\rfloor .
$$

Proof chain ($f(S)=H|V_S|-H-1-(H-1)|I_S|$, `eq:admissible`, $D=H$):

$$
\begin{aligned}
&|V|=2H,\ |I|=2H+1;\qquad f(V\setminus\text{leaf})=-1\ \Rightarrow\ \deg\ge2,\ \textstyle\sum(\deg-2)=2;\\
&\Gamma\in\{\text{figure eight, dumbbell},\Theta\};\qquad f(V(Z))=|Z|-H-1\ (I_{V(Z)}=Z)\ \Rightarrow\ |Z_1|+|Z_2|\ge2H+2>|I|;\\
&\Theta:\ f(V(P_i\cup P_j))=H-\ell_k\ (\ell_k\ge2);\qquad f(S)=|V_S|+(H-1)(c-b)-H-1\ge0\ \ (b=0,1,2);\\
&\bar\ell_k=H-\ell_k:\ \text{partitions of }H-1\text{ into}\le3\text{ parts};\quad p_{\le3}(N)=\tfrac{(N+3)^2}{12}-\tfrac7{72}+\tfrac{(-1)^N}8+\tfrac29c_3(N).
\end{aligned}
$$

Counts $H=1..12$: 1, 1, 2, 3, 4, 5, 7, 8, 10, 12, 14, 16 (OEIS A001399).

## B. Kernels — `thm:theta`

Standard labelling: $v_{1,1..\ell_1-1},v_{2,\bullet},v_{3,\bullet},w,u=v_*$; edges $P_1,P_2,P_3$, on $P_k$: $w\to v_{k,1}\to\dots\to u$.

$$
\mathcal K_\Theta(\lambda;0)=(-1)^{\binom{H+1}2+\ell_1\ell_2}\frac{\bar\ell_1!\bar\ell_2!\bar\ell_3!}{(H+1)!(\ell_1-1)!(\ell_2-1)!(\ell_3-1)!}
\operatorname{Sp}(\bar\lambda_\star,\boldsymbol\lambda_1;\bar\lambda_\star,\boldsymbol\lambda_2\,|\,\boldsymbol\lambda_3),
\qquad \bar\lambda_\star=\lambda_w+\sum_{k,j}\tfrac{\ell_k-j}{\ell_k}\lambda_{v_{k,j}},
$$
$$
\operatorname{Sp}(\boldsymbol a;\boldsymbol b|\boldsymbol c)=\sum_{|T|=H-|\boldsymbol a|}\operatorname{sgn}(T,T^c)[\boldsymbol a,\boldsymbol c_T][\boldsymbol b,\boldsymbol c_{T^c}].
$$

Proof chain:

| step | formula | check (`check_kernels.log`) |
|---|---|---|
| 1 currents | $I_k=\gamma_k\lambda_\star-\sigma_k$, $\gamma_k=T_k^{-1}/\sum T_m^{-1}$, $\sigma_k=\sum_j s_{k,j}\lambda_{v_{k,j}}$ | S1 22/22 |
| 2 form | $\det\binom{B^T}{c_1,c_2}=(-1)^{\ell_2-1}(\ell_1\ell_2+\ell_1\ell_3+\ell_2\ell_3)$; $\Omega=(-1)^{(\ell_2-1)H+\binom H2}dI_1^{1..H}\wedge dI_2^{1..H}$ | S2 23/23 ($H\le7$) |
| 3 orientation | $\iota_E\wedge dt=(-1)^{\ell_2-1}J_+\,d\gamma_1d\gamma_2\,ds$ | S3 7/7 ($H\le4$; script sign $(-1)^{m_1+m_3}\equiv(-1)^{\ell_2-1}$) |
| 4 Jacobian | $\det\mathcal J=(-1)^{\ell_1+\ell_2+H-1+(\ell_2-1)\bar\ell_1}\gamma^{\bar\ell}\operatorname{Sp}(\lambda_\star\dots)$ via divisibility by $\gamma_1^{\bar\ell_1}\gamma_2^{\bar\ell_2}\gamma_3^{\bar\ell_3}\pi^{H-1}$ + one coefficient | S4 33/33 (script sign $(-1)^{m_1+m_3+\bar\ell_1\ell_2}$, equal mod 2) |
| 5 average | $\mathbb E\,\beta(\lambda_\star,\lambda_\star)=\beta(\bar\lambda_\star,\bar\lambda_\star)$, $\beta$ antisymmetric on $P_3$ (coproduct) | S5 7/7 ($H\le4$); control: single split terms carry covariance 3/3 |
| 6 integral | Dirichlet $\bar\ell!/(H+1)!$, $\operatorname{vol}\triangle_m=1/m!$, sign sum $\equiv\binom{H+1}2+\ell_1\ell_2$ | S6 |
| value | closed form $=$ `evaluate(edges,H,0,lam)` | S6 33/33 general, 33/33 anomaly sources, $H\le5$ |
| literature | arXiv:2207.14321 eq. (96) $=-\mathcal K_{\Theta_{122}}$ (bitriangle, ref. vertex 4) | S7 4/4 |

Anomaly sources (cubic vertices): $\lambda_w=\lambda_u=0$. Values: $\mathcal K_{\Theta_{111}}=\lambda_w^2/2$; $H=3$: $\mathcal K_{\Theta_{133}}=-\Delta^2/432$, $\mathcal K_{\Theta_{223}}=0$; $H=2$: $\mathcal K_{\Theta_{122}}=0$; $4\le H\le9$: every $\mathcal K_\Theta\not\equiv0$ (`check_lemmas.log`, T).

## C. Lemmas

`lem:rank`: $\mathcal K_\Gamma(g\lambda;0)=(\det g)^n\mathcal K_\Gamma(\lambda;0)$; $\dim\operatorname{span}\lambda<H\Rightarrow\mathcal K_\Gamma=0$ (all $n$). Proof: $J(g\lambda)=gJ(\lambda)$, Thm `thm:bv` Step 1.

`lem:weight`: $\langle a,b\rangle\neq0\Rightarrow\mathrm{wt}\,a+\mathrm{wt}\,b=1$, $\mathrm{wt}(\text{monomials of }\mathcal I)\le1$:
$\mathrm{wt}\,\mathcal O_n\le k-N=1-n$, $\mathrm{wt}\,Q_n\mathcal O\le\mathrm{wt}\,\mathcal O-n$; $\mathrm{wt}\ge0\Rightarrow\mathcal O_n=Q_n\mathcal I=0$ ($n\ge2$), all $(H,T)$.

## D. $\omega_2$ — `thm:omega2`, `cor:anomall`

$$
\omega_2=N_2\sum_\Theta\frac1{|\mathrm{Aut}\,\Theta|}\sum_\tau\operatorname{sgn}(\tau)\mathcal K_\Theta(\lambda_\tau;0)\mathfrak f_\Theta(x_\tau),\quad
\mathfrak f_\Theta=\sum f(t^\alpha,t^\beta,t^\gamma)f(R_1t_\alpha,R_2t_\beta,R_3t_\gamma),\quad R_k=\operatorname{ad}_{x_{v_{k,1}}}\cdots\operatorname{ad}_{x_{v_{k,\ell_k-1}}}
$$
$$
\sum_{a+b=n}Q_a\mathcal O_b=0;\quad \mathcal O_0=\mathcal O_1=0\Rightarrow Q_0\mathcal O_2=0;\quad
H=1:\partial_x\omega_2=0;\ H=2:\omega_2=0;\ H=3:\ \omega_2=-\tfrac{N_2}{1728}\Delta^2\sum_{\tau\in S_4}\operatorname{sgn}\tau\,\mathfrak f_{\Theta_{133}}(x_\tau)\ (=0,\ \mathfrak g\text{ reductive}).
$$
All loops: weight class $\Rightarrow\mathcal O_{\rm anom}=\mathcal O_0+\mathcal O_1$; $H=3$ cubic: $\omega_n=\Delta^n\mathsf T_n$, $\mathsf T_n(x_\tau)=\operatorname{sgn}(\tau)^{n+1}\mathsf T_n$, $\mathfrak g$ reductive $\Rightarrow\omega_{2k}=0$.

Conventions chosen (not fixed by the text): $N_2=-(-1)^{\binom H2}(2\pi i)^{-2H}$; slot order $=$ label order; $\operatorname{sgn}(\tau)$ for odd legs; $|\mathrm{Aut}\,\Theta_{\ell}|=2\prod(\text{mult})!$. They fix the overall factor of $\omega_2$ only; no vanishing statement uses them. $\mathcal O_n$ is the $\hbar^{(D-1)n}$-stripped coefficient.

Controls: $(2,0)$ LLC Thm b-00465 (`sources/LLC_main.tex` l. 2770, eq-antifield-loss) $=$ `lem:weight` with $\mathrm{wt}(b,\beta)=1$; $(1,0)$ 2d chiral gauge theory (holomorphic BF $+\beta\gamma/bc$, $\mathrm{wt}(B,\beta,b)=1$): $\mathcal O_{n\ge2}=0$, one-loop exactness; cubic $H=1$: $\Theta_{111}$ has no leg. $H=3$ record `explore/physics/anomalies/REPORT.md` §§1, 4, 5: $\mathcal K_\Gamma=c_\Gamma\Delta^n$, Sym/Alt, no class at $n\ge2$ for reductive $\mathfrak g$; $Q_2\mathcal O_1=-Q_0\mathcal O_3$ is the $n=3$ relation with $\mathcal O_2=0$.

## E. Checks

| script | content | result | peak RSS | wall |
|---|---|---|---|---|
| `check_enum.py` | trees on $2H$ vertices + 2 edges, own vertex-subset test, iso classes, pebble game; $H\le5$; counts $H\le40$ | candidates 1/42/720/9338/109710, classes 1/11/110/1067/10218, admissible $=\Theta$ list; pebble $=$ own on all classes; count identities 40/40; PASS | 168 MB | 55.6 s |
| `check_kernels.py` | S1–S7 above | all PASS | 141 MB | 5.2 s |
| `check_lemmas.py` | R1 14/14, R2 10/10, W 11/11 (+5 controls $C_{H+1}$: 2 typings), H1 3/3, H3 6/6, Alt$\,\mathfrak f_\Theta=0$ 10/10 ($\mathfrak{gl}_{2,3,4},\mathfrak{sl}_2,\mathfrak{so}_4$; one-loop control $\ne0$ 10/10), T 37/37 + 2/2 | PASS | 119 MB | 167.8 s |
| `build_text_E.log` | scratch build, `zsh build.sh` | 0 `!`, 0 overfull; 2 prose blocks in `s10_worked.tex` l. 127, 133 (pre-existing, same in unmodified build) | — | — |

Replay (from the repository root, `R=$PWD`):
```
PATH=/Users/libotao/MinerU/.venv/bin:$PATH PYTHONPATH=$HOME/Library/Python/3.13/lib/python/site-packages:$R/code \
  python3 subject/atlas/guard.py --rss 2000 --wall 1200 -- python3 subject/foundations/anomaly2/check_enum.py    > subject/foundations/anomaly2/check_enum.log
# same with check_kernels.py, check_lemmas.py
```

## F. Open

1. $N_2$ and the sign of $\mathfrak f_\Theta$ relative to $\omega_1$: chosen, not derived from Corollary `cor:anom`.
2. Insertion words $m\ne0$ (derivative interactions): not covered; `lem:rank` is stated at $m=0$.
3. CS-type $H\ge4$ and Lie superalgebras at $H=3$ (e.g. $\mathfrak g\otimes\Lambda[\theta_1,\theta_2]$): formula only; nonvanishing of every $\mathcal K_\Theta$ checked $H\le9$, not proved.
4. $n\ge3$: $\mathcal G_{H,0}(n)$ not classified; $K_4$-subdivisions (non-SP, $\zeta(3)$) block the closed-form route of `thm:theta`; hCS on $\mathbb C^5$ has $\mathbf Q^2\neq0$ at $\hbar^3$. Extended to all $n$: `lem:rank`, `lem:weight`, $H=3$ even $n$.
5. $Q_0\mathcal O_2=-Q_1\mathcal O_1$ not evaluated graph by graph here.

# Two-loop anomaly at $T=1$

Text: `s09_quantization.tex`, blocks after `calc:anom2`: `prop:G2T1`, `thm:thetaT1`, `thm:omega2T1`, `calc:anom2T1`.

## G. Graphs — `prop:G2T1`

$$
\mathcal G_{H,1}(2)=\mathcal G_{H+1,0}(2)=\{\Theta_{\ell_1\ell_2\ell_3}:\ 1\le\ell_1\le\ell_2\le\ell_3\le H+1,\ \textstyle\sum\ell_k=2H+3\},\qquad
|\mathcal G_{H,1}(2)|=p_{\le3}(H)=\lfloor (H+3)^2/12+1/2\rfloor .
$$

Proof: `eq:admissible` depends on $(H,T)$ only through $D$; `prop:G2` Steps 1–5 with $H\to D=H+1$ ($|V|=2D$, $|I|=2D+1$, $f(V(Z_{ij}))=D-\ell_k$, $\bar\ell_k=D-\ell_k$, $\sum\bar\ell_k=H$). Counts $H=0..12$: 1, 1, 2, 3, 4, 5, 7, 8, 10, 12, 14, 16, 19.

## H. Kernels — `thm:thetaT1` ($\kappa=0$)

Standard labelling of section B; $\bar\ell_k=H+1-\ell_k$:

$$
\mathcal K_\Theta(\lambda;0)=\frac{(-1)^{\binom H2+\ell_1\ell_2+1}}2\frac{\prod_k\Gamma(\bar\ell_k+\frac12)}{\Gamma(H+\frac32)\prod_k(\ell_k-1)!}\operatorname{Sp}(\boldsymbol\lambda_1;\boldsymbol\lambda_2|\boldsymbol\lambda_3)
=(-1)^{\binom H2+\ell_1\ell_2+1}\frac{2\pi(H+1)!}{(2H+2)!}\prod_k\frac{(2\bar\ell_k)!}{\bar\ell_k!(\ell_k-1)!}\operatorname{Sp}(\boldsymbol\lambda_1;\boldsymbol\lambda_2|\boldsymbol\lambda_3).
$$

Independent of $\lambda_w,\lambda_u$; multilinear in the $2H$ slot sources; $\in\pi\,\mathbb Q[\lambda]$ ($k(\Theta)=1$, `cor:lowloop`). The $\Gamma$-factor is the PLAN/`explore/twoloop-universal` candidate $(D_\theta/2)\prod_P\Gamma(H+\frac32-n_P)/(n_P-1)!/\Gamma(H+\frac32)$ with $D_\theta=\det[(\Lambda_A;0),(\Lambda_B;\Lambda_B),(0;\Lambda_C)]=\pm\operatorname{Sp}$ (Laplace expansion on the first $H$ rows).

| step | formula | check (`check_kernels_T1.log`) |
|---|---|---|
| 1 data | `thm:theta` Steps 1–3; $U^{-H}\prod\psi=\bigwedge dJ$ (`thm:bv` Step 1); $\iota_E\wedge dt=\epsilon_\Theta J_+d\gamma\,ds$, $\epsilon_\Theta=(-1)^{\ell_2-1}$ | U2 orientation 22/22 |
| 2 Euler form | $C=(\epsilon_\Theta c_1,c_2)$, $\operatorname{Pf}A=A_{12}=\epsilon_\Theta\iota_E(dT_1dT_2dT_3)/(2U)$, $U=R^2/(\gamma_1\gamma_2\gamma_3)$, $\rho_2=\epsilon_\Theta\,d\gamma_1d\gamma_2/(2\sqrt{\gamma_1\gamma_2\gamma_3})$ | U1 11/11, U2 $U$ 22/22 |
| 3 Jacobian | only $ds$-components of $dI_q$ survive; $F=\det[(\hat\gamma-\pi\hat e_k)\otimes\lambda_{v_{k,j}}]=c\,\gamma^{\bar\ell}\pi^H$, $c=(-1)^{\ell_1+\ell_2+(\ell_2-1)\bar\ell_1}\operatorname{Sp}$ | U3 33/33 |
| 1–3 density | $U^{-H}(\operatorname{Pf}A\wedge\prod\psi)(\partial_{\gamma_1},\partial_{\gamma_2},\partial_s)=\epsilon_\Theta(-1)^{(\ell_2-1)H+\binom H2}RF/(2\gamma_1\gamma_2\gamma_3)$ (rational form of $\Omega_\Theta$, $U^{1/2}=R(\gamma_1\gamma_2\gamma_3)^{-1/2}$) | U2 22/22 |
| 4 integral | $\operatorname{vol}\triangle_m=1/m!$; Dirichlet with exponents $\bar\ell_k-\frac12$; $\Gamma(\frac12+\mathbb Z_{\ge0})\subset\mathbb Q\sqrt\pi$ (`thm:sp` Step 4); sign sum $\equiv\binom H2+\ell_1\ell_2+1$ | U4 11/11 (mpmath, 20 digits) |
| value | closed form $=$ `evaluate(edges,H,1,lam)`, value label `pi^1` | U5 33/33 general, 33/33 anomaly, $H\le4$ |
| controls | `calc:controls` (s04) $\Theta_{1DD}$ at $(0,1)$–$(5,1)$: htk exact value and position-space value ($K_{\rm pos}=\varsigma K$, sign field) | U6a 6/6 |
| | Paper II (2,1): $K_{133}=-\frac\pi{20}[p_0p_1][p_2p_3]$, $K_{223}=\frac\pi{30}[p_0p_1][p_2p_3]$ (Plücker), $K/|\mathrm{Aut}|=\frac\pi{240}(-3,2)$ = eq:o2 weights | U6b 6/6, 1/1 |
| | `explore/circuit-general/ht-d2` §3.3 (1,1): $K_{\rm tadpole(3,0)}=\frac\pi3l^2$ $=\mathcal K_{\Theta_{122}}$ at $\lambda_{v_{2,1}}=-\lambda_{v_{3,1}}=l$ | U6c 3/3 |

The proof is a direct chart computation (as at $T=0$); its only integral is the Dirichlet/Beta reduction of `thm:sp` Steps 1–2 at half-integer exponents, no averaging step: at $T=1$ the Jacobian does not depend on $s$.

## I. $\omega_2$ — `thm:omega2T1`

$$
\omega_2=N^{(1)}_2\sum_{\Theta\in\mathcal G_{H,1}(2)}\frac1{|\mathrm{Aut}\,\Theta|}\sum_\tau\operatorname{sgn}(\tau)\mathcal K_\Theta(\lambda_\tau;0)\mathfrak f_\Theta(x_\tau)\quad(2H\text{ legs}).
$$

- $\mathcal O_0=0\Rightarrow Q_0\mathcal O_2=0$ (`cor:bv` gives `eq:linf` at $T=1$; $Q_1=0$).
- Vanishing: weight class (`lem:weight`; e.g. 5d $\mathcal N=2$ minimal twist, Paper II Prop twist-BF); cubic CS-type: $H=0$ no leg ($\partial_x\omega_2=0$); $H=1$, $\mathfrak g$ Lie algebra: $\omega_2=0$ ($\mathcal K_{\Theta_{122}}=-\frac\pi3\lambda_{v_{2,1}}\lambda_{v_{3,1}}$ and $\mathfrak f_{\Theta_{122}}$ both symmetric).
- First nonzero class: $(2,1)$, 5d CS: $\omega_2=\frac{\pi N^{(1)}_2}{240}\sum_\tau\operatorname{sgn}\tau[\lambda_{\tau1}\lambda_{\tau2}][\lambda_{\tau3}\lambda_{\tau4}](2\mathfrak f_{223}-3\mathfrak f_{133})(x_\tau)=-\frac{N^{(1)}_2}\nu o_2$, since $\mathfrak f_\Theta=-W_\Theta$ (Paper II colour tensors, checked $\mathfrak{sl}_{2,3,4}$; universal sign by the same network) and Paper II's $\operatorname{alt}=\sum\operatorname{sgn}$ without $1/r!$. Paper II Thm bare-anomaly: $[o_2]\ne0$ for simple $\mathfrak g\not\cong\mathfrak{sl}_2$; $\mathfrak{sl}_2$: exact.

Conventions chosen (not fixed by the text): $\kappa=0$ ($\mathcal K_\Gamma$ of `eq:kernel` is built from $\Omega^0_\Gamma$; `thm:bv`, `lem:V`, `thm:Qall` are at $\kappa=0$; $P$ has $t$-weight $1$, so $\kappa$-terms are not scale invariant); $N^{(1)}_2\ne0$ unspecified (overall factor only; matches Paper II for $N^{(1)}_2=-\nu$); slot order, $\operatorname{sgn}(\tau)$, $|\mathrm{Aut}|$ as at $T=0$.

## J. Checks ($T=1$)

| script | content | result | peak RSS | wall |
|---|---|---|---|---|
| `check_enum_T1.py` | trees on $2D$ vertices + 2 edges, own vertex-subset test at $D=H+1$, iso classes, pebble game at $D$; $H\le4$; counts $H\le40$ | classes 1/11/110/1067/10218, admissible $=$ `prop:G2T1` list; pebble $=$ own on all classes; count 41/41; PASS | 182 MB | 53.4 s |
| `check_kernels_T1.py` | U1–U6 above | PASS | 119 MB | 8.4 s |
| `check_omega2_T1.py` | O1 $H=1$: $\omega_2=0$ 10/10 ($\mathfrak{gl}_{2,3},\mathfrak{sl}_{2,3},\mathfrak{so}_4$; unsigned control $\ne0$ 10/10); O2 $\mathfrak f_\Theta=-W_\Theta$ ($\mathfrak{sl}_{2,3,4}$) 3/3; O3 $H=2$ definition $=$ boxed formula 3/3, $\omega_2\ne0$ 3/3 | PASS | 98 MB | 153.5 s |
| `build_text_F.log` | scratch build of the current text with the $T=1$ blocks | 0 `!`, 0 overfull, `prose check passed`, 58 pages | — | — |

Replay: as in section E with `check_enum_T1.py`, `check_kernels_T1.py`, `check_omega2_T1.py` (logs `*_T1.log`).

## K. Open ($T=1$)

1. $N^{(1)}_2$ (and its relation to $N_2$, $\omega_1$) not derived from the text.
2. $\kappa\ne0$ / topological derivatives on legs, insertion words $m\ne0$: not covered.
3. $H\ge3$ cubic CS-type: formula only; no vanishing or nonvanishing statement. Non-cubic theories at $H\le1$ outside the weight class: not decided.
4. $[\omega_2]\ne0$ at $H=2$ is imported (Paper II); here only $\omega_2\propto o_2$ and $\omega_2\ne0$ as a cochain are checked.
5. $n=4$ (first even order beyond two loops at $T=1$): $\mathcal G_{H,1}(4)$ not classified; non-SP graphs ($K_4$ subdivisions and beyond) appear.
