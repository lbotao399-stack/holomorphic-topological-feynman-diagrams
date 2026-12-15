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
