# Linear Green–Schwarz coupling in the free M5 complex

Use the [free-field currents and flat Poisson convention](M5_HEAT.md). The following Poisson calculation checks both relative signs in the central term.

For a one-form $\beta$ and a half-density doublet $\psi$, the linear functionals $h_\beta=\int\beta\wedge B$ and $h_\psi=\int\epsilon(\phi,\psi)$ satisfy

$$
\{h_\beta,h_{\beta'}\}=\int\beta\wedge\partial\beta',
\qquad
\{h_\psi,h_{\psi'}\}=-\int\epsilon(\psi,\psi').
$$

The second identity uses $(\epsilon\psi)^{\mathsf T}\epsilon^{-1}(\epsilon\psi')=-\epsilon(\psi,\psi')$. At $\partial B=0$, exact one-forms give zero. Identify $h_\beta$ by $\partial\beta$. The induced odd action on $(\psi,\partial\beta)$ is $-R_O$. In fact $\{J_O,h_\beta\}$ has coefficient $-u\ell(\partial\beta)$ under the volume identification, and $\{J_O,h_\psi\}$ has one-form $\epsilon(u,\psi)\ell$. The even action is the Lie derivative and the doublet action.

For two waves of momenta $p,q$, write $r=(q-p)/2$. Use $x,y$ for vector coefficients, $A,A'$ for matrix coefficients, and $\ell\otimes u,m\otimes v$ for odd coefficients. The graded-skew linear coupling $L_2$ has nonzero coefficients

$$
\begin{aligned}
\beta_{XX}&=-p(x)q(y)r, &
\beta_{AA}&=2\operatorname{tr}(AA')r,\\
\beta_{OO}&=\epsilon(u,v)\left[\ell\det(p,q,m)+m\det(p,q,\ell)+r\det(p-q,\ell,m)\right],\\
\psi_{XO}&=p(x)\det(p,q,m)v, &
\psi_{AO}&=2\det(p,q,m)Av.
\end{aligned}
$$

Here $L_2(X,\theta O)=\theta h_{\psi_{XO}}$ and $L_2(\theta O,\eta O')=-\theta\eta h_{\beta_{OO}}$ for independent odd scalars on the left. The opposite sign for every evenized value gives the same square.

The three-input CE differential on $\partial B=0$ is zero. The [replay](m5_gs.py) uses the signed action above, takes $\partial\beta$ at output momentum $p+q$, and checks all $4\cdot3^3+3\cdot3^2\cdot6+2\cdot3\cdot6^2+6^3=702$ basis triples at independent momenta $e^1,e^2,e^3$. Linear covariance and polynomiality extend the identity to every momentum triple. Here the three momenta are unrestricted since the matter leg carries their negative sum.

Off shell, set $L_3=-h(sL_2+\{J_1,L_2\})$ with the jet homotopy of [the classical coupling](M5_HEAT.md). This is linear in the central $W$. The remaining linear defect $sL_3+\{J_2,L_2\}$ is $\delta$-closed and linear in $W$, hence zero. Brackets with $L_3$ vanish. The degree-four scalar term is exactly $\{L_2,L_2\}/2$. No linear vertex can lie in a connected loop, since it consumes a vertex while supplying at most one contractible matter leg.

For the three pair partitions $(01|23),(02|13),(03|12)$, let $\chi$ be the ordinary permutation sign times the Koszul sign of the ordered labels. Moving the second odd cochain past the first pair contributes $(-1)^{|w_i|+|w_j|}$. For two mixed pairs this cancels the minus of the bare doublet bracket. The resulting scalar is

$$
\sum_{\substack{ij|kl\in\{01|23,02|13,03|12\}\\\mathrm{pair\ partitions}}}
\chi(ijkl)\left[
\det(\beta_{ij},p_k+p_l,\beta_{kl})+
\epsilon(\psi_{ij},\psi_{kl})
\right].
$$

On even inputs let $c_1$ denote the trace of the vector-field Jacobian, $n=c_1^2/4-\operatorname{tr}(A^2)/2$ and $n_{ij}=p_i(x_i)p_j(x_j)/4-\operatorname{tr}(A_iA_j)/2$ its bilinear form. Thus $\beta_{ij}=-4n_{ij}p_j$ modulo the exact direction $p_i+p_j$. With $\Delta=\det(p_0,p_1,p_2)$ and unnormalized polarization given by the coefficient of the product of the four independent input variables, balance gives

$$
\frac12\{L_2,L_2\}\big|_{\mathrm{even}}
=-16\Delta(n_{01}n_{23}+n_{02}n_{13}+n_{03}n_{12})
=-2\Delta\operatorname{pol}(n^2).
$$

For $A_i=\operatorname{diag}(1,-1)$ every $n_{ij}=-1$, giving $-48\Delta$. As a sign control use three such matrix inputs and odd inputs $e^1\otimes(1,0)$ and $e^2\otimes(0,1)$ with momenta $(e^1,e^2,e^3,e^1,-2e^1-e^2-e^3)$. The CE differential of the scalar is zero. Reversing the displayed doublet sign gives $16$.

This is the local algebraic coupling in the free-field normalization. The [local transfer](M5_TRANSFER.md) identifies the physical field and coupling for the abelian source in the primitive polarization. A full nonlinear untwisted transfer is separate. No heat factor multiplies the classical Poisson square.

Run `python3 -B m5_gs.py` with [m5_heat.py](m5_heat.py) in the same directory. [Observed output](m5_gs.log). The script uses the Python standard library. SHA-256 `bcadcd0430e65773db352de322f1898278fc978cd83825fce9a0fff775e1356d`.

Signed, Codex M5 heat reviewer, independent AI calculation, 2026-12-20.
