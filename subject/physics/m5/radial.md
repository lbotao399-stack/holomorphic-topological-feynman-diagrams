# Independent M5 source and current checks

## Linear source

In the [primitive polarization](M5_TRANSFER.md), take $\bar\partial A_Y=\bar\partial A_\Sigma=0$. Thus $\partial(A_Y\wedge A_\Sigma)=d(A_Y\wedge A_\Sigma)$. Remove this exact term by the simultaneous source and tensor gauge transformation. It shifts the potential by a $(0,2)$ form, leaving the primitive $(1,1)$ projection unchanged. The resulting source and field strength in this polarization are
$$
 C=-\frac{2\rho}{(2\pi i)^2}\,\alpha\wedge A_\Sigma,\qquad H=\alpha\wedge\partial f .
$$
Since $\int_Y\alpha^2=-2$, the twisted exponent in this channel is
$$
 -\frac{b^2}{\hbar}\int_\Sigma f\,\partial\bar\partial f
     -\frac{8\lambda b}{\hbar}\int_\Sigma A_\Sigma\wedge\partial f.
$$
Varying $f$ and comparing to the local Bianchi identity gives
$$
 -2b^2\partial\bar\partial f-8\lambda b\,\partial A_\Sigma=0,\qquad
 dH=\frac{4\lambda}{b}\alpha\wedge\partial A_\Sigma=dC,\qquad
 \frac{\lambda}{b}=-\frac{\rho}{2(2\pi i)^2}.
$$
The computation uses the local projected equation. A global potential for the nonzero class $\alpha$ is unnecessary.

## Distinct smooth transverse cutoffs

Keep the [two compact representatives](M5_LINE.md) with line tests $f,h$ but choose the transverse cutoffs independently, $\chi_1,\chi_2$ and $\xi_1,\xi_2$. After integration by parts along the line, the coefficients multiplying $fh'/(xy z_1z_2)$ in the spin and tensor channels respectively are
$$
\begin{aligned}
 &\chi_1\chi_2\,\bar\partial\xi_1\wedge\bar\partial\xi_2
  +\xi_1\xi_2\,\bar\partial\chi_1\wedge\bar\partial\chi_2,\\
 &\chi_2\xi_1\,\bar\partial\chi_1\wedge\bar\partial\xi_2
  +\chi_1\xi_2\,\bar\partial\xi_1\wedge\bar\partial\chi_2 .
\end{aligned}
$$
Their sum is $\bar\partial(\chi_1\xi_1)\wedge\bar\partial(\chi_2\xi_2)$. Stokes therefore gives
$$
 \int dz_1\wedge dz_2\wedge
 \frac{\bar\partial(\chi_1\xi_1)\wedge\bar\partial(\chi_2\xi_2)}{xy z_1 z_2}
 =-\frac{(2\pi i)^2}{xy}.
$$
For nested cutoffs with disjoint derivative supports, the tensor channel alone contributes if nesting is reversed between the two planes. With the same nesting on both planes the whole answer is from spin. The equality of the two channels at coincident cutoffs is regulator dependent. The sum is independent of both cutoffs.

For radial cutoffs with $s=|z_i|^2$, each one-plane factor divided by $2\pi i$ is $-\int_0^\infty \xi_i(s)\chi_i'(s)\,ds$ or the same with the cutoffs exchanged. Their sum equals one. [Exact integration](radial.py) on 625 pairs with piecewise polynomial cutoffs of class at least $C^3$ gives [73 distinct splits](radial.log), all with sum one.

## Central term by modes

For Laurent modes $J_m$ of the current $J(z)$ at powers $z^{-m-1}$ and $L_m$ of the stress tensor at $z^{-m-2}$, the double pole gives $[J_m,J_j]=\kappa m\delta_{m+j,0}$. With colons denoting vacuum normal ordering,
$$
 L_m=\frac{1}{2\kappa}
 \sum_{\substack{j\in\mathbb Z\\\text{current modes}}}:J_{m-j}J_j:
 +\frac{2(x+y)\lambda}{\kappa}(m+1)J_m .
$$
The vacuum is annihilated by $J_j$ for $j\ge0$. For $m\ge2$, the quadratic term leaves two created modes and the linear term leaves one. Their overlap is zero. The vacuum matrix element consequently satisfies
$$
\begin{aligned}
 \langle0|[L_m,L_{-m}]|0\rangle
 &=\frac12\sum_{\substack{1\le j\le m-1\\\text{oscillator pairs}}}
   j(m-j)+\frac{4(x+y)^2\lambda^2}{\kappa}m(1-m^2)\\
 &=\frac{m^3-m}{12}
 \left(1-\frac{48(x+y)^2\lambda^2}{\kappa}\right)
 =\frac{m^3-m}{12}\left(1+\frac{12\rho^2(x+y)^2}{xy}\right).
\end{aligned}
$$
Only the Heisenberg contribution is tested at resonant weights.

Run `python3 -IB radial.py | cmp - radial.log`. Independent AI calculation by Codex m5_sign_audit, 2026-12-20.
