# A wall check of the source normalization

Use a common complex orientation at the two ends. Let $a=\operatorname{Tr}_{\rm ad}(X^2)/60$ for one $E_8$, with fourth and sixth adjoint traces $36a^2,30a^3$. For the traceless holomorphic tangent curvature $R$ put $t=\operatorname{tr}R^2$, $u=\operatorname{tr}R^4$ and $v=\operatorname{tr}R^6$. The fourth elementary symmetric polynomial before characteristic-form factors is $c_4=(t^2-2u)/8$. Put $L=a-t/2$.

Add the open wheel for dimension 248 to half the closed wheel, before the common heat factor. The $v$ coefficient is $-248/504+31/63=0$. The remaining polynomial is
$$
 15a^3-\frac{45}2a^2t+\frac{15}4au+\frac{75}8at^2
 -\frac{15}8tu-\frac{15}{16}t^3
 =15(L^3-Lc_4).
$$
Consequently the unpolarized wall anomaly in the source master equation is
$$
 -\frac{15\hbar}{6!(2\pi i)^5}(L^3-Lc_4)
 =\frac{i\hbar}{48(2\pi)^5}(L^3-Lc_4).
$$
The factor $6!$ converts the labelled wheel to the diagonal characteristic polynomial. The cubic coefficient $g/6$ multiplies the action, while $g/2$ multiplies its Euler derivative.

## Physical descent

In [Bilal and Metzger, (2.17), (6.5)–(6.7)](https://arxiv.org/pdf/hep-th/0307152) the even traces of the real tangent curvature are twice the holomorphic traces. In their normalization,
$$
 I_4=\frac{2a-t}{(4\pi)^2}=\frac{L}{2(2\pi)^2},\qquad
 X_8=\frac{2u/8-(2t)^2/32}{24(2\pi)^3}
     =-\frac{c_4}{24(2\pi)^3}.
$$
Their $X_8$ is $2\pi$ times the Pontryagin-normalized form in the compact charge equation. Their full polynomial on one plane is
$$
 I_4 X_8+\frac\pi3 I_4^3=\frac{L^3-Lc_4}{48(2\pi)^5}.
$$
Multiplication by $i\hbar$ agrees with the heat expression, including its sign.

Write $\kappa^2$ for the downstairs coupling. Choose both dimensionless topological coefficients of Bilal and Metzger to be $+1$. By (6.2), (6.10), (6.12) their upstairs coupling and magnetic jump satisfy
$$
 \kappa_U^2=2\kappa^2,\qquad
 \zeta=2^{2/3}(4\pi\kappa_U^2)^{1/3}=2(4\pi\kappa^2)^{1/3}.
$$
For the odd tangential flux, integrating $dG=-\zeta\sum_A\delta_A I_{4,A}$ across the lower endpoint yields $2G(0^+)=-\zeta I_{4,0}$ and across the upper endpoint gives $-2G(1^-)=-\zeta I_{4,1}$. With the outward signs $s_0=-1$, $s_1=+1$, the downstairs boundary value is therefore $G|_A=s_A(4\pi\kappa^2)^{1/3} I_{4,A}$. This sign compensates the opposite boundary orientations in both odd inflow terms. The upstairs functional requires the prescription in (6.19)–(6.24). In (6.21) the three terms cancel the regularized factor $1/3$ in the product of a delta function and two steps. No additional factor of three is to be applied to the downstairs result.

## Comparison with the two source vertices

Assume a common component conversion $C=b\gamma$ and the oscillatory calibration of the source action. Writing $\beta$ for the physical higher-derivative parameter, these give
$$
 \rho_A=\frac{s_A(4\pi\kappa^2)^{1/3}}{8\pi^2 b},\qquad
 g=-\frac{i\hbar b^3}{2\kappa^2},\qquad
 \lambda=\frac{i\hbar b\beta}{48\kappa^2},\qquad
 \beta(4\pi\kappa^2)^{1/3}=\frac{\kappa^2}{4\pi^3}.
$$
Here $\rho_A$ is the coefficient of $L$ in the assumed boundary value of $\partial\gamma$. The last relation uses $\beta^3=\kappa^4/(256\pi^{10})$ and its positive real root. Thus
$$
 s_A\frac{g\rho_A^3}{6}=-\frac{i\hbar}{48(2\pi)^5},\qquad
 s_A\lambda\rho_A=+\frac{i\hbar}{48(2\pi)^5}.
$$
These are exactly the two coefficients required to cancel the wheel. Conversely eliminating $\rho_A$ from these equations gives
$$
 \frac{\lambda^3}{g\hbar^2}
 =-\frac1{6\cdot48^2(2\pi i)^{10}}
 =\frac1{14\,155\,776\,\pi^{10}} .
$$
With the same bosonic terms in a real exponential the ratio changes sign. The free RSW wall has zero tangential potential. The equations above test a prescribed nonzero flux graph with the usual descent. They do not construct an interacting wall theory.

[Bulk component calibration](../curvature-coupling/walker/calibration.md) · [Full signed replay](physical.py) · [Output](physical.log). The endpoint heat argument and physical comparison were checked independently by a second Codex agent.
