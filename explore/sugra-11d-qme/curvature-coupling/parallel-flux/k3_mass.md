# Matching the K3 vector and scalar masses

Use the [integral flux](k3_levels.md) $G=T_{\mathrm{M2}}G_4/(2\pi)$ of charge $q=\int G^2/2=24$ with no space-filling branes. Use the unrescaled external product metric, to leading order at large internal radii with fixed periods. The two-derivative Maxwell and Einstein terms and the quantized flux energy give
$$
 \boxed{M_{\rm vector}^2=M_{\rm scalar}^2
       =\frac{24(2\pi\ell_p)^6}{V_1V_2}=4f_2^2}
$$
for the four massive vectors and the 76 lifted metric modes. The remaining forty vectors and forty metric modes have zero mass at this order. This counts the harmonic fields only. The [mixed-flux calculation](rank_three.md) adds an anti-self-dual pair. The Euler term supplies the tadpole subtraction. The [higher local flux terms](k3.md) use more powers of the inverse radii.

## A factor in the gauge equation

Take [Braun, Hebecker, Lüdeling and Valandro v2, (2.1), (2.4), (2.20)](https://arxiv.org/pdf/0811.2416v2#page=11). Their $\ell_M=2\pi\ell_p$ follows by comparing the Einstein terms. In their units $\ell_M=1$, write $\eta_I,\widetilde\eta_\Sigma$ for integral two-form bases, $C_1^I,\widetilde C_1^\Sigma$ for the coefficients of $C_3$, $\widetilde\nu$ for the second volume, $g_{IJ}=\int_{S_1}\eta_I\wedge *\eta_J$ and $G_{I\Sigma}=\int\eta_I\wedge\widetilde\eta_\Sigma\wedge G$. The labels $I,J,\Sigma$ run from 1 to 22 on their respective factors.

Vary the eleven-dimensional action first. With internal background $G$ and fluctuation $\delta F_4$, the term of first degree in the Maxwell equation is
$$
 d*_{11}\delta F_4+\tfrac12(G\wedge\delta F_4+\delta F_4\wedge G)
 =d*_{11}\delta F_4+G\wedge\delta F_4 .
$$
Wedge with $\eta_I$ and integrate over the product. The two equations are
$$
 \widetilde\nu\,g_{IJ}\,d*_3 d C_1^J+G_{I\Sigma}d\widetilde C_1^\Sigma=0,\qquad
 \nu\,\widetilde g_{\Sigma\Lambda}\,d*_3 d\widetilde C_1^\Lambda+G_{I\Sigma}d C_1^I=0 .
$$
Here $\nu,\widetilde g_{\Sigma\Lambda}$ are the first volume and second Hodge metric, respectively. Thus the coefficient $2/3$ in [their (2.24)–(2.26)](https://arxiv.org/pdf/0811.2416v2#page=12) becomes $1$ with the same kinetic term and flux.

In (2.23) the locally defined $C_3^{\rm flux}$ has only internal legs, so its local product with two fluctuating curvatures vanishes. A globally defined potential of this type cannot represent the given class. The discrepancy can be computed without any choice of patches. On a filling with normalized curvature fluctuation $\delta F_4$ the quadratic term is
$$
 -\frac{2\pi}6\int(G+\delta F_4)^3\bigg|_{\rm quadratic}
 =-\pi\int G\wedge\delta F_4\wedge\delta F_4 .
$$
This counts all three positions of the flux. Keeping only the two positions in the differentiated slots gives $2/3$ of this term.

As a check take $Q_1=6I_2,Q_2=4I_2,N=I_2$ in the [integral pairing calculation](k3_levels.md#integral-normalization). Choose integral forms $\eta,\widetilde\eta$ pairing to $(1,0)$ on the two period bases. For the difference of fillings take $S^2\times S^2$, with unit integral generators $u,v$ on the two spheres. The mixed difference of the cubic phase divided by $-2\pi$ is
$$
 \frac16\int(G+u\eta+v\widetilde\eta)^3
 =\int G\wedge\eta\wedge\widetilde\eta=1 .
$$
The tangent Pontryagin classes of the filling vanish, and a term linear in the curvature fluctuation cannot change this mixed difference. The exponential is single-valued. A factor $2/3$ would give $\exp(-4\pi\mathrm i/3)$ for this difference. In physical units the [integral levels and Maxwell metric](k3_levels.md#local-comparison) give $M^2=q(2\pi\ell_p)^6/(V_1V_2)$. A factor $2/3$ would multiply the squared mass by $4/9$.

## Metric calculation

Use the positive three-planes of [§2.1](https://arxiv.org/pdf/0811.2416v2#page=6). With the [parallel triples](k3.md) normalized to intersection norm one by division by $\sqrt{2V_i}$, the flux has two orthogonal products, each with coefficient $\sqrt q$, in directions 2 and 3. The Kähler directions are 1. The harmonic four-form norm minus its intersection norm measures the anti-self-dual part. Per unit Einstein coefficient $V_1V_2/(2\kappa_{11}^2)$ the flux potential with the integrated curvature subtraction is
$$
 \frac{(2\pi\ell_p)^6}{2V_1V_2}
 \int (G\wedge *_8G-G\wedge G).
$$
Indeed $2\kappa_{11}^2 T_{\mathrm{M2}}=(2\pi\ell_p)^6$. The subtraction follows from the [24 units of integrated pure curvature](k3.md#clifford-eigenvalues-and-tensor-calculation). This leading zero-mode potential is evaluated on Ricci-flat metrics and the harmonic representative in the fixed class. Solving for the exact part minimizes the flux norm in that class. A first-order warp or metric change pairs with the zeroth-order Ricci-flat equations and cannot change this order of the moduli potential.

At fixed volume rotate one positive direction into one of the nineteen negative directions by a hyperbolic angle $z$. On the chosen two-plane the positive line becomes $(\cosh z,\sinh z)$ in the intersection metric $\operatorname{diag}(1,-1)$. The old positive vector now has Hodge norm squared $\cosh^2 z+\sinh^2 z$. For either direction carrying flux the potential increment is exactly
$$
 \frac{q(2\pi\ell_p)^6}{V_1V_2}\sinh^2 z .
$$

For the kinetic term take a negative harmonic form $B$ with $\int B\wedge *B=2V_i$ on the active factor. View the forms as skew endomorphisms via the given metric. The metric variation at $z=0$ with one index raised is $h=-J_jB$, with $j$ the chosen positive direction. This product is symmetric trace-free since the self-dual and anti-self-dual matrices commute and are orthogonal. It has zero divergence by $\nabla J_j=0$, $dB=0$ and pointwise orthogonality. The quaternion relations of the parallel triple give
$$
 hJ_k+J_k h=2\delta_{jk}B,\qquad (\delta *)J_k=2\delta_{jk}B,\qquad
 \frac1{4V_i}\int\operatorname{tr}(h^2)\,\mathrm{vol}_i=1 .
$$
The middle identity follows from $\delta *=-*\,h$ with $h$ acting on both covariant slots. This is exactly the tangent to the positive plane at unit speed since differentiating $*J_j=J_j$ gives twice the negative component. The fixed-volume transverse trace-free kinetic term from the Einstein action is $-\int\operatorname{tr}(h^2)\mathrm{vol}_i\,|\partial z|^2/(4V_i)$. Equivalently the mixed Christoffel symbol is $h^a{}_b\partial_\mu z/2$ in internal tangent slots $a,b$ and an external frame direction $\mu$, and its trace vanishes.

Thus the kinetic term is $-|\partial z|^2$ and $\frac12\partial_z^2 V$ gives the squared mass displayed above. Distinct negative forms and distinct positive directions are orthogonal. The two factors give orthogonal variations of $*_8G$, of types $(-,+)$ and $(+,-)$ for the two Hodge stars. The resulting rank is $2\cdot2\cdot19=76$. The two directions of volume variation and the $2\cdot19$ variations of the positive Kähler lines give $116-76=40$ zero modes.

[Frame, Hessian, absolute units and filling test](k3_mass.py) · [exact output](k3_mass.log)

~~~sh
python3 -IB k3_mass.py | cmp - k3_mass.log
~~~
