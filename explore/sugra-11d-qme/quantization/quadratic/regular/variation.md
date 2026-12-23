# First Hamiltonian variation on the rotation family

At unit cubic coupling use the [polarized curvature vertex](../../../curvature-coupling/README.md#closing-the-vertex-under-the-cubic-differential) $J$ and its Hamiltonian action $V_J$ with the [action on the left](../../../curvature-coupling/third-order/README.md#signs-and-dependence-on-the-second-order-primitive), $\sigma=1$. On the [rotation family](rotation.md) take
$$
 \gamma=-R\,dz+L\,dy,\qquad R=q+H(z,y),\qquad
 F=d_{\rm sp}\gamma .
$$
Write $\Delta_x$ for the Laplacian in the three coordinates of $q$, using its given Hessian. The part of the variation of the potential linear in the odd field $X$ is
$$
           (V_J\gamma)_{\text{linear in }X}
       =H_{yyy}\big((\Delta_x X^y)\,dz-(\Delta_x X^z)\,dy\big).
                                                               \tag{1}
$$
For scalar arguments $U,V$ in the displayed order, use the contraction of the two transverse Hessians induced by that same metric, and set
$$
\begin{aligned}
 B(U,V)={}&H_{yy}\big((\Delta_x U)(\Delta_x V)
              -\langle\operatorname{Hess}_x U,\operatorname{Hess}_x V\rangle\big)\\
   &+(\Delta_x U)V_{yy}+U_{yy}\Delta_x V
               -2\langle \nabla_x U_y,\nabla_x V_y\rangle .
\end{aligned}
$$
For $i=y,z$ and divergence-free $X$ the vector variation obeys
$$
 (V_J X^i)_{\text{constant in }X}=0,\qquad
 (V_J X^i)_{\text{quadratic in }X}=-B(X^a,\partial_a X^i).       \tag{2}
$$
Here the contracted slot runs over the full spatial tangent space. In the second argument the derivative acts on $X^i$ alone, at fixed spatial coordinates, before any substitution of the rotation lift. These are Euler derivatives in the ambient complex. The connection and slice changes still have to be applied for a transferred differential.

## Polarization

In either Euler variation eliminate the momentum of the varied slot. In the three-potential symbol take the same four remaining momenta in both determinants. This does not change their product by momentum conservation. Each unvaried potential acquires at least two derivatives. The $L\,dy$ term is therefore absent, including at nonzero rotation curvature. In the five-potential symbol the same argument applies. After varying one potential, at least two of the last three potential covectors in the last determinant are multiples of $dz$. The symbol is zero. Its vector value at zero vectors thus vanishes in **every** component.

For (1) place the varied vector first, with polarization $w$ and the other vector of momentum $p$ and polarization $u$. The three choices of the marked potential and division by $3!$ give $1/2$. On an unmarked slot the second derivative of $R$ is either the three-dimensional metric or a Hessian on $y,z$. On the marked slot there are three derivatives. The marked momentum in the two determinants must supply $dy$ since $dz$ is already present. The field strength in the vector pairing therefore supplies $H_{yyy}(dz\wedge dy)(w,u)$. Both unmarked Hessians must be transverse. Their contraction in the two determinants gives $2\,p_x\cdot p_x$, where $p_x$ denotes restriction to the three transverse directions with the inverse Hessian pairing. This proves (1), with the sign fixed by putting the odd variation first.

For (2) take ordered vector waves $(p,u),(q',v)$ and pair the output with $c=dy$ or $dz$. For the remaining potentials use rank-one derivatives of $R$ along covectors $r,t$. Their varied momentum is $m=-p-q'-r-t$. Write $D_c=\det(p,q',r,t,c)$. After polarizing the two odd vectors, the potential symmetry factor is $1/2!$. The three marked choices give, after summing over the two unvaried potentials,
$$
 \tfrac12 D_{dz}^2 (m\wedge c)(u,v)
        -D_{dz}D_c(dz\wedge t)(u,v).
$$
The second term uses the choice of $t$ for the marked background, counting the other choice by symmetry. The minus sign comes from the unmarked $-dz$. The part differentiating one background three times vanishes. In fact $t$ on that third derivative lies in the span of $dy,dz$, so
$$
           D_{dz}(t\wedge c)+D_c(dz\wedge t)=0 .
$$
This cancels the two background contributions to $m$ against the second term. Polarization in $t$ covers every binary third derivative.

For the remaining two Hessians, contraction of $D_{dz}^2/2$ gives
$$
 H_{yy}\big((p_x\cdot p_x)(q'_x\cdot q'_x)-(p_x\cdot q'_x)^2\big)
 +(p_x\cdot p_x)(q'_y)^2+p_y^2(q'_x\cdot q'_x)
           -2p_y q'_y(p_x\cdot q'_x).
$$
This is the symbol of $B$. Multiply by $(-(p+q')\wedge c)(u,v)$. Using $p(u)=q'(v)=0$ gives $-q'(u)c(v)+p(v)c(u)$, the ordered polarization of (2).

The [exact symbolic replay](variation.py) uses the original [five-field routine](../../../curvature-coupling/completion.py) before imposing transversality. It separates second and third derivatives by parity, with independent directions $dy+b\,dz$ and $dy+d\,dz$ whose powers span the required binary tensors. Run `python3 -IB variation.py | cmp - variation.log` for the [expanded polynomial tests](variation.log).
