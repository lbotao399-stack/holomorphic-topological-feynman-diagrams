# Propagation of the two wall currents

Use the strict divergence-free fields of [the eleven-dimensional action](../curvature-coupling/README.md#closing-the-vertex-under-the-cubic-differential) on $0\le t\le1$. Write $\partial$ for the holomorphic exterior derivative, $X$ for the odd vector, $Y$ for the even tangential one-form potential modulo gradients, and $F=\partial Y$. The relative harmonic component of $\gamma$ is $dt\, C$ with $C=\widetilde\gamma$ in [Raghavendran–Saberi–Williams (81)–(86)](https://arxiv.org/pdf/2111.03049#page=39). Its field strength $b=\partial C$ is the odd two-form dual to the type I trivector. Keep coefficient parity separate from the holomorphic exterior algebra. Put the real differential on the left. Use the fixed fivefold volume $\Omega$ to identify four-forms with vectors, $\iota_{\alpha^\sharp}\Omega=\alpha$.

## Endpoint action

Use the [exceptional gauge fields](../../type-i/exceptional/) on the two ends with invariant forms $B_i=\operatorname{Tr}_{\rm ad}/30$. Their one-form currents and curvatures are
$$
 j_i=\tfrac12 B_i(A_i,\partial A_i),\qquad
 D_i=\partial j_i=\tfrac12 B_i(\partial A_i\wedge\partial A_i).
$$
Write $JX$ for the Jacobian, $(JX)^a{}_b=\partial_b X^a$. Give each wall gauge action the common coefficient $\rho$. With $t_1=0,t_2=1$, add to the gauge kinetic and cubic terms
$$
 \rho\sum_{\substack{i=1,2\\\text{endpoints}}}
 \int_{t_i} X^a\left[(j_i)_a
             -\tfrac16\operatorname{tr}(JX\,\partial_a JX)\right]\Omega .
$$
The two gauge variations of the potential differ in sign because the kinetic boundary term is $[Y_a\,\delta X^a]_0^1$. Varying the cubic vector term gives **three** equal integrated contributions modulo exact one-forms, by [the vector variation](../../type-i/gravity/wick.md#type-i-comparison). Thus the two endpoint curvatures are
$$
 \begin{aligned}
 F(0)&= \rho\left[D_1-\tfrac12\operatorname{tr}
                  (\partial JX(0)\wedge\partial JX(0))\right],\\
 F(1)&=-\rho\left[D_2-\tfrac12\operatorname{tr}
                  (\partial JX(1)\wedge\partial JX(1))\right].
 \end{aligned}
$$
These are the flux conditions used in [the inflow calculation](physical.md), with lower-end coefficient $\rho$ and upper-end coefficient $-\rho$. They differ from the undeformed boundary condition. The common vector mode therefore has cubic coefficient $-1/6-1/6=-1/3$ in units of the ten-dimensional gauge action. In particular the relative one-form coefficient is $6(-1/3)=-2$, as in the [heterotic Wick contraction](../../type-i/gravity/wick.md#two-wick-contractions).

## Strict interval action

For tree transfer keep the mean $\bar X$ and the harmonic $C$. The contraction of the de Rham differential on nonzero modes takes one-forms to functions. On the absolute complex it chooses a primitive of zero mean. On the relative complex it first subtracts the integral times $dt$, then takes the primitive zero at both ends. Thus internal legs on the tree gauge slice are tangential $X,Y$. The linear divergence condition and the quotient by exact potentials commute with this contraction. With $\nu=0$ the strict action on the slice is
$$
 \int_0^1dt\int
 \left[
    \left(Y_a\dot X^a+\tfrac12 b_{ab}X^aX^b\right)\Omega
       +\tfrac g2 C\wedge F\wedge F
 \right].
$$
The dot differentiates in $t$. In $g\gamma(\partial\gamma)^2/6$ exactly one relative leg is needed. Each of the three choices gives the same integral by holomorphic integration by parts. The other cubic is precisely (82) on constant vectors. This also fixes the order of the odd coefficients. The product $b(X,X)$ below always means $b_{ab}X^aX^b$.

To extract the term linear in $C$ and quartic in $A,\bar X$, evaluate the perturbing terms at the stationary solution with $C=0$. There $\dot X=0$ and $\dot Y$ is constant because variations of $X$ have zero mean. Write $L_i$ for the two-forms in brackets in the endpoint conditions evaluated at $X=\bar X$. The interpolation is
$$
 F(t)=\rho[(1-t)L_1-tL_2],\qquad
 \frac g2\int_0^1 F(t)^2dt
     =\frac{g\rho^2}{6}(L_1^2-L_1L_2+L_2^2).
$$
Products of forms in this expression are wedges. The [curvature vertex](../curvature-coupling/README.md#the-flat-fourth-chern-form) with coefficient $\lambda$ adds $\lambda C\wedge c_4$ in the same unscaled curvature arguments. Its other five-field terms have at least three potentials. Two tangential potentials require two additional current pairs and cannot contribute to this quintic. The wall relations give $\lambda=-g\rho^2/6$.

In the diagonal polynomial let $a_i=B_i(Z_i,Z_i)/2$ for the gauge argument $Z_i$, and $p=\operatorname{tr}R^2$, $u=\operatorname{tr}R^4$ for the traceless tangent argument $R$. Thus $L_i$ has symbol $a_i-p/2$ and $c_4$ has symbol $(p^2-2u)/8$. The four-field tensor coupled to $C$ has symbol
$$
 L_1^2-L_1L_2+L_2^2-c_4
  =a_1^2-a_1a_2+a_2^2-\tfrac12(a_1+a_2)p+\tfrac18 p^2+\tfrac14 u .
$$
Multiplication by $15(L_1+L_2)$ gives precisely the [sum of the gauge and gravitational hexagons](../../type-i/gravity/README.md#integrating-the-currents). The mixed and pure gravitational coefficients come from the interpolation and the curvature term together.

## Disk and loop units

Divide the action by $\rho$, so $\hbar_{10}=\hbar/\rho$ if $\hbar$ is the eleven-dimensional loop parameter. For clarity $\lambda_{10}$ denotes the two-gauge variation coefficient called $\lambda$ in [the ten-dimensional calculation](../../type-i/exceptional/tree.md). The zero-mode pairing in the divided action has coefficient $1/\rho$, giving $\lambda_{10}=\rho$. On four open waves the diagonal quartic gives $4!$ times its polarization. Integration by parts turns $C\wedge(\partial A)^4$ into $b\wedge A(\partial A)^3$ with the same sign. Thus
$$
 \kappa=4!\frac{g\rho}{6}=4g\rho,\qquad
 \lambda_{10}\kappa=4g\rho^2
 =-\frac{\hbar_{10}}{2(2\pi i)^5}.
$$
This is exactly the signed disk product. The two first-disk factors separately depend on the potential conversion.

## Two additional trivectors

Set $\bar X=0$. To quadratic order in gauge currents the endpoint gravity term can be dropped, since $X$ starts at one current. Each strict bulk vertex of arity at least five has only one real leg on this slice, leaving at least four current-dependent tangential slots. Thus in this projection, with the stated endpoints, only the two ordinary bulk cubics enter.

Temporarily multiply $b(X,X)/2$ by a scalar. At scalar zero the solution has the linear interpolation above with $L_i=D_i$. Varying $Y$ gives $\dot X=-g(b\wedge F)^\sharp$. For $P=D_1+D_2$, $R=D_1-D_2$ and $U_D=(b\wedge D)^\sharp$ as in [the primary calculation](../../type-i/exceptional/tree.md#two-external-trivectors), the zero-mean solution is
$$
 X(t)=-g\rho\left[
 \left(\tfrac t2-\tfrac{t^2}2-\tfrac1{12}\right)U_P
 +\left(\tfrac t2-\tfrac14\right)U_R\right].
$$
The derivative of the stationary action with respect to the scalar is its explicit derivative, since the variations of both profiles including their endpoint terms vanish. The two polynomials have squared integrals $1/720,1/48$ and zero inner product. Consequently after division by $\rho$ the contribution is
$$
 \boxed{\displaystyle
 \frac{g^2\rho}{1440}\int
      \big[b(U_P,U_P)+15b(U_R,U_R)\big]\Omega
   =\frac{\kappa^2}{23040\lambda_{10}}\int
      \big[b(U_P,U_P)+15b(U_R,U_R)\big]\Omega .}
$$
The [independent open half-bracket](../../type-i/exceptional/tree.md#a-test-forcing-a-nonzero-correction) requires this term. The ratio and common coefficient here follow from the two mean-zero primitives.

[Exact polynomial calculation](transfer.py) · [Output](transfer.log) · [All powers of $b$](chains.md)
