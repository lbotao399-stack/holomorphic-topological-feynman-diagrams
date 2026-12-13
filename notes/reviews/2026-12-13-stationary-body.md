# Stationary component descent at mass eight

I checked the [component construction](../../explore/sugra-11d-qme/curvature-coupling/superspace/body.md) against [Michishita, (2.1)–(2.27)](https://arxiv.org/pdf/1606.08171#page=3), [the Jacobiator, (3.23)–(3.32)](https://arxiv.org/pdf/1606.08171#page=9) and [Haupt, Lukas and Stelle, (2.2)–(2.12)](https://arxiv.org/pdf/0810.2685#page=7). The result is local and first order in $\beta$, with the full nonlinear fields on the classical stationary jets. I find the stated signs and scope consistent. The following checks use the notation of the component construction.

## Gauge algebra and signs

With $b$ generating positive Lie derivative, the vector in $sb-b\partial b$ must be $v^a=-\mathrm i\bar u\Gamma^a u/8$ since its covariant derivative cancels $\mathrm i\bar u\Gamma^a D_\mu u/4$. Here $D_\mu$ uses the hatted connection. In (2.2) the five-gamma term in the torsion is fully alternating in its three remaining frame labels. Its contorsion contribution is therefore minus one half of itself, canceled by the explicit subtraction in $\widehat\omega$. Thus
$$
 2D_{[\nu}e_{\mu]}{}^a=\mathrm i\bar\psi_\nu\Gamma^a\psi_\mu/4.
$$
At $b=\lambda=0$ the frame square becomes
$$
 s^2 e_\mu{}^a =
 D_\mu v^a+2v^\nu D_{[\nu}e_{\mu]}{}^a-H^a{}_c e_\mu{}^c
 +\tfrac{\mathrm i}4\big(
 -v^\nu\bar\psi_\nu\Gamma^a\psi_\mu+
 \bar u\Gamma^a D_\mu u+\bar u\Gamma^aP_\mu u\big)=0 .
$$
The connection contribution here fixes $+v^\nu\widehat\omega_\nu$ in $s\lambda$. Among the Clifford products in $\bar u\Gamma^aP^c u$ the rank-four terms vanish by spin symmetry. The contraction in the rank-three word gives $-8\cdot3$ and interchanging the first two flux indices gives $+24$. This fixes the remaining $-H$ sign in $s\lambda$. On the gravitino the open-algebra term is proportional to the full hatted equation (2.13). In (3.28) the reducibility term acts only in the potential gauge sector and the other term in the Lorentz ghost contains that same equation by (3.32). All its derivatives vanish in the stationary quotient. The Euler ideal is preserved by the local symmetries, by differentiating the classical variational identity and integrating variations by parts.

For $D=d+s$, the $q\partial b$ in $Dq$ cancels the variation of the world index in $q\psi$. The pair $v\psi,-v\psi$ cancels in $DS$, as does the pair $q\partial u,-q\partial u$. Therefore
$$
 DS+W_{\rm s} S=q^\mu q^\nu D_\mu\psi_\nu-q^\mu P_\mu u.
$$
This is the stated formula after inserting $S=u+q\psi$. The $v\widehat\omega$ terms likewise cancel in $DW$, leaving the quadratic spinor component $+H$. In the four-form, commuting $q$ through the odd first gravitino produces the negative sign in the bilinear square. The hatted correction $3\mathrm i/(2\cdot4!)=\mathrm i/16$ cancels that square. The potential variation contributes $-(-3\mathrm i/4)/3!=\mathrm i/8$.

## Closed four-form and an independent check with all reducibility ghosts

First take only three-form-gauge invariant tensors. The hatted variations (2.10) and (2.11) contain no $\partial u$. The preceding cancellations imply that $D\mathcal G$ depends on $q,u$ with no derivatives of either ghost. Its part independent of $u$ is $dG=0$ in the $q$ basis. In $D^2\mathcal G=0$ a first nonzero part of $D\mathcal G$ of spinor degree $j>0$ could contribute a derivative of $u$ in degree $j-1$ only via $q^\mu\partial_\mu u$ in $Du$. The independent jet coefficients require each spinor derivative of this part to be annihilated by every $q^\mu$. These exterior monomials have degree $5-j<11$. A coefficient of any such monomial is detected by multiplying by a missing generator, even over a coefficient algebra with zero divisors. Hence the spinor derivative vanishes, impossible at positive homogeneous degree. This checks closure in all ghost degrees without assuming $s^2C=0$ in a truncated ghost algebra.

One can also restore the omitted fields. Introduce a two-form ghost $\alpha$, a one-form ghost $\eta$ and a scalar ghost $\gamma$ of ghost numbers $1,2,3$ and respective parities odd, even, odd. For any $p$-form $A$ let $[A]_q$ denote $q^{\mu_1}\cdots q^{\mu_p}A_{\mu_1\ldots\mu_p}/p!$. With the coefficient on the right, the product rule gives
$$
 D[A]_q=[dA]_q+[\iota_v A]_q+(-1)^p[(s-\mathcal L_b)A]_q .
$$
For $p=0$ the contraction is zero. Set
$$
 \begin{aligned}
 (s-\mathcal L_b)C &= \delta_u C+d\alpha,\\
 ((s-\mathcal L_b)\alpha)_{\mu\nu}
 &= (d\eta-\iota_v C)_{\mu\nu}+\tfrac{\mathrm i}8\bar u\Gamma_{\mu\nu}u,\\
 (s-\mathcal L_b)\eta &= d\gamma+\iota_v\alpha,\\
 (s-\mathcal L_b)\gamma &=-\iota_v\eta.
 \end{aligned}
$$
The potential curvature is unchanged because $d^2\alpha=0$. By substitution,
$$
 D\big([C]_q+[\alpha]_q+[\eta]_q+\gamma\big)
 =[G]_q-[\delta_u C]_q+\tfrac{\mathrm i}{16}q^\mu q^\nu\bar u\Gamma_{\mu\nu}u
 =\mathcal G.
$$
As a sign control, on a second variation of $C$ the parameter derivative in $\delta_u C$ is canceled by $d(\mathrm i\bar u\Gamma_{\mu\nu}u/8)$ in components. Applying $D$ again gives zero by the invariant-sector calculation, and $D^2 q=0$ there. Comparing powers of $q$ proves $s^2=0$ on the entire restored tower on stationary jets. At ghost number zero the body of the potential is unchanged.

## Tensor descent and normalization

The changes $dx\mapsto q$, $q\mapsto E$ and $u\mapsto S$ are invertible over the nondegenerate frame algebra. The new tensor coefficients in $D$ of a supercovariant expression have no parameter derivatives in their variations, since otherwise these would survive independently in its square. For a free Lorentz index the square is curvature action, which contains no parameter derivatives either. This argument uses the full jet quotient and leaves the ghost derivatives arbitrary.

For the quadratic curvature $H=\mathrm i M/48$ of [the spinor calculation](../../explore/sugra-11d-qme/curvature-coupling/superspace/invariant.md), homogeneity transfers the degree-eight membership identity unchanged up to the scalar fourth power. The eleven quadrics have height nine. Nine regular combinations resolve their quotient, leaving a Koszul complex of length two. Tensoring over the ground field with stationary coefficient spaces is exact. Constant equivariant preimages on the finite-dimensional form-index spaces commute with taking the coefficient of a ghost derivative. Thus the primitive beginning at $(3,8)$ extends through $(11,0)$, and the degree-eleven final residual vanishes by injectivity there. Every curvature factor vanishes at the flat zero-flux vacuum, preserved by constant supersymmetry. This keeps the lower field order four. Total mass $-3$ with eleven coordinate one-forms gives density mass eight.

With Clifford orientation $-1$, the cubic term is $-3!(4!)^2/144^2=-1/6$. The characteristic polynomial from the second source gives the correction coefficients $-1/192$ and $+1/768$ on the two traces after extracting $\beta/(2\kappa_{11}^2)$. Replacing the hatted connection by the Levi-Civita one in the explicit potential term produces $+G\wedge T_7$ modulo a divergence since $d(C\wedge T_7)=G\wedge T_7-C\wedge dT_7$. The contorsion vanishes in the bosonic restriction. In the remaining natural bosonic terms an integrated term linear in flux would require a metric seven-form of derivative degree seven. Curvature supplies at most two alternating slots per factor. The innermost derivative would then alternate with both and vanish by the differential Bianchi identity, as in the [metric proof](../../explore/sugra-11d-qme/curvature-coupling/walker/README.md).

I reran the two exact calculations from the superspace directory.

~~~sh
python -B body.py | cmp - body.json
python -B invariant.py | cmp - invariant.json
~~~

Both match, including all 39,930 Clifford entries, the eleven quartic spinor identities, 118 noncoprime basis pairs and the 330 flux blades. These checks support the stationary component density. Its normalization uses the physical coefficient as input. Antifield lifting, higher orders in $\beta$, and quantum consistency require separate arguments.
