# A Dirichlet mixed angular cusp after subtracting the junction axis

Use the same fully removed rank-two two-site graph with **uniform Dirichlet** images, source \(i\sin(pu)\) at the junction and \(\cos(qx)\) at the first long-branch interior, as in TWO_SITE_DIRICHLET_FIXED_RAY.md. Define
\[
\mathcal D(P,Q)=\lim_{t\downarrow0}
\frac{\mathcal K_D(tP,tQ)-\mathcal K_D(tP,0)}{At}
\]
at fixed real P,Q. The q-only axis vanishes by the odd projection at the junction. This limit exists, is homogeneous of degree one for positive scaling, and is an exact conditional spatial Ward integral with a convergent one-dimensional angle reduction. In particular
\[
\boxed{\ \mathcal D(1,Q)=-i\,\frac{\pi^3}{16}\lambda_1\lambda_2\,|Q|+o(|Q|).\ }
\]
Thus the two-site Dirichlet effect is nonzero at the next scale after subtracting the fixed-ray junction logarithm. As in the Neumann mixed coefficient, the ratio limit is taken after the common small-momentum scale limit. Nothing here identifies a physical counterterm.

## Scaled-height limit

Use the projected U, V and heat symbols of TWO_SITE_DIRICHLET_FIXED_RAY.md. For \(u\ne0\), divide by the small height A and take its limit; the exact centered heat factors give
\[
U_1(x,u)=-2\int \frac{Y}{\Delta} F_Y(u)F_a(x)
\left[2h_b F_b(u)T_F+h_d F'_b(u)S_D\right]d^4T ,
\]
\[
V_1(x,u)=2\int \frac{Y}{\Delta} F_Y(u)F'_b(u)
\left[h_a D_a(x)T_F+h_d F_a(x)T_D\right]d^4T .
\]
The kernel U is odd in x and u, V even in both. These limits follow by the same absolute time Laplace bounds, with the central heat derivative costing \(1/|u|\) away from u=0. They are homogeneous of degree −2 in (x,u). The desired mixed limit is their Ward pairing against \(f'_Q g_P\) and \((f_Q-1)g'_P\). Near the spatial origin those source factors are quadratic, so the radius-\(O(A)\) core of the original kernel contributes \(o(A)\). Outside it the quotient \(U/A\) is bounded by \(C/(|u|r)\) and \(V/A\) by \(C/r^2\), as proved by the exact projected heat forms. The first factor meets \(g_P(0)=0\), and the second meets \(f_Q(0)-1=0\), giving local spatial domination. This proves the limit on every compact spatial core.

For fixed P,Q both nonzero, the far comparisons from the fixed-ray theorem are uniform in the small height A: after division by A the error past radius M is \(O((1+\log M)/M)\), or smaller in the nonresonant cones. For the u=0 cone retain the sine zero before tangent integration by parts. For the exact diagonal resonances use the A-odd Euler combination, which gains A in the coefficient and leaves an integrable transverse tail. The one-site \(q=0\) comparison uses the explicitly bounded odd Dirichlet scalar tail of its known kernel. These estimates also hold for smooth radial cutoffs and persist in the scaled-height limit. Thus the whole spatial limit is the conditional pairing with the displayed kernels, not an absolute Fubini assertion at spatial infinity. Cases P=0 or Q=0 have zero axis-subtracted value directly by definition.

## Compact angle formula

By parity take \(P,Q>0\); the continuation is odd in P and even in Q. Put \(u=xz\) in the positive quadrant. The radial measure and degree −2 kernels give \(dx/x\). The two radial identities are
\[
L_1(a,b)=\int_0^\infty\sin(ax)\sin(bx)\frac{dx}{x}
=\frac12\log\frac{a+b}{|a-b|},\qquad
L_2(a,b)=\int_0^\infty(\cos(ax)-1)\cos(bx)\frac{dx}{x}
=\log b-\tfrac12\log|b^2-a^2|.
\]
At equality of a,b these have logarithmic angle singularities, not an additional measure term. One may justify radial integration by introducing smooth Abel damping \(e^{-\rho\sqrt{x^2+u^2}}\), valid by the same spatial tail controls. At fixed z its two log formulas have the squared arguments replaced by those arguments plus \(\rho^2(1+z^2)\). Their positive L1 kernel is bounded above by its undamped value. The absolute L2 is bounded by an integrable log envelope near \(z=Q/P\) and z=0 and by \(C/z^2\) at infinity, uniformly as \(\rho\downarrow0\). In this estimate use the second derivative of \(\log(w^2+b^2)\) for \(b\gg a\). The spatial coefficient bounds \(U_1(1,z)=O(1/z)\), \(V_1(1,z)=O(1)\) at zero and both \(O(z^{-2})\) at infinity then justify dominated convergence of the angle integrals. This gives
\[
\mathcal D(P,Q)=\frac{2i\lambda_2}{\pi}\int_0^\infty
 [Q U_1(1,z)L_1(Q,Pz)+P V_1(1,z)L_2(Q,Pz)]\,dz .
\]
The constants and sign use the same negative-bulk orientation as the Neumann mixed angular kernel. No artificial radial cutoff is retained in the resulting formula.

## Nonzero angular cusp

At \(x=1\), scale \(b=u^2\beta,Y=u^2\gamma\) as u↓0. As in the Neumann strip proof, \(Y/\Delta\to\gamma/[X(\beta+\gamma)]\), \(h_a\to\lambda_1d/X\), \(h_d\to-\lambda_1a/X\). The leading time factor now has \(F'_b\) and \(F_Y\); its beta moment has the derivative on the b fraction. The normalized inverse-time fractions give
\[
\int_0^1 \frac{r(1-2r)}{\sqrt{r(1-r)}}\,dr=-\pi/4 .
\]
The term containing \(T_F\) in U is higher order here, and \(S_D\to2D_d(1)\). The remaining a,d integral uses \(aF_a(1)=D_a(1)\) and \(\int D_a(1)D_d(1)/(a+d)^2\,da\,dd=\pi/8\). Thus \(\lim_{z\downarrow0}zU_1(1,z)=-\lambda_1\pi^2/8\). In V both \(T_F,T_D\) vanish linearly in u; their divided limits \(-2F'_d(1)\) and \(4F_d(1)\) leave a finite \(V_1(1,0^+)=+\lambda_1\pi^2/8\). The same rescaling gives dominated convergence for both limits, since the spatial d distances remain separated and the scaled b,Y factors are exponentially damped at zero and integrable at infinity.

At P=1 put \(z=Qy\) in the angle integrals. The L1 contribution divided by Q tends to \((-\lambda_1\pi^2/8)\int_0^\infty L_1(1,y)dy/y=-\lambda_1\pi^4/32\); the mass is \(\pi^2/4\) by reciprocal splitting and the odd logarithm series. The L2 contribution divided by Q tends to \(V_1(1,0^+)\int_0^\infty L_2(1,y)dy=0\): the intervals below and above one contribute \(-\log2,+\log2\). These limits use the same angle envelopes and bounded strip coefficients. Multiplying by \(2i\lambda_2/\pi\) proves the exact imaginary cusp.

[The companion checker](check_two_site_dirichlet_mixed_angular_limit.py) evaluates both beta/log masses exactly and independently performs the transformed four-time quadrature for the two scaled strip limits. Direct finite-box Dirichlet Ward comparisons are separately in MIXED_TWO_SITE_ORIGIN_AND_RESONANCE.md. Nothing here assigns a momentum-resonance distribution or a physical contact term.
