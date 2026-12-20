# Nonzero homogeneous mixed remainder of the two-site Neumann kernel

Use the same normalized rank-two, two-site Neumann chain as [the two-site joint logarithm theorem](TWO_SITE_NEUMANN_JOINT_LOW_MOMENTUM.md), with real anchor height \(A>0\), cosine momentum p at the junction and q at the first long-branch interior, and holomorphic divergences \((\lambda_0,\lambda_1,\lambda_2)\). Let
\[
\mathcal R(p,q)=\mathcal K(p,q)-\mathcal K(p,0)-\mathcal K(0,q).
\]
For fixed real \((P,Q)\) the following homogeneous limit exists:
\[
\mathscr C(P,Q)=\lim_{t\downarrow0}\frac{\mathcal R(tP,tQ)}{(At)^2}.
\]
It is a genuine mixed term not fixed by either axis. In particular for \(\lambda_1\lambda_2\ne0\),
\[
\boxed{\quad\mathscr C(1,Q)=\frac{\pi^3}{16}\lambda_1\lambda_2\,|Q|+o(|Q|)\quad(Q\to0).\quad}
\]
Thus the axis-subtracted remainder is not generally \(o(v^2)\); its homogeneous angular function has a cusp. This statement takes the common low-frequency limit first, and then the ratio limit in the displayed formula; it does not by itself assert a cusp at fixed nonzero physical p.

## The dominated scaling limit

Use the projected spatial coefficients U (x-odd/u-even) and V (x-even/u-odd) of the joint logarithm proof, with times \((a,b,d,Y)\), \(X=a+d\), \(\Delta=XY+b(X+Y)\) and averaged holomorphic coefficients \(h_a,h_b,h_d\). Let \(F'_T=\partial_z F_T\), and
\[
S_F=F_d(x-u)+F_d(x+u),\quad
S_D=D_d(x-u)+D_d(x+u),\quad T_D=D_d(x-u)-D_d(x+u).
\]
At fixed spatial point with \(xu\ne0\), divide U,V by \(A^2\) and take \(A\downarrow0\). The surviving centered derivatives from the two image averages give the degree−3 kernels
\[
U_2(x,u)=-2\int_{(0,\infty)^4}\frac{Y}{\Delta}F'_a(x)F'_Y(u)
     [\,h_bD_b(u)S_F-h_dF_b(u)T_D\,]\,d^4T ,
\]
\[
V_2(x,u)=2\int_{(0,\infty)^4}\frac{Y}{\Delta}F'_Y(u)F_b(u)
     [\,2h_aF_a(x)S_F-h_dF'_a(x)S_D\,]\,d^4T .
\]
These formulas follow from \(S_T(A,w)/(2A)\to F'_T(w)\), \(F_b^-(A,u)\to-F_b(u)\), and \(D_a^-(A,x)/A\to2F_a(x)\); absolute time domination is the Laplace bound with the usual derivative-cost factors \(1/|x|\) and \(1/|u|\). Diagonal distance zero values on null sets need not be assigned.

By scaling space and time the desired limit is the Ward expression at frequencies P,Q and scaled height \(At\), divided by that height squared. Its cross-profile factors are exactly \(f_Q'(g_P-1)\) and \((f_Q-1)g'_P\), \(f_Q(x)=\cos(Qx)\), \(g_P(u)=\cos(Pu)\). Outside a core of radius C times the small height, the time bound after division by height squared is \(C/(|x||u|(|x|+|u|))\). With those cross-profile factors it is an integrable spatial majorant: at zero the zeros cancel the axis denominators, and at infinity splitting the two axial regions yields the one-dimensional tail \(C(1+\log r)/r^2\). The omitted small core has error \(O((At)^2)\) after division, because the spatial reciprocal singularities are locally integrable and the cross profiles are cubic there. Dominated convergence thus yields
\[
\mathscr C(P,Q)=-\frac{\lambda_2}{2\pi}\int_{\mathbb R^2}
\left[f'_Q(x)(g_P(u)-1)U_2(x,u)-(f_Q(x)-1)g'_P(u)V_2(x,u)\right]\,dx\,du .
\]
The conclusion holds jointly in P,Q on compact sets by the same bound. It uses the full mixed remainder; there is no subtraction of an unspecified finite part.

## A compact angular scaling function

By parity take \(P,Q\ge0\). Put \(u=xz\) in the positive quadrant. Since the two kernels are homogeneous of degree −3, all dependence on the common spatial scale reduces to
\[
J(a,b)=\int_0^\infty \frac{\sin(a x)(\cos(b x)-1)}{x^2}\,dx
=a\log a-\frac{(a+b)\log(a+b)+(a-b)\log|a-b|}{2},
\]
with zero-times-log interpreted by continuity. The linear terms cancel in the sine subtraction, giving the displayed homogeneous expression. Consequently
\[
\boxed{\quad
\mathscr C(P,Q)=\frac{2\lambda_2}{\pi}\int_0^\infty
  [Q\,U_2(1,z)J(Q,Pz)-P\,V_2(1,z)J(Pz,Q)]\,dz .
\quad}
\]
This is a convergent, homogeneous degree-two angular formula, even separately in P and Q upon restoring signs. The internal common time scale is elementary as in the two-site simplex formula: rescale the four times to their positive simplex; derivative factors introduce a polynomial in the inverse common scale, and use \(\int_0^\infty S^{-3-j}e^{-E/S}dS=\Gamma(2+j)E^{-2-j}\). Thus the surviving time integrals can equivalently be kept on a compact simplex. The spatial scale integration above is ordinary absolute Fubini with the cross-source factors.

## Exact strip coefficient and cusp

The key strip coefficient is
\[
\lim_{u\downarrow0} u V_2(1,u)=\frac{\lambda_1\pi^2}{8}.
\]
To compute it, set \(b=u^2\beta,\ Y=u^2\gamma\) in the integral for \(V_2\). Then \(Y/\Delta\to \gamma/[X(\beta+\gamma)]\), \(h_a\to\lambda_1 d/X\), \(h_d\to-\lambda_1 a/X\), and \(S_F,S_D\) tend to twice their direct value at x=1. The two factors \(a,d\) remain at the nonsingular spatial distance 1. Multiplying by u, the b,Y time integrand tends to
\[
\frac{\gamma}{\beta+\gamma}\,\gamma^{-3/2}(1-2/\gamma)\beta^{-3/2}
e^{-1/\gamma-1/\beta}.
\]
Its integral is \(\pi/4\): invert \(\beta,\gamma\) and write \(r\) for the fraction belonging to the inverse b time. The total inverse scale has unit exponential density and the angle has beta weight \(1/\sqrt{r(1-r)}\), leaving \(\int r(2r-1)dr/\sqrt{r(1-r)}\). The a,d factors collapse to \(2\lambda_1D_a(1)D_d(1)/X^2\), using \(dF_d(1)=D_d(1)\) and \(aF'_a(1)=(1-2/a)D_a(1)\). Their integral is \(2\lambda_1\mathrm B(3/2,3/2)=\lambda_1\pi/4\); use \(a/X\) and integrate the radial X exactly. The overall prefactor in \(V_2\) is two. Domination follows from \(Y/\Delta\le1/X\), bounded holomorphic coefficients, the integrable scaled b,Y factors including their absolute polynomial weights, and distances \(1\pm u\) bounded away from zero in the a,d factors. This proves the strip limit without evaluating a distribution at the strip itself.

The old branch-axis proof gives \(U_2(1,z)\) integrable with an absolute log moment (at most a logarithm near zero and \(O(z^{-2})\) at infinity). Also \(zV_2(1,z)\) is bounded: near zero use the preceding scaled bound, and at infinity apply the ordinary Laplace heat estimate with \(F'_Y\) costing \(1/z\). For small Q>0 the U term in \(\mathscr C(1,Q)\) is \(O(Q^2\log(1/Q))\), since \(J(Q,z)=O(Q[1+|\log(z/Q)|])\) for \(z\ge Q\) and is \(O(Q)\) below Q. In the V term substitute \(z=Qy\), using \(J(Qy,Q)=QJ(y,1)\); dominated convergence then gives
\[
\lim_{Q\downarrow0}\frac1Q\int_0^\infty V_2(1,z)J(z,Q)dz
=\frac{\lambda_1\pi^2}{8}\int_0^\infty J(y,1)\frac{dy}{y}.
\]
The last integrand is absolutely integrable (logarithmic at zero, inverse square at infinity). Differentiate J in its second argument and use the nonnegative logarithm to apply Tonelli:
\[
\int_0^\infty J(y,1)\frac{dy}{y}
=-\tfrac12\int_0^1 db\int_0^\infty \frac1y\log\frac{y+b}{|y-b|}\,dy
=-\pi^2/4 .
\]
The inner integral follows from scaling and inversion above one, then the odd power series on \((0,1)\). Substituting in the compact angular formula gives the positive coefficient \(\pi^3\lambda_1\lambda_2/16\).

The replay checks both exact beta/series constants, the universal J mass by independent numerical integration, and the small-u strip limit by direct transformed four-time quadrature. The precise nonzero result follows from the analytic limits above, not the numerical trend.
