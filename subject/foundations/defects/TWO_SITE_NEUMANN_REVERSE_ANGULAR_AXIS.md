# The other angular axis: a logarithm and a scaled spatial concentration

This supplements TWO_SITE_NEUMANN_MIXED_ANGULAR_LIMIT.md. Use its homogeneous mixed angular function \(\mathscr C(P,Q)\), the branch and junction normalization, and put \(\kappa=\lambda_0+\lambda_2/2\). In the opposite ratio limit to its linear cusp,
\[
\mathscr C(P,1)=\frac{32\pi}{105}\lambda_2(\lambda_1+\kappa)\,
 P^2\log(1/|P|)+O(P^2),\qquad P\to0 .
\]
Thus the two angular-axis limits are genuinely asymmetric. The statement takes the joint low-momentum limit first and then this ratio limit.

## Two moment identities and a uniform bound

At \(u=1\), write \(W_a(a)=Yh_a/\Delta\), \(W_d(a)=Yh_d/\Delta\), and let \(W_0=W_d(0)\) with the other three times fixed. The holomorphic split has been averaged at the midpoint. Then
\[
W_a(a)-W_d(a)=\lambda_1Y/\Delta,\qquad
W_0=\kappa\, bY^2/\Delta_0^2,\quad
\Delta_0=dY+b(d+Y).
\]
As a varies, \(|W_d(a)|\le C/(b+d)\) and \(|\partial_a W_d(a)|\le C/[d(b+d)]\), and the same bounds hold for \(Yh_b/\Delta\). Indeed \(Y/\Delta\le1/(b+d)\) and \(\|M^{-1}e_1\|\le C/d\) in the holomorphic Gram system; differentiating the RHS subtracts the bounded pivot current. In particular
\[
|W_d(a)-W_0|\le \frac{C}{b+d}\min(1,a/d).
\]
For real \(x\ne0\), \(\int_0^\infty F'_a(x)da=0\), by differentiating \(\int F_a(x)da=\sqrt\pi\,\operatorname{sgn} x\) away from zero (equivalently the elementary inverse-time integral). Thus, in the \(F'_a\) terms of both \(U_2(x,1)\) and \(V_2(x,1)\), subtract the \(a=0\) coefficient. The remainder is dominated uniformly for \(x\) near zero: the integral of \(a^{-3/2}\min(1,a/d)\) is \(O(d^{-1/2})\) and the d slot has a spatial distance bounded away from zero. Terms carrying \(F_a(x)\) use its direct bounded absolute time integral. The differences \(S_F(x,1)\) and \(T_D(x,1)\) in U vanish linearly at x=0 with weakened heat estimates on the d slot. It follows that \(U_2(x,1)=O(x)\), whereas \(V_2(x,1)=O(1)\). By homogeneity, \(U_2(1,z)=O(z^{-4})\) and \(V_2(1,z)=O(z^{-3})\) at large z.

The regular V moment can be computed directly, independently of the one-site p coefficient. In its defining integral subtract \(W_0\) in the \(F'_a(x)\) term and integrate by parts in x, using \(\partial_x S_D(x,1)=-2S_F(x,1)\). The first and second terms then combine to \(W_a-W_d+W_0\) multiplying the same scalar Gaussian convolution
\[
\int_\mathbb R F_a(x)S_F(x,1)dx=\sqrt\pi\, F'_{a+d}(1).
\]
This follows by differentiating the heat convolution of \(D_a,D_d\) twice. The integrations are legitimate: near x=0 use the same \(W-W_0\) estimate, and at large |x| the original \(W\) terms cost at most \(O(x^{-2})\) by the time majorant with one extra derivative factor, while the \(W_0\) terms are integrable using \(W_0\le C/d\) and \(D_d\) or \(F_d\) with large residual as appropriate. In particular this does not treat the unregularized \(F'_a\) term as globally absolutely integrable.

The part \(W_a-W_d=\lambda_1Y/\Delta\) gives
\[
4\sqrt\pi\,\lambda_1\int_{(0,\infty)^3}
\frac{XY}{XY+b(X+Y)} F'_X(1)F'_Y(1)F_b(1)\,dX\,dY\,db
=\frac{32\pi^2}{105}\lambda_1 .
\]
Here \(X=a+d\) and integration of the a,d split gives the factor X. In inverse times with total g, the rational factor is the inverse-b fraction w. The three fractions have Dirichlet weight \((1/2,1/2,1/2)\), and g has Gamma shape \(3/2\) after normalization. If the other two fractions are r,s, the resulting expectation of \(w(1-2gr)(1-2gs)\) is \(1/3-2/5+1/7=8/105\). For the W0 part integrate \(a\) from zero to infinity using \(\int_d^\infty F'_X(1)dX=2D_d(1)\), to get
\[
8\sqrt\pi\,\kappa\int_{(0,\infty)^3}
\frac{bY^2}{\Delta_0^2} F'_Y(1)F_b(1)D_d(1)\,db\,dd\,dY
=\frac{32\pi^2}{105}\kappa .
\]
For this beta moment the inverse-time fractions have parameters \((3/2,3/2,1/2)\) in order b,d,Y, and after the denominator the radial shape is again \(3/2\). The expectation of \(1-2\gamma\) with \(\gamma=1/Y\) is \(4/7\). In total,
\[
\int_\mathbb R V_2(x,1)dx=\frac{32\pi^2}{105}(\lambda_1+\kappa).
\]

## Why the one-site logarithm differs: a weak spatial concentration

This regular moment is not generally the entire scaled junction-axis profile. At u=1 in the finite-height V kernel, write \(\Psi_A(a,x)=S_a(A,x)/(2A)\). After the same subtraction \(W_d(a)=W_0+(W_d(a)-W_0)\), the constant part integrates to
\[
\int_0^\infty\Psi_A(a,x)\,da
=\frac{\sqrt\pi}{A}\boldsymbol{1}_{\{|x|<A\}},
\]
which converges weakly to \(2\sqrt\pi\delta_{x=0}\). The other terms converge in spatial \(L^1\) to the regular \(V_2(x,1)\): near x=0 use the subtraction bound and \(|\Psi_A|\le C a^{-3/2}\), for the remaining D difference integrate the centered derivative as a bounded absolute time moment, and at infinity use the parity-improved \(O(x^{-2})\) bound. In the constant term \(S_D(x,1)\) tends to \(2D_d(1)\), \(S_Y(A,1)/A\) tends to \(2F'_Y(1)\), and \(F_b^-(A,1)\) tends to \(-F_b(1)\). Thus the exact weak concentration coefficient in \(A^{-2}V_A(x,1)\) is \(-32\pi^2\kappa/105\), the negative of the W0 regular contribution. This restores the \(\lambda_1\)-only total moment of the audited one-site junction logarithm. In the **mixed** remainder the concentration disappears because \(f(x)-1\) vanishes at x=0. This is an auxiliary scaled-position distribution statement, not a physical contact term or an extra delta in the momentum kernel.

## Opposite angular limit

Use the compact J formula of TWO_SITE_NEUMANN_MIXED_ANGULAR_LIMIT.md. The U term for \(Q=1\) is \(O(P^2)\) since \(|J(1,b)|\le C b^2\) and \(z^2U_2(1,z)\) is integrable. The V moment satisfies
\[
\int_0^\infty zV_2(1,z)dz=\int_0^\infty V_2(x,1)dx
=\frac{16\pi^2}{105}(\lambda_1+\kappa),
\]
by homogeneity and parity. Its absolute logarithmic moment is finite: \(V_2(1,z)\) is \(O(z^{-3})\) at infinity and \(O(1/z)\) at zero. For small positive a, \(J(a,1)=a\log a-a+O(a^3)\); for large a it is \(O(1/a)\). Apply the small formula on \(z\le1/(2|P|)\) and the latter bound with a bounded intermediate region outside. Substituting in the angular formula proves the stated \(P^2\log(1/|P|)\) term with \(O(P^2)\) error.

[The companion checker](check_two_site_neumann_reverse_angular_axis.py) checks the exact beta integral for the concentration mass and independently approximates the regular moment with the spatial \(a=0\) subtraction. The numerical regular-moment comparisons are coarse controls, not the computation of the exact constants.
