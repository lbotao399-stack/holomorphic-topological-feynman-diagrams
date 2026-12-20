# Local transfer of the tensor-branch source

Use integral flux units, the complex orientation of [convention U](../NORMALIZATION.md), and the field-strength bracket of [the M5 currents](M5_HEAT.md). The calculation concerns the abelian source linear in the tensor field. It does not require the stack anomaly as an input.

## The sign of the charge

Put the branes on the oriented real normal line, in decreasing order of position. Write $Q_5$ for the number of branes. The other four normal directions form the oriented real bundle underlying $E$, with Euler class $n=c_2(E)$. Use the unit angular representative $e_4/2$ of [the inflow calculation](inflow.md), with no common pullback flux. The vertical Euler class $e_4$ restricts at the two poles to $+n,-n$. The contribution of brane $j$ to a small tube around brane $i$ therefore tends to $+n/2$ for $j>i$ and $-n/2$ for $j<i$. On this tube the normalized four-form is
$$
 E_4=\frac{e_4}{2}+\pi^*(\rho_i n),\qquad
 \rho_i=\frac{(Q_5-i)-(i-1)}{2}.
$$
Here $\pi$ projects the sphere bundle to the worldvolume. The local curvature part of [Monnier (2.10)–(2.13)](https://arxiv.org/abs/1310.2250v4) gives the source of its self-dual field strength $H_i$. Since $\pi_*e_4=2$ and $e_4^2=\pi^*n^2$ in characteristic classes,
$$
 dH_i=\frac12\pi_*(E_4^2)=\rho_i n,\qquad
 \frac16\pi_*(E_4^3)=\frac{n^2}{24}+\frac{\rho_i^2 n^2}{2}.
$$
In the second identity the cross term comes from the three placements of one angular factor. Adding the same background four-form to every tube shifts all the sources by that form, hence changes only the centre. For ADE use the charge metric and sourced Bianchi identity of [Ohmori et al. (2.3)–(2.5), (2.11)–(2.12)](https://arxiv.org/abs/1408.5572v2). Their spin factor $L$ is the residual doublet, with $R$ the twisting factor. Then $c_2(L)-c_2(R)=-u^2+c_1^2/4=n$.

## A primitive tensor polarization

Suppress the brane label. Write $C$ for the local three-form source in integral units, so $dH=dC$. Thus $C$ is Witten's potential divided by $2\pi$, since his curvature has periods in $2\pi\mathbb Z$ before the gravitational shift. Use the nonchiral Gaussian embedding of [Witten §2, (3.2), (3.8)–(3.9)](https://arxiv.org/abs/hep-th/9610234v1). For its two-form potential $\beta$ the gauge rule is $\delta\beta=\eta$, $\delta C=-d\eta$. The exponent of the chiral coupling varies by half the variation of $2\pi i\int C\wedge dC$ in seven dimensions, hence by $-\pi i\int\eta\wedge dC$ on the boundary. With $F=d\beta+C$, the local Gaussian exponent and equation are
$$
 -\frac{\pi}{2}\int F\wedge *F-\pi i\int\beta\wedge dC,\qquad
 d*F=i\,dC,\qquad H=\frac{F-i*F}{2},\qquad dH=dC.
$$
Indeed the boundary variation fixes the second coefficient. Replacing $\pi/2$ by $a$ gives $2a\,d*F=i\pi\,dC$, so sourcing only the $*H=iH$ chirality fixes $2a=\pi$. Equivalently, the term linear in $C$ is
$$
 \pi\int d\beta\wedge(iC-*C).
$$
It vanishes for $*C=iC$ and equals $2\pi i\int d\beta\wedge C$ for $*C=-iC$. The Gaussian is used for correlators of the coupled chirality only.

Take a unit flat product of two elliptic curves and a complex line of coordinate $z$. Let $\alpha$ be the difference of the two unit area forms on the compact surface. It is a primitive $(1,1)$-form, meaning its product with the surface Kähler form vanishes. Then
$$
 \int\alpha^2=-2,\qquad *_4\alpha=-\alpha,\qquad
 *_6(\alpha\wedge dz)=i\alpha\wedge dz,\qquad
 *_6(\alpha\wedge d\bar z)=-i\alpha\wedge d\bar z .
$$
The projection in [Saberi–Williams Table 2, (71)–(75), (90), Lemma 7.2](https://arxiv.org/abs/2009.07116v2) leaves this primitive potential unchanged. Its contraction with the scalar correction vanishes. The surviving field strength is the primitive $(2,1)$ component. This fixes the chirality directly. In this orientation (1) and the kernel of the projection onto the types in (70) select it. The literal kernel of $(1-i*)d/2$ printed in (8) would instead satisfy $*d\beta=-i\,d\beta$.

For $\beta=f\alpha$ the physical free exponent is $-\pi\int |df|^2$. Write the twisted potential as $b f\alpha$, so the corresponding $B$ is $b\,\alpha\wedge\partial f$. Here $b$ is the unknown field conversion. The free chiral pairing pulls back along [Saberi–Williams (14)](https://arxiv.org/abs/2009.07116v2) to the scalar kinetic operator $\partial\bar\partial$. With the factor $\int\alpha^2=-2$ its Gaussian exponent is
$$
 \frac{-2b^2}{2\hbar}\int f\,\partial\bar\partial f
 =-\frac{i b^2}{2\hbar}\int |df|^2,\qquad
 \boxed{b^2=-\hbar(2\pi i)}.
$$
Here $dz\wedge d\bar z=-2i\,d^2z$. The same coefficient follows just from the separated two-point functions. The physical covariance of $f$ has logarithmic term $-\log|z-w|^2/(8\pi^2)$ by $\Delta\log|z|^2=4\pi\delta_0$. The U propagator on the line is $-1/(2\pi i(z-w))$. Hence the respective double-pole coefficients for $\partial_z f$ and $\partial_z(bf)$ are
$$
 -\frac{1}{8\pi^2}=\frac{1}{2(2\pi i)^2},\qquad
 -\frac{\hbar}{2(2\pi i)} .
$$
For the second pole one can use the field bracket directly. Insert $\alpha$ in both linear tests of $B$. Each transverse Dolbeault coefficient has degree one and crosses an odd field in the extension. In the bracket one coefficient crosses the other odd test, so the bracket of the integrated observables is $-\int\alpha^2\int dz\,f_1\partial_z f_2$. Dividing by $(\int\alpha^2)^2$ to test the current coefficient gives $+1/2$ before the receiver derivative $\hbar\partial_w[-1/(2\pi i(z-w))]$. This bypasses any choice of inverse for the six-dimensional degenerate pairing.

## The vertex

For a residual spin connection $A$ of type $(0,1)$ with $\bar\partial A=0$ in a commuting direction,
$$
 n=-\frac{\operatorname{tr}(\partial A\wedge\partial A)}{2(2\pi i)^2},
 \qquad C=-\frac{\rho}{2(2\pi i)^2}\operatorname{tr}(A\wedge\partial A).
$$
Here $\rho$ is the charge in one orthonormal tensor direction. In actual differential-form order use
$$
 L_{2,AA}=\int\operatorname{tr}(A\wedge\partial A)\wedge B .
$$
To check the sign against [the linear shift](M5_GS.md), put degree-one Dolbeault coefficients $\theta,\eta$ on the two spin waves and $\zeta$ on a holomorphic two-form polarization $B_0$. In holomorphic-volume-first order the coefficient of $\theta\eta\zeta$ is $-\operatorname{tr}(AA')(q-p)\wedge B_0$ because the first antiholomorphic differential crosses the holomorphic derivative. In the suspended expression $\theta\eta h_{\beta_{AA}}$ the odd linear functional crosses $\zeta$ once, giving the same minus for $\beta_{AA}=\operatorname{tr}(AA')(q-p)$.

To isolate the coupled chirality, use two local test entries along $\operatorname{diag}(1,-1)$, a transverse potential with $\partial A_Y=\alpha$ and a line potential $A_\Sigma=a\,d\bar z$. At their bilinear order
$$
 \operatorname{tr}(A\wedge\partial A)_{\rm cross}
 =2(A_\Sigma\wedge\alpha+A_Y\wedge\partial A_\Sigma)
 =4\alpha\wedge A_\Sigma-2\partial(A_Y\wedge A_\Sigma).
$$
The exact term drops against closed $B$. Equivalently remove it by the [simultaneous gauge change](radial.md#linear-source) before varying the scalar mode. The remaining source obeys $*C=-iC$. This is a local test of a bilinear coefficient. It needs no global potential for $\alpha$.

Matching the primitive cross term to $\lambda L_{2,AA}/\hbar$ in the exponent, the two three-forms reverse order once:
$$
 \frac{\lambda b}{\hbar}=\frac{\rho}{2(2\pi i)},\qquad
 \frac{\lambda}{b}=-\frac{\rho}{2(2\pi i)^2},\qquad
 \boxed{\lambda^2=-\frac{\hbar\,\rho^2}{4(2\pi i)^3}} .
$$
The [independent scalar variation](radial.md#linear-source) gives the same ratio. Equivalently, use $\bar\partial B=\lambda\,\partial\operatorname{tr}(A\wedge\partial A)$ on this mode and $\bar\partial H=dC$. Reversing the definition of the bare vertex reverses the displayed linear ratio. Reversing the field reverses both $b$ and $\lambda$. The chamber and an oriented choice of field fix the relative sign, while the square is independent of these choices.

The [rank-eight calculation](branch.md) then fixes the other components within the local equivariant linear ansatz. The stripped four-wave coefficient on one internal line is
$$
 -\frac{\langle\rho,\rho\rangle}{4}\,(-2)
 =\frac{\langle\rho,\rho\rangle}{2}
$$
times the unnormalized polarization of $n^2$ and the momentum determinant. The transfer uses the unit self-dual coupling, the primitive free projection and that local ansatz. Global differential cohomology and a nonlinear untwisted equivalence are outside the calculation.

Run [transfer.py](transfer.py) with Python 3 and SymPy. [Output](transfer.log), [PDF digests](sources.sha256). Signed, Codex tensor-transfer reviewer, independent AI calculation, 2026-12-20.
