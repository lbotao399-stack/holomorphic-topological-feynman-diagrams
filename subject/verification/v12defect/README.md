# Costello–Paquette, four local normalization tests

Row numbers refer to [CP v3](https://arxiv.org/pdf/2201.02595v3). References [7] and [11] use its bibliography. Each comparison keeps the external fields and the weight of the graph explicit.

## 7 · Holomorphic Chern–Simons, Figure 4

CP (7.3.1) gives a tensor up to scale. [11] (6.4.1) explicitly leaves the integral unevaluated. Both (7.3.3) and [11] (6.4.3) omit $\partial_{w_2}A^b_{\bar z}(z_2)$. The literal linearized variation has one ghost and **zero** gauge fields. The following calculation uses the two insertions of [11] (6.3.10) and extracts the term quadratic in currents. Terms linear in currents from reordering are outside this projection.

Let $\ell$ track the coefficient of the quadratic action in [11] (6.3.2), relative to its invariant form $K$. Let $d$ track the coefficient of the defect integral against the ordinary exterior measure. For the test with bulk weight $e^{-S}$,

$$
S=\ell\int\Omega\wedge
\left(\tfrac12 K(A,\bar\partial A)-\tfrac16 K(A,[A,A])\right),
\qquad
\Omega=dz\wedge dw_1\wedge dw_2 .
$$

The minus in the cubic uses $QA=\bar\partial c+[c,A]$ of [11] (6.3.14). The graph has two such vertices. The defect coupling of [11] (6.3.10) starts with $d\int dz\wedge A^a J_a$ and its normal derivatives. For Cartesian volume $d^6X$ with complex orientation, $\Omega\wedge\bar\Omega=-8i\,d^6X$. The unit inverse at separation $E$ is

$$
P(E)=\frac{\iota_{\bar E}\bar\Omega}{-8i\pi^3}
\int_0^\infty a^2 e^{-a|E|^2}\,da,
\qquad
\Omega\wedge\bar\partial P
=\frac{d^6 E}{\pi^3}\int_0^\infty
\partial_a(a^3e^{-a|E|^2})\,da
=\delta_0 .
$$

Here $\delta_0$ has unit mass, $\bar\Omega$ is the conjugate volume and $\iota$ contracts the form with the antiholomorphic radial vector. For $P(X-U)$ the mixed coefficient in order $d\bar U^\mu\,d\bar X^\nu$ is $2\epsilon_{\mu\nu\rho}\overline{(U-X)}^\rho/(-8i\pi^3|U-X|^6)$. Contracting the curl gives the identity minus the longitudinal projector. Each line carries $K^{-1}/\ell$.

Fix the defect endpoints $0,(z,0,0)$ and write $X=(x,u_1,u_2)$, $Y=(y,v_1,v_2)$. The three differences are $X,Y-X,(z,0,0)-Y$. In their product the three contractions give the coefficient

$$
\bar z(\bar u_1\bar v_2-\bar u_2\bar v_1)
$$

of $d^3\bar X\wedge d^3\bar Y$. For the three positive Gaussian rates $a,b,c$, the matrix and determinant per complex coordinate are

$$
\begin{pmatrix}a+b&-b\\-b&b+c\end{pmatrix},
\qquad L=ab+ac+bc .
$$

Completing the square gives the longitudinal saddle $(x,y)=(bc,(a+b)c)z/L$. The scalar Gaussian integral is $\pi^6 L^{-3}e^{-abc|z|^2/L}$. The normalized normal moment for $u_1v_2$ is $((b+c)(a+b)-b^2)/L^2=1/L$, for $u_2v_1$ its negative, and for equal labels zero. The order $\Omega_X\Omega_Y\bar\Omega_X\bar\Omega_Y$ contributes $-(-8i)^2$. With $t_1=1/a,t_2=1/b,t_3=1/c$ and $T=t_1+t_2+t_3$, the ordered pushforward for the two normal jets is

$$
-\frac{\epsilon_{ij}\bar z}{(2\pi i)^3}
\int_{\mathbb R_+^3}\frac{e^{-|z|^2/T}}{T^4}\,d^3t
=-\frac{\epsilon_{ij}\bar z}{2(2\pi i)^3}
\int_0^\infty e^{-|z|^2/T}\frac{dT}{T^2}
=-\frac{\epsilon_{ij}}{2(2\pi i)^3 z}.
$$

Here $\epsilon_{12}=1$ is the normal coordinate volume, with dual bivector $\epsilon^{12}=1$. The simplex has area $1/2$ in the first two fractions $t_i/T$. For general endpoints $z_1,z_2$, the mean of $x$ is $z_1+(z_2-z_1)t_1/T$. Integrating gives $z_1/3+z_2/6$, also the weights in [Fernández](https://arxiv.org/pdf/2302.14292v2) (A.6) before its BF vertex factors.

For bounded tangential test coefficients and linear normal coordinates the absolute integrand is bounded by a constant times $|X|^{-4}|Y-X|^{-5}|Y-(z,0,0)|^{-4}$. The first two powers convolve to a finite multiple of $|Y|^{-3}$ by scaling, since $4,5<6<4+5$. The last convolution gives a finite multiple of $|z|^{-1}$ since $3,4<6<3+4$. Thus dilating by the contour radius allows the tangential tests to be evaluated at coincidence by dominated convergence.

For each cubic order the fields as external, internal, spoke. The chain has antiholomorphic order

$$
(U,X_{\rm spoke},X_{\rm internal},Y_{\rm internal},Y_{\rm spoke},V,A_X,A_Y).
$$

Reordering to endpoints then vertices gives a minus. Moving the holomorphic volumes to their vertices costs $7+6+9$ crossings. The weight is therefore $-d^2/(2\ell)$, since $(3!)^2\,2!/((3!)^2\,2!\,2!)=1/2$. With $\bar\partial A=0$, the variation uses $\bar\partial(c_X A_Y-A_X c_Y)$. A spoke contact vanishes on first normal jets. The middle contact wedges two collinear normal contractions. Write $U=s,V=s+z$ along the defect. On $|z|=\varepsilon$ the inner boundary is clockwise and $d\bar s$ crosses 13 letters to reach $ds$. These signs cancel. The two external terms give $-2$ after exchanging the normal indices and symmetrizing the currents.

For $A_i=\partial_{w_i}A_{\bar z}$, $c_j=\partial_{w_j}c$ on the defect, the common functional is

$$
\int ds\wedge d\bar s\ \epsilon^{ij} A_i^a c_j^b
K^{fe}f^c{}_{ae}f^d{}_{bf}J_cJ_d .
$$

In this functional's units the graph variation and the bilocal variation for a pole $C/(V-U)$ are, respectively,

$$
-\frac{d^2}{2\ell}\,(2\pi i)
\frac{-1}{2(2\pi i)^3}(-2)
=-\frac{d^2}{2\ell(2\pi i)^2},
\qquad
d^2(2\pi i)C.
$$

Thus $C=1/(2\ell(2\pi i)^3)$ per loop. Changing the bulk weight to $e^S$ reverses this sign. The tree relation cancels the single insertion of $d[c,A]$ against $d^2(2\pi i)$ times the tree residue, fixing the latter to $1/(2\pi i d)$. It leaves $\ell$ free. For example the Chern–Simons form with $d\,\mathrm{CS}=K(F,F)$ uses $\ell=2$. CP does not specify the identification of the loop parameter with this numerical weight. The unit printed alongside $\hbar$ in (7.3.2) is not independently fixed.

## 30 · Four-dimensional tree, Figure 6

CP (1.1.1) uses $\mathrm{tr}$ and (2.2.2) uses $\mathrm{Tr}$. Let $I$ be the ratio of the action trace to the insertion trace. Use the scalar density of $\mathrm{tr}(B\wedge B)$, lower the structure constants with $\mathrm{tr}$, and take $e^{-S}$. In an oriented Euclidean orthonormal frame the anti-self-dual basis is

$$
\bar\eta_{i\mu\nu}=\epsilon_{i\mu\nu4}
-\delta_{i\mu}\delta_{\nu4}+\delta_{i\nu}\delta_{\mu4},
\qquad
\Sigma_i=\tfrac12\bar\eta_{i\mu\nu}dx^\mu\wedge dx^\nu,
\qquad
\Sigma_i\wedge\Sigma_j=-2\delta_{ij}\,d^4x.
$$

For $B=b^i\Sigma_i$ identify $B_{\alpha\gamma}\epsilon^{\gamma\beta}$ with the matrix $b^i i\sigma_i$ for the Pauli matrices $\sigma_i$. Its quadratic spin trace is $-2\delta_{ij}$ on the basis. The cubic trace is $2\epsilon_{ijk}$. Thus (10.0.1) is $2f_{abc}\epsilon_{ijk}b^{ia}b^{jb}b^{kc}$ in this identification.

$$
S=-I\int d^4x\,\mathrm{tr}\!\left(
 b^i\bar\eta_i{}^{\mu\nu}
 (\partial_\mu A_\nu+\tfrac12[A_\mu,A_\nu])\right).
$$

For the kinetic map $(DA)_i=-\bar\eta_i{}^{\mu\nu}\partial_\mu A_\nu$ one has $DD^*=-\Delta\,1$. The mixed line is $I^{-1}D^*G$ with $G(x)=1/(4\pi^2|x|^2)$ from the unit flux $-2\pi^2 r^3 G'(r)=1$. The insertion derivative gives $-4b_i$. The two assignments at the cubic cancel $1/2$. For the gradient contraction the boundary at infinity vanishes and $-\Delta G=\delta_0$ fixes the contact term. With parentheses denoting the symmetric part with weight $1/2$,

$$
\bar\eta_{k\mu\nu}\bar\eta_i{}^{(\rho|\mu|}
\bar\eta_j{}^{\sigma)\nu}
=\epsilon_{ijk}\delta^{\rho\sigma},
\qquad
\int d^4y\,\partial_\rho G(y)\partial^\rho G(y-x)=G(x).
$$

The integrated pair of gradients is symmetric by $y\mapsto x-y$. After dilation by $|x|$ the majorant is a constant times $\|y\|^{-3}\|y-x/\|x\|\|^{-3}$, integrable in four dimensions. Keeping the undifferentiated remaining fields gives

$$
\frac{16}{I}G(x)\epsilon_{ijk}f_{abc}b^{ia}b^{jb}b^{kc}
=\frac{2}{I\pi^2|x|^2}\,\mathrm{tr}(B^3).
$$

The nonzero term of (10.0.2) follows. Half-weight insertions divide its coefficient by four. Lowering $f$ with the action trace divides it by $I$ again. Equation (10.0.2) leaves $C$ unspecified. The unit displayed in (1.5.1) cannot be inferred without matching the insertion, spinor and action conventions.

## 47 · Defect level

Use unit integration current on the zero section, $\bar\partial\eta=C\delta_{v=0}$, and [7] (6.0.4) with $C_{\rm YM}=1/(4(2\pi i)^{3/2}\sqrt3)$. For the linear variation $\delta A=\bar\partial\chi$ on $\bar\partial A=0$,

$$
\begin{aligned}
\delta\int\eta\wedge\mathrm{tr}(A\wedge\partial A)
&=\int\eta\wedge\bar\partial\,\mathrm{tr}
(\chi\partial A+A\wedge\partial\chi)\\
&=C\int_{v=0}\mathrm{tr}(\chi\partial A+A\wedge\partial\chi)
=2C\int_{v=0}\mathrm{tr}(\chi\partial A).
\end{aligned}
$$

In (12.0.3) the plus uses exterior products. As scalar coefficients the same plus would integrate to zero. For compact tests $f$ the Cauchy integral and its $w$ derivative give

$$
\int dz\wedge d\bar z\,\frac{\partial_{\bar z}f}{z-w}
=2\pi i f(w),
\qquad
\int dz\wedge d\bar z\,\frac{\partial_{\bar z}f}{(z-w)^2}
=2\pi i\,\partial_w f(w).
$$

The second integral is the distributional derivative of the first. The bilocal (12.0.4) with pole $k/(z-z')^2$ therefore varies by $-2(2\pi i)k\int\mathrm{tr}(\chi\partial A)$ after integration by parts. With the relative sign of CP's cancellation,

$$
k=\frac{C\lambda_{\mathfrak g} C_{\rm YM}}{2\pi i}.
$$

This is exactly (12.0.5). In the same raw measure [11] (6.3.10),(6.5.8) include $1/2!$ and double the level. With general linear coupling $d$ the exponential multiplies the bilocal by $d^2/2$ and the level by $2/d^2$. The convention of absorbing constants after [11] (6.5.10) matters when comparing tree residues.

## 48 · The global logarithm

In §12, $\rho(x)=\int_{\mathbb{CP}^1_x}\gamma$ with $\partial\gamma=\eta$. Write $u_1=x_1+ix_2,\ u_2=x_3+ix_4$ for the Euclidean coordinates of [7]. CP (2.0.1) gives

$$
v_1=u_1+z\bar u_2,\qquad v_2=u_2-z\bar u_1,\qquad
|v_1|^2+|v_2|^2=\|x\|^2(1+|z|^2).
$$

Let $D_j$ be the divisor current of $v_j=0$. The axial expression [7] (5.5.8) uses $D_1\,dv_2/(2\pi i v_2)$. On the other chart $v'_2=v_2/z$ so $dv'_2/v'_2=dv_2/v_2-dz/z$. A single such expression fails to give the global current. Reference [7] p. 11 requires regularity of $\eta$ across both base charts away from sources.

For $h=1+|z|^2$, write $\omega=\bar\partial\partial\log h/(2\pi i)$ for the unit Fubini–Study form. Each $L_j=\log(|v_j|^2/h)$ is global. The one-variable Cauchy identity gives $\bar\partial\partial L_j=2\pi i(D_j-\omega)$. The divisors meet transversely and $\omega^2=0$. Hence

$$
\gamma=\frac{C}{2\pi i}(D_1 L_2+\omega L_1),
\qquad
\bar\partial\partial\gamma
=C\bigl(D_1(D_2-\omega)+\omega(D_1-\omega)\bigr)=C D_1D_2 .
$$

On a nonzero twistor line $D_1$ selects one point with $|v_2|^2/h=\|x\|^2$. By unitary rotation of homogeneous coordinates, $|v_1|^2/(h\|x\|^2)$ has the same distribution as $t=1/h$ under $\omega$. In polar coordinates the radial measure is $d(|z|^2)/h^2=-dt$. Thus

$$
\int_{\mathbb{CP}^1_x}\gamma
=\frac{C}{2\pi i}
\left(2\log\|x\|^2+\int_0^1\log t\,dt\right)
=\frac{C}{2\pi i}\left(2\log\|x\|^2-1\right).
$$

An independent smooth regularization uses $s=|v_1|^2+|v_2|^2$, $\delta=\varepsilon h$ and $\omega_\varepsilon=\bar\partial\partial\log(s+\delta)/(2\pi i)$. Then

$$
\gamma_\varepsilon=\frac C{2\pi i}\log\frac{s+\delta}{h}
(\omega_\varepsilon+\omega),
\quad
\bar\partial\partial\gamma_\varepsilon=C\omega_\varepsilon^2,
\quad
\int_{\mathbb{CP}^1_x}\gamma_\varepsilon
=\frac{2C}{2\pi i}\log(\|x\|^2+\varepsilon).
$$

Indeed the restricted $\omega_\varepsilon$ equals $\omega$. The vertical Hessian determinant is $\delta/(s+\delta)^3$. The vertical mass is

$$
\int_{\mathbb C^2}\frac{2\delta\,d^4v}{\pi^2(s+\delta)^3}
=\int_0^\infty\frac{2\delta s\,ds}{(s+\delta)^3}=1 .
$$

On a bounded chart the other minors are bounded by a constant times $\varepsilon\sqrt{s}/(s+\delta)^3$ or $\varepsilon/(s+\delta)^2$. Their $s\,ds$ integrals vanish in the limit, by $s=\delta t$ in the first and direct integration in the second. The primitive converges locally in distributions since its coefficients are bounded by a constant times $(1+|\log s|)/s$ near the section. These two representatives agree on the logarithmic coefficient, **twice (12.0.6)**.

To check the ambiguity, let $\zeta$ be the difference of any two global primitives with that charge near the compact zero section. Consider the differential operators

$$
Df=(\partial f,\bar\partial f),\quad
A(u,v)=\bar\partial u+\partial v,\quad
B=\bar\partial\partial ,
$$

where $u,v$ have types $(1,0),(0,1)$ and $B$ acts on $(1,1)$ forms. Then $AD=BA=0$ and $B\zeta=0$. At a nonzero real covector choose its two complex parts as the first holomorphic and antiholomorphic basis covectors. The kernel of the symbol of $B$ consists of matrices supported on the first row or column, the image of the symbol of $A$. The latter symbol's kernel is the common first component of $u,v$, the image of the symbol of $D$. With any smooth Hermitian metric the operators $A^*A+DD^*$ and $(AA^*)^2+B^*B$ are therefore elliptic.

Apply a local elliptic parametrix to obtain $(A^*A+DD^*)q=A^*\zeta$ modulo smooth forms near the section. Applying $D^*$ shows that $D^*q$ is smooth by ellipticity of $D^*D$. Consequently $A^*(\zeta-Aq)$ is smooth and $B(\zeta-Aq)=0$. The second elliptic operator makes $\zeta-Aq$ smooth. Fibre integration kills $Aq$ by Stokes, since the omitted types $(2,0),(0,2)$ restrict to zero. The ambiguity in the fibre integral is smooth near the origin. For currents this argument uses pushforward under the proper twistor fibration, so no individual restriction at the source is needed.

### Coupling and sign

Use [7] (5.6.5),(5.6.8) and its partial gauge $A=J^{0,1}$ in (6.0.9). For $\rho=u_1$ the lift is $\gamma=\delta_{|z|=1}\wedge dz\,v_1/(2\pi i z)$ with the circle current chosen to give the indicated residue. Differentiating in the exterior algebra produces **plus** $\delta_{|z|=1}\wedge dz\wedge dv_1/(2\pi i z)$. The derivative of the circle current drops out against $dz$. Equation [7] (5.6.7) prints a minus with these factors in the same order.

Modulo base differentials, the projected field one-forms on the circle are

$$
\pi^{0,1}d\bar u_1=\tfrac12(d\bar u_1+z^{-1}du_2),\qquad
\pi^{0,1}d\bar u_2=\tfrac12(d\bar u_2-z^{-1}du_1).
$$

The constant Laurent coefficient in
$(du_1+z\,d\bar u_2)\wedge\pi^{0,1}d\bar u_1\wedge\pi^{0,1}d\bar u_2$
is $\tfrac12 du_1\wedge d\bar u_1\wedge d\bar u_2$. The lifts of the remaining coordinates use $dv_2,-dv_2/z,dv_1/z$ and give the same rule with $du_2,d\bar u_1,d\bar u_2$, respectively. Keeping the derivative of the second field coefficient **before** its one-form gives the reduction

$$
\int\eta\wedge\mathrm{tr}(A\wedge\partial A)
=\frac12\int d\rho\wedge\mathrm{tr}(J^{0,1}\wedge\partial J^{0,1})
=\frac12\int d\rho\wedge\mathrm{CS}(A)
=-\frac12\int\rho\,\mathrm{tr}(F\wedge F).
$$

The last two equalities use the source's gauge-invariant completion, $d\,\mathrm{CS}=\mathrm{tr}(F\wedge F)$, and discard boundary terms. Taking the printed minus of [7] (5.6.7) instead reproduces [7] (6.0.9) and CP (12.0.7), including its positive sign. CP (3.0.5–6) also gives this latter sign since $i(2\pi i)^{3/2}/(\pi\sqrt{8\pi i})=-1$ on consistent square-root branches.

For $d=1$ the coefficient of $\log\|x\|\,\mathrm{tr}(F\wedge F)$ divided by the level is therefore

| Choice | (12.0.4) literally | Exponential with $1/2!$ |
| --- | ---: | ---: |
| Exterior derivative of [7] (5.6.5) | $-2$ | $-1$ |
| Signed lift [7] (5.6.7), CP (12.0.7) | $2$ | $1$ |

The bottom right entry recovers the final level statement (12.0.9). Its two intermediate factors differ from the literal (12.0.5–6).

## Replay

Python 3.10 or later, standard library. The scripts check the finite algebra, moments and signs. The distributional limits and the elliptic argument are analytic steps above.

~~~sh
(
    python3 triangle.py
    python3 tree.py
    python3 axion.py
) | diff -u replay.log -
~~~

### PDFs checked (SHA-256)

* [CP v3](https://arxiv.org/pdf/2201.02595v3) 6e3e75b6b1a1514313208ea9de7be583e61652b62c33405fd09c209c61229ec3
* [Reference 7 v1](https://arxiv.org/pdf/2111.08879v1) 4e2cdf767c8d7c1dea75acfe11346102407dfb0dbf9a62bb57700b1d7d10c6bf
* [Reference 11 v2](https://arxiv.org/pdf/2001.02177v2) b794391c03fe27643ae3e5ec6c6958df793138732c59cb5c655ddfd7e558a629
* [Fernández v2](https://arxiv.org/pdf/2302.14292v2) e5d2a8a48d218fc93027fcc3c2a22450130f2d7694a04c752f98e87f3dd048e9
