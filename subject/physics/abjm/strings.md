# Fundamental strings at the poles and the equator

**[P+C]** Consider a fundamental string on a totally geodesic
$\mathrm{AdS}_2$ in the [massive AJTZ background](periods.md),
with constant internal position. The supersymmetric loci are
the two polar two-spheres. There is a second stationary possibility,
the equatorial $T^{1,1}$ orbit, with no preserved supercharge.
All squared masses below are in units of the local worldsheet
radius.

## Stationary strings

With $y=x/x_+$ and $s=x_+^4\in(0,1)$, the squared local AdS
radius $H=e^{2A}/4$ obeys

$$
 \frac{H^2}{L^4}=1-\frac{s(1-y^2)^2}{3(1-s y^2)},\qquad
 \frac{d}{dy}\frac{H^2}{L^4}
 =\frac{2s y(1-y^2)(2-s-s y^2)}{3(1-s y^2)^2}.
$$

The NS three-form is internal, so its contraction with the
two tangents vanishes. The metric equation requires $dH=0$,
giving just $y=\pm1,0$. For the corresponding circular disks
the [renormalized classical actions](free_energy.md) are

$$
 -S_{\rm pole}=\frac{L^2}{l_s^2},\qquad
 -S_{\rm equator}=\frac{L^2}{l_s^2}\sqrt{1-s/3}.
$$

Only the former matches the exponential scale at the
[matrix endpoint](saddle.md).

For the Lorentzian string let $\gamma_{01}$ be the product of
the two orthonormal tangent gamma matrices. The fundamental
string projection with orientation $\sigma=\pm1$ is
$\Gamma_{01}\Gamma_{11}\epsilon=\sigma\epsilon$
([Kim, §IV](https://arxiv.org/abs/1304.7660)).
Thus the two IIA spinors of opposite chirality have opposite
$\Gamma_{01}$ eigenvalues. In the [AJTZ spinor decomposition](static.md)
the two positive internal columns of each spinor have Gram
determinant, after dividing out the norm,

$$
 1-\cos^2(2t)\cos^2(2\psi)=-C_{t,\psi}.
$$

It is strictly positive in the interior. Both projections would
then apply separately to the same independent spacetime spinors,
forcing them to vanish. At $y=\pm1$ the second column equals
$-iy$ times the first for each IIA spinor. For the positive
four-dimensional chirality the only equations are

$$
 \gamma_{01}(\zeta^1_+\mp i y\zeta^2_+)
 =\pm\sigma(\zeta^1_+\mp i y\zeta^2_+),
 \qquad
 \zeta^2_+=i y\sigma\gamma_{01}\zeta^1_+ .
$$

The opposite chirality is the conjugate. This holds along
the whole plane since its tangent volume is parallel and
anticommutes with the tangent gamma matrices in the Killing
spinor equation. There are four real supercharges. Reversing
both the pole and the orientation preserves the same four.

## Bosons

The two normal directions in unit $\mathrm{AdS}_4$ have
$m_B^2=2$ by the two tangent sectional curvatures $-1$ and
vanishing second fundamental form. For the other six directions,
divide the internal metric by $H$. Its radial inverse is

$$
 g^{yy}=\frac{(1-y^2)(3-s-2s y^2)}{3(1-s y^2)}.
$$

The dimensionless radial distance $u$ from the north pole has
$du=-dy/\sqrt{g^{yy}}$. The area density on the unit plane
for small variations is $H(u)$ times the induced graph volume
in this divided metric. At a critical point the internal mass
matrix is the Hessian of $H$ divided by $H$. The pullback
of a constant two-form at quadratic order is a boundary term.

At a pole take $u$ from that pole. Since
$(1-y^2)/u^2\to1$, the first change in the tension is quartic,

$$
 \lim_{u\to0}\frac{H/L^2-1}{u^4}=-\frac{s}{6(1-s)} .
$$

Thus all six internal masses vanish. At the equator the five
orbit directions remain massless and the radial eigenvalue is

$$
 m_B^2=\left.\frac{g^{yy}H''(y)}{H}\right|_{y=0}
 =\frac{s(2-s)}3 .
 \tag{1}
$$

## Fermions

Use the quadratic Green–Schwarz derivative of
[Wulff (2.3)–(2.5)](https://arxiv.org/abs/1304.6422)
with the **massive** IIA bispinor of
[Wulff (3.3)](https://arxiv.org/abs/1706.02118).
The former explicitly sets the Romans mass to zero in Appendix C.
In the quadratic derivative one needs the dimension-one
torsion (C.9)–(C.12). On a bosonic background the scalar in
that torsion is $e^\Phi F_0$ in massive IIA. There is no
pullback of the internal NS torsion, and the mixed spin
connection vanishes at a critical point.

Use three oriented orthonormal areas in the order of the two
spheres and the radial circle plane $Z=i z\wedge\bar z/2$
of AJTZ (5.12), taking limits at a collapsed sphere.
Write the components of $\sqrt H e^\Phi F$ as $f_0$, the
triple $(f_1,f_2,f_3)$ for the two-form, $(f_{12},f_{13},f_{23})$
for the internal four-form and $f_6$ for the internal volume.
The external four-form has component $-f_6$ with
$\Gamma_{11}=\Gamma^{0123456789}$, $\epsilon_{0123456789}=1$
and mostly plus signature, by (C.13).

For the signed pole slope $p=\psi_1$ with $p^2=3s$, set
$b=H/L^2$ and $U_i=2C_{t,\psi}/w_i$.
Use $\sqrt H e^\Phi c e^{-4A}=\cos(2\psi)/(2\sqrt{1+3s y^4})$
and $\cos(2t)\cos(2\psi)=y/b$.
[AJTZ (A.12)](https://arxiv.org/abs/1007.2451) gives

$$
\begin{aligned}
 \frac{f_0}{\sqrt H e^\Phi c e^{-4A}}&=-2p b^2,\\
 \frac{(f_1,f_2,f_3)}{\sqrt H e^\Phi c e^{-4A}}&=
 \left(2b\frac{1+U_1}{y},-2b\frac{1+U_2}{y},2(3+U_1+U_2)\right),\\
 \frac{(f_{12},f_{13},f_{23})}{\sqrt H e^\Phi c e^{-4A}}&=
 \left(-2p b^2(1+U_1+U_2),2p y b(3+U_2),-2p y b(3+U_1)\right),\\
 \frac{f_6}{\sqrt H e^\Phi c e^{-4A}}&=6 .
\end{aligned}
$$

At the north pole the eight components are

$$
 \frac1{\sqrt{1+p^2}}\big(-p,\ 1,1,1,\ p,p,-3p,\ 3\big).
$$

At the south pole exchange $f_{13}$ and $f_{23}$. At the
equator, writing $d=(1-s)\sqrt{1-s/3}$, they are

$$
 \big(-p(1-s/3),\ d,d,1,\ p(1-s/3),0,0,\ 3\big).
$$

Split the dimensionless bispinor into the part $A$ commuting
with the tangent gamma matrices and the part $B$ anticommuting
with them. The first is the scalar plus the internal four-form.
The second is the internal two-form times $\Gamma_{11}$ plus
the external four-form. The tangent contraction with factor
$1/8$ gives $(A-B)/4$. Moving the Dirac operator past this
matrix reverses the sign on $B$. Since the two parts commute,
the mass square is $(A^2-B^2)/16$.

Let $i\sigma_i$, $\sigma_i=\pm1$, be the eigenvalues of the
three internal Clifford areas. Their commuting projections
leave two spinor components per triple after kappa fixing.
The identity $\Gamma^{0123}=-\Gamma_{11}\Gamma^{456789}$ gives

$$
\begin{aligned}
 16m_F^2={}&(f_0-f_{12}\sigma_1\sigma_2
           -f_{13}\sigma_1\sigma_3-f_{23}\sigma_2\sigma_3)^2\\
 &+(f_1\sigma_1+f_2\sigma_2+f_3\sigma_3
                       -f_6\sigma_1\sigma_2\sigma_3)^2 .
\end{aligned}
$$

At a pole equal signs give zero twice. For the other six
triples the two squares are $16p^2/(1+p^2)$ and $16/(1+p^2)$.
The entire quadratic mass spectrum of the ABJM straight string
([Aguilera-Damia, Correa and Silva, §2.2](https://arxiv.org/abs/1412.4084))
therefore persists despite the Romans mass.

At the equator opposite first signs give $m_F^2=1$ four
times. Equal first signs give each of

$$
 \frac{3s(1-s/3)^2+(d\pm1)^2}{4}
$$

twice. Since $3s(1-s/3)^2+d^2=1+s(2-s)/3$, the sum over
the eight fermion squared masses minus the sum over the eight
boson squared masses is two at all three loci. These are local
quadratic operators. The choice of boundary conditions, zero
modes and determinant phases is additional data.

[Interpolating string](string_flow.md) ·
[Integrability tests](pulsating.md) ·
[Clifford replay](worldsheet.py) · [Results](worldsheet.log)
