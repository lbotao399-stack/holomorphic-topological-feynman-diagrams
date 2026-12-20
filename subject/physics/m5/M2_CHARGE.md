# Integral M2 endpoints on the Heisenberg line

Use the [unit tensor conversion](M5_TRANSFER.md) $b^2=-\hbar(2\pi i)$ and put $\lambda_0=-b/[2(2\pi i)^2]$, the linear coefficient per unit charge. For $Q_5$ parallel M5s ordered by decreasing normal position, $(e_i)^a$ is the unit vector of sheet $i$ in the orthonormal brane metric, with $a$ a brane-space slot. The simple root is $(\alpha_i)^a=(e_i)^a-(e_{i+1})^a$. The index $i$ labels the adjacent pair, $1\le i<Q_5$.

For the Euclidean M2 segment incoming at $i$ and outgoing at $i+1$, the simple-pole charge of the [line current](M5_LINE.md) is
$$
 \begin{array}{c|c}
 \text{complex boundary plane at }z=0 & \text{charge}\\ \hline
 z_1\ \ (z_2=0)&-2\lambda_0 y\,\alpha_i\\
 z_2\ \ (z_1=0)&-2\lambda_0 x\,\alpha_i
 \end{array}
$$
The calculation uses the local linear tensor branch. Reversing the oriented charge reverses both entries. No conformal-weight condition enters.

## Integral source and chirality

Use [Martucci–Weigand (2.3)–(2.11)](https://arxiv.org/abs/1507.06999v2). In their Euclidean orientation the incoming M2 chain ends on the positively oriented curve $\Sigma$. In the notation of the tensor transfer, $H=d\beta+C$ locally away from the magnetic source. Write $\delta_\Sigma$ for the degree-four current with $\int\gamma\wedge\delta_\Sigma=\int_\Sigma\gamma$ on compact two-form tests. The potential-dependent terms of the Euclidean action at one incoming end are
$$
 S=\frac{\pi}{2}\int H\wedge *H-\pi i\int H\wedge C-\pi i\int_\Sigma\beta .
$$
In particular the electric coefficient in this action is half of $2\pi i$. Its variation, followed by $*H=iH$, gives
$$
 \delta S=\pi\int\delta\beta\wedge(-d*H+i\,dC-i\,\delta_\Sigma),\qquad
 dH=dC-\delta_\Sigma .
$$
The magnetic coefficient is exactly one. For a gauge change $\delta C=d\Lambda$, $\delta\beta=-\Lambda$, $\delta C_6=-\Lambda\wedge dC/2$ of the magnetic dual potential, the M5 Chern–Simons variation including $C_6$, the electric variation and the incoming M2 variation add to
$$
 \pi i\int\Lambda\wedge(dC-dH)+\pi i\int_\Sigma\Lambda-2\pi i\int_\Sigma\Lambda=0 .
$$
The source sign also follows from [Chu–Sezgin (27), (30)](https://arxiv.org/abs/hep-th/9710223v2) after reversing their $H$ to obtain $+dC$. The opposite endpoint contributes the negative of the incoming source, so the new term in $dH$ is $-\alpha_i\delta_\Sigma$. Compare [Henningson (2), (9), (12)](https://arxiv.org/abs/hep-th/0405056v3) for the unit pair and the length squared two. The centre has zero source.

## From the source to the current pole

Set the smooth background to zero and suppress $\alpha_i$ in the single-polarization calculation. Denote the coordinate normal to the chosen plane inside the two transverse planes by $w$. Thus $(w,\nu)=(z_2,y)$ for the first row of the table and $(w,\nu)=(z_1,x)$ for the second. Write $N$ for the four real directions $(w,z)$ in the M5, $\omega_N$ for their flat Kähler form and $\omega_\Sigma$ for the oriented area form of the boundary plane. With $r^2=|w|^2+|z|^2$ put
$$
 p=\frac{1}{4\pi^2 r^2},\qquad
 H=*_4 dp+i\,\omega_\Sigma\wedge dp .
$$
The star $*_4$ uses the complex orientation on $N$. Since $\int_{S^3_r}*_4dp=2\pi^2 r^3\,\partial_r p=-1$ and $p$ is harmonic for $r>0$,
$$
 *_6 H=iH,\qquad dH=-\delta_\Sigma .
$$
Imposing primitivity on $H$ would fail because $(\omega_N+\omega_\Sigma)\wedge\delta_\Sigma\ne0$. The scalar completion is essential.

Indeed $*_4dp=i\omega_N\wedge(\bar\partial-\partial)p$. The $(1,2)$ part of $H$ is $i(\omega_N+\omega_\Sigma)\wedge\bar\partial p$. In [Saberi–Williams Table 2, (71)–(75)](https://arxiv.org/abs/2009.07116v2) the twisted potential uses $\beta^{1,1}-(\omega_N+\omega_\Sigma)\phi^0$. Taking $\phi^0=i p$ removes precisely this $(1,2)$ part. Locally off the string choose $\beta^{2,0}=\beta^{0,2}=0$ by the holomorphic and antiholomorphic Poincaré lemmas, since $H^{3,0}=H^{0,3}=0$. Hence
$$
 \begin{aligned}
 B&=b\left[H-i(\omega_N+\omega_\Sigma)\wedge dp\right]
   =-2i b\,\omega_N\wedge\partial p\\
  &=\frac{b}{4\pi^2r^4}\,
      dw\wedge dz\wedge(\bar z\,d\bar w-\bar w\,d\bar z),\\
 \partial B&=0,\qquad \bar\partial B=-b\,\delta_\Sigma .
 \end{aligned}
$$
The correction is exact as a distribution. The source is closed under the odd action because $\ell=xz_1dz_2-yz_2dz_1$ pulls back to zero on either plane.

To fix the Ward sign use the [odd linear differential](M5_LINE.md#compact-representatives-and-their-bracket). On $h_\psi,h_\beta$ it equals $+h_\psi R_O,-h_\beta R_O$ respectively, where the subscript $\beta$ now denotes a one-form test. The dual differential on a linear test $h$ is $-(-1)^{|h|}h\,d_{\rm field}$, so the field differential on closed forms is $\bar\partial-R_O$. Crossing the degree-one Dolbeault coefficient of $B$ changes the minus to plus. For $\phi=uF+vG$ take $G=0$. With $\Omega=dz_1\wedge dz_2\wedge dz$,
$$
 \begin{aligned}
 \bar\partial F+\ell\wedge B/\Omega&=0,
 &\ell\wedge dw\wedge dz&=-\nu w\Omega,\\
 \bar\partial\left(\frac{\bar z}{r^2}\right)
 &=-\frac{w}{r^4}(\bar z\,d\bar w-\bar w\,d\bar z),
 &F&=-\frac{b\nu}{4\pi^2}\frac{\bar z}{r^2}.
 \end{aligned}
$$
The derivatives have no extra point source since $F$ is bounded by $|b\nu|/(4\pi^2 r)$ in four real dimensions. Evaluating at $z_1=z_2=0$ for $z\ne0$ and restoring the endpoint pair gives
$$
 J(z)=\frac{b\nu}{(2\pi i)^2 z}\,\alpha_i
     =-\frac{2\lambda_0\nu}{z}\,\alpha_i .
$$
A regular homogeneous solution changes no residue. The contour uses separated points and never restricts the four-dimensional delta function to the axis.

## Compact Ward test

The residue can be extracted directly from the source. Use the [transverse cutoffs](M5_LINE.md#compact-representatives-and-their-bracket) $\chi,\eta,g$. Write $B=B_\perp+D\wedge dz$ and the source $S=-b\alpha_i\delta_\Sigma=S_D\wedge dz$, with holomorphic slots displayed separately from the Dolbeault coefficients. For this calculation $\bar\partial$ acts on the coefficients. In actual differential forms this convention means
$$
 \eta=dz_1\wedge\frac{\chi_2\bar\partial\chi_1}{xz_1}
     +dz_2\wedge\frac{\chi_1\bar\partial\chi_2}{yz_2}.
$$
The ordinary Dolbeault differential on this written form gives $-\ell\wedge g$ after moving the holomorphic slot first. On $B$ there are two such slots and the sign is positive. The equations are
$$
 \bar\partial F=-\frac{\ell\wedge D}{dz_1\wedge dz_2},\qquad
 \bar\partial D=\ell\,\partial_zG+S_D,\qquad \bar\partial G=0.
$$
Since $\bar\partial\eta=g\ell$ and $\eta\wedge\ell=\bar\partial\chi\,dz_1\wedge dz_2$, direct differentiation gives
$$
 \bar\partial\left[gF+\chi\partial_zG+
 \frac{\eta\wedge D}{dz_1\wedge dz_2}\right]
 =-\frac{\eta\wedge S_D}{dz_1\wedge dz_2}.
$$
The normalized transverse integral of the bracketed expression is the compact current representative, after integrating its line test by parts. For the first plane $\int_\Sigma\eta=2\pi i/x$. Thus its line integral around the source is fixed by
$$
 \int dz\wedge\bar\partial J
 =\frac{xy}{(2\pi i)^2}\int\eta\wedge S
 =-\frac{b y}{2\pi i}\alpha_i,\qquad
 \int dz\wedge\bar\partial(1/z)=-2\pi i .
$$
The transverse integral has compact support, and the line integral is over a disk containing the insertion. The second plane exchanges $x,y$.

For an independent separated-point check, insert the profile at $z\ne0$ on the first plane, with $w=z_2$. In the transverse coefficient and with the brane factor suppressed,
$$
 gF+\frac{\eta\wedge D}{dz_1\wedge dz_2}
 =-\frac{b\bar z}{4\pi^2 x}\,
      \frac{\bar\partial\chi_1}{z_1}\wedge
      \frac{\bar\partial(\chi_2/r^2)}{w}.
$$
The second term supplies the derivative $\bar\partial_w(1/r^2)=-w\,d\bar w/r^4$ in the transverse directions. Integrating the two factors against $dz_1\wedge dz_2$ gives $-(2\pi i)^2/|z|^2$. The current normalization $-xy/(2\pi i)^2$ recovers $-by/(4\pi^2z)$ for every cutoff.

## Independent evaluation of the surface exponential

In [Drukker–Probst–Trépanier (1.1), (3.2)–(3.3), (3.10)–(3.11)](https://arxiv.org/abs/2003.12372v2), the unit chiral surface exponent is $\int_\Sigma (iB^+-\Phi\,\omega_\Sigma)$ with $\Phi$ the real scalar component selected by the plane. Here $B^+=2\pi\beta$ on the coupled chirality. The scalar identification $\phi^0=\Phi/(2\pi i)$ is consistent with their (3.14a). For area coordinate $\sigma$ on the plane its sourced expectation is
$$
 -\frac{1}{2\pi i}\int_{\mathbb R^2}
 \frac{d^2\sigma}{2\pi^2(r^2+|\sigma|^2)^2}
 =-\frac{1}{2\pi i}\frac{1}{2\pi r^2}=i p.
$$
This last check uses their propagator normalization, subject to the caveat following (3.14). The magnetic coefficient above uses the Bianchi law directly. The full chiral surface and the half electric term of the unconstrained action must not be added together.

Write $\mathcal B=b[\beta^{1,1}-(\omega_N+\omega_\Sigma)\phi^0]$ for the projected potential, so $B=\partial\mathcal B$. The unit chiral surface exponent is $(2\pi i/b)\int_\Sigma\mathcal B$. The odd variation of $\mathcal B$ is a multiple of $\ell$ modulo a gauge derivative and vanishes on pullback modulo that derivative.

For $J=\partial_z\varphi$ the [compact cutoffs](M5_LINE.md#compact-representatives-and-their-bracket) give a lift of a holomorphic line field,
$$
 F=\chi\,\partial_z\varphi,\qquad G=g\varphi,\qquad
 \mathcal B=-\eta\varphi,\qquad B=-\partial(\eta\varphi).
$$
Use holomorphic slots first, with $\bar\partial$ acting on Dolbeault coefficients. The identities $\bar\partial\eta=g\ell$ and $\ell\wedge\eta=-\bar\partial\chi\,dz_1\wedge dz_2$ yield
$$
 \bar\partial B+\partial(\ell G)=0,\qquad
 \bar\partial F+\ell\wedge B/\Omega=0 .
$$
On the $z_1$ plane only the $dz_1$ component of $\eta$ survives. Stokes gives
$$
 \int_{\Sigma}\mathcal B
 =-\frac{\varphi}{x}\int\frac{dz_1\wedge\bar\partial\chi_1}{z_1}
 =-\frac{2\pi i}{x}\varphi .
$$
For the $z_2$ plane exchange $x,y$. With $\langle\, ,\,\rangle$ the brane metric, the first plane therefore gives the following normally ordered charged factor. Its second expression uses the current level $\kappa=\hbar xy/(2\pi i)^3$.
$$
 :\exp\!\left[-\frac{(2\pi i)^2}{b x}\langle\alpha_i,\varphi\rangle\right]:
 =
 :\exp\!\left[-\frac{2\lambda_0 y}{\kappa}\langle\alpha_i,\varphi\rangle\right]: .
$$
The simple pole of $J(z)$ with $\varphi(0)$ is $\kappa/z$ in each orthonormal direction, giving exactly the sourced residue. After permuting plane labels this agrees with the pair of endpoint exponents in [Gaiotto–Rapčák (2.18), (3.28)](https://arxiv.org/abs/2012.04118v1). Their boson is $(2\pi i)^2\varphi/(bxy)$, whose derivative has level $-1/(xy)$. On the first plane the incoming endpoint on a single sheet has charge $(-1/(xy))(-y)=1/x$ in their current, in agreement with their (2.26) for one endpoint. The two families of [screening residues](screening.md) follow from these charges.

The result fixes the charged Heisenberg factor of an oriented, undressed abelian boundary. The zero mode of $\varphi$ requires an intertwiner between charge sectors. The calculation does not fix a neutral defect factor, a contour prescription or a coincident-brane operator equivalence.

Run [m2_charge.py](m2_charge.py) with Python 3 and SymPy. [Output](m2_charge.log), [PDF digests](sources.sha256). Independent calculations by Codex `tensor_transfer` and `m5_sign_audit`, 2026-12-20.
