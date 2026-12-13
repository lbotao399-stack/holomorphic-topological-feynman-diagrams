# Twistor type I, divisor regularity and the local mixed contact

This internal check covers the [regular twistor recursion](../../explore/twistor-type-i/twistor/README.md). It gives a second, polynomial proof of descent and a physical-coordinate calculation of the first mixed correction. Its inputs are the [flat minimal equation](../../explore/physics/anomalies/ks-exchange/minimal.md) with its Stokes identity and the [ordered exchange conventions](../../explore/physics/anomalies/ks-exchange/README.md). The equation is for integrated local contacts computed on each chart. The proof does not require the global manifold to carry the flat heat kernel.

## Conventions and a trace correction

Write $y=(z,v_1,v_2)$ and $dy=dz\,dv_1\,dv_2$. The gauge field $zX$ and Beltrami field $z^2 u$ have the divisor orders in [Costello (5.3.1), (5.3.3) and (5.3.4)](https://arxiv.org/pdf/2111.08879#page=31). Contracting the latter with $z^{-2}dy$ gives the regular two-form $\iota_u dy$. Its closure under the holomorphic differential is $\operatorname{div}u=0$. In the gauge kinetic pairing the inverse square cancels the two factors of $z$. In the disk the derivative of the gauge factors cancels between the alternating gauge orders. The sphere has two volume factors and three Beltrami factors. These checks give precisely the stripped cubic coefficients $z,z^2,z^2$, in order of increasing vector count.

For the comparison of constants, the defining weights of $\mathfrak{so}_8$ take values $\pm x_i$, $1\le i\le4$. The adjoint weights come from the exterior square, hence
$$
 \sum_{i<j}\sum_{\epsilon,\delta=\pm1}(\epsilon x_i+\delta x_j)^4
 =12\sum_i x_i^4+24\sum_{i<j}x_i^2x_j^2
 =3\left(2\sum_i x_i^2\right)^2.
$$
At $x_i=1$ the ratio is $192/64=3$. In [Appendix A, (A.0.14)](https://arxiv.org/pdf/2111.08879#page=77) the listed multiplicities give $12\cdot 2^4=192$, although the numerator printed there is $96$. Taken literally with (A.0.5) and (A.0.9), the squared unpolarized coupling would therefore be $1/[32(2\pi i)^3]$, twice the square in (A.0.15). This arithmetic caveat does not determine a conversion between heat conventions. Here the polarized open box and the closed tree, with the determinant and squared defining trace removed, are $3N/2$ and $-12\rho H^2$. So $N=1/(8\pi^3)$, $H=1/2$, $\rho=N/2$ pass the required calibration.

## Scalar shift and finite orders

Use $R$ for the final exponent of the string parameter, $m$ for the vector count and $s$ for the remaining scalar count. The coefficient of a constant scalar insertion in the flat recursion has weight $r+(3-m)/2$ for initial exponent $r$. The graph check is additive since for $o$ open edges, $c$ closed edges and $V$ vertices, $3V=2o+2c+4$. The sum of the vertex weights on an anomaly of order $r$ is $r-o+(3V-m-2c)/2=r+(4-m)/2$. This is the weight of the primitive with one fewer vector. At zero spectator count the corrected sphere coefficient is fixed by $t=-N C_A f^2 g/(12\rho)$, with $f'(0)=1/2$, $f(0)=1$, $g'(0)=g(0)=H$ in the dimensionless scalar. Hence $t'(0)=2t(0)$ as required. At positive count the change of primitive is allowed by [the flat polynomial exactness proof](../../explore/physics/anomalies/ks-exchange/koszul.md). The scalar insertion map needed there is surjective even after imposing total momentum. Eliminate an odd slot and symmetrize after adjoining a constant slot. On a monomial using $j$ differentiated scalar slots among $s+1$, its zero-momentum evaluation returns the fraction $(s+2-j)/(s+2)$ of the monomial. This is nonzero, allowing the required rescaling before averaging the anchor.

If $h$ slots are differentiated in the background $1-z^{-2}$ and carry $d$ derivatives in total, resummation contributes $z^{2(R+h)+3-m}$ and the differentiated slots $z^{-2h-d}$. Of the total $3(R+1)-2m-3s$ derivatives, the number pointing along $dz$ exceeds the number of corresponding vector components by $R+1-m-s$ by diagonal determinant-one covariance. Consequently $h\le d\le R+1-s$ and the resulting power is at least $R+2-m+s$. This is nonnegative for each allowed sector. The rational substitution is made after resummation, retaining all derivatives of coefficients in integration by parts. It is an identity on a punctured chart followed by polynomial continuation. It never differentiates a meromorphic extension as a distribution on a divisor.

## Algebraic detection of the highest symbol

Here is a check independent of arguments with oscillatory fields. Work with polynomial coefficients in $z,v_1,v_2$, allowing $z^{-1}$ only on the overlap. Give the three odd slots independent momenta $p_i$ and at the vector slots attach polarizations $u_i$. Filter by momentum degree. An integrated transverse relation is the sum of images of the commuting operators
$$
 B_a=\sum_{i=1}^3 p_{i,a}+\partial_{y_a},\qquad
 F_i=p_i(u_i)
$$
for the three directions $a$ and the vector slots $i$. The coefficient derivative in $B_a$ is essential. The other terms of the two displays act by multiplication. Terms containing derivatives of a divergence are covered by multiplying $F_i$ by the corresponding monomials in $p_i$.

The degree-one symbols form a regular sequence. Eliminate $p_3$ with the three sums first, then apply the pairwise coprime leading monomials in the [flat proof](../../explore/physics/anomalies/ks-exchange/koszul.md#leading-monomials-regularity-and-radicality). That proof also makes the balanced transverse ideal prime. Both facts persist after adjoining the coefficient variables and localizing at $z$. To check the induced filtration, suppose a relation uses primitives of degree $n$ but the degree $n+1$ terms cancel. Those top primitives form a syzygy of the symbols. They are a sum of pair syzygies by the Koszul complex of the regular sequence. Explicitly, reduce the last coefficient modulo all preceding symbols. The last symbol is a non-zero-divisor there, so that coefficient lies in the preceding ideal. Subtract pair syzygies to remove it and repeat. Replace each symbol pair by its operator pair. The operators commute, so subtracting these pairs changes no relation and removes degree $n$ from its primitives. The procedure respects the multidegree in each polarization by taking homogeneous parts. Descending proves that the associated graded ideal is exactly the balanced transverse ideal.

Thus a top symbol can be tested on balanced transverse waves without a topological assumption on the overlap. A polynomial class zero after inverting $z$ is zero before inverting $z$. Indeed its leading symbol vanishes after localization, hence already over polynomial coefficients since the symbol quotient is a complex vector space tensored with that coefficient ring. Lift the vanishing by polynomial relations, lower the order and repeat.

## Descent on both patches

The overlap is $\mathbb C^*\times\mathbb C^2$. There is no need for a single-valued primitive of $dz/z$. Let $P(z,v)=(-1/z,v/z)$, with Jacobian $J=DP$ of determinant $z^{-4}$. Gauge and vector fields transform as $X'=-z^2X$, $u'=z^4Ju$. In particular divergence transforms by the factor $z^4$. The transition back uses the inverse map. The square of $P$ in the common coordinate convention is the fibre symmetry $-I$.

For the discrepancy at $s=0$, the highest balanced symbol is invariant under fibre shifts, including shears, and the determinant-one fibre group. On a generic frame $e=dz,k,l$ these act transitively at fixed $\Pi=\det(e,k,l)$, so the scalar coefficients only use $z,\Pi$. Each vector pairs with $e$ or the next momentum, since its own momentum annihilates it. Let $j$ of them use $e$. The base and fibre dilation character $(\alpha/\beta^2)^R$ forces $z^{R+2-j}\Pi^{R+1-m}$ as coefficient. This is a test in a frame and permits a negative power for the primary sphere. Alternation of the odd slots forces $R+1-m+j$ even. For the sphere exchange two labels in the same subset of pairings. This preserves the subset, reverses the cyclic order and changes the sign of each of the $3-j$ momentum pairings. For the disk exchange the two gauge labels, gaining the sign $(-1)^{1-j}$ from the vector pairing. For three gauge labels the color cubic alone is alternating. A single gauge label has no invariant.

On pulling back this symbol the sign is $(-1)^{R+2-j+3-m}=1$. All powers from the linearized map cancel by the dilation character. But the discrepancy is odd under $P$, so has zero top symbol. The preceding algebraic test applies at each lower order since the discrepancy class retains its symmetries. This proves agreement in the integrated transverse quotient.

There is a stronger regularity statement at the density level. Each transformed field has a factor of at least $z^2$. The operators $\partial_{z'}=z^2\partial_z+zv\cdot\partial_v$ and $\partial_{v'_i}=z\partial_{v_i}$ each raise that lower bound by one, including when they differentiate earlier Jacobian factors. For a monomial with $d$ background derivatives the opposite chart valuation is therefore at least
$$
 -4-(2R+3-m-d)+6+3(R+1)-2m-d=R+2-m\ge0.
$$
The monomial extends to a polynomial through the opposite divisor before any integrations by parts. The average with its pullback, applied to a fibre-invariant density, is a single global density. The preceding localization argument proves that averaging preserves each integrated transverse class through the divisor. No partition of unity or global potential for a closed two-form is involved. This verifies global descent of primary interaction densities. It leaves the global auxiliary scalar action and nonzero-length propagators outside the claim.

## Direct mixed calculation

Run `python -B 2026-12-13-twistor-type-i.py` in this directory with SymPy. The [independent program](2026-12-13-twistor-type-i.py) uses ordinary product derivatives in $z$ and moves derivatives off one gauge slot by the formal adjoint. It does not call the moving-source evaluation.

Take independent wave covectors $k,l,p$, their coordinate frame, arbitrary $e=ak+bl+cp$, and the two vector polarizations dual to each of the two complementary directions for $k,l$. Use $q$ for the undifferentiated fourth slot after integration by parts. In the box start with balanced unconstrained momenta. For each cyclic placement let $s_i$ be the four cumulative momenta. For a disk in position $j$, the four columns $2s_i-s_{j-1}-s_j$ are its corner factors. The joint simplex matrix of these columns is $(I+\mathbf1\mathbf1^{\mathsf T})/20$. Summation of the 24 orders and division by $8\cdot6$ gives $-l k^{\mathsf T}/6$ with the common determinant removed, retaining the divergences. In units of $N/2$, $NH^2 C_A$ contributes a factor three. For a wave at $k$ define the derivative on its amplitude by $D_k=k+e\partial_z$. With vector polarizations $u,v$ the resulting mixed box is exactly
$$
 -\frac z2\det\big(D_k v(D_k)z^2,\ D_l u(D_l)z^2,\ D_p z\big).
$$
The two second derivatives incorporate the differentiations of the vertex coefficients and of the waves.

For the sphere tree, first move derivatives off the third vector onto the two remaining waves with coefficient $z^{4-d}$. If the resulting covector is $L_d$ for the tensor $S_d$ in the [mixed calculation](../../explore/twistor-type-i/twistor/README.md#the-first-moving-mixed-correction), its outgoing current is $D_{k+l}\times L_d$. The ordinary disk then gives
$$
 \frac14 (k+l+2p+e\partial_z)\cdot\big[z^2(D_{k+l}\times L_d)\big].
$$
For the two open sewings start at the end with the gauge wave $p$. At the vector $u$ the outgoing ordinary and corrected disk factors, stripped of constants, are $-u(z^2(k+2p)+2ze)$ and $z^2u(e)\det(e,k,p)$. Differentiate these factors on the other end before moving the derivative off $q$. The two assignments to $p$ have signs $-,+$. Finally sew the primary sphere current $D_{k+l}\times[z^2(u\times v)]$ to the corrected disk.

With $A$ the disk coefficient in units of $\lambda N/2$ and $C,D$ the relative coefficients of $z^3S_1,z^2S_2$, the 20 nonzero coefficient equations have reduced augmented matrix for residuals $C,D,A,1$
$$
 \begin{pmatrix}1&-1/3&0&-2/3\\0&0&1&-1/2\end{pmatrix}.
$$
Thus the disk coefficient is $\lambda N/4$, and $3C-D=2$. Direct differentiation of $z^4Ju$ gives the matrix correction $(3u\otimes e-u(e)I)/z$ in the conjugated derivative. In a triple commutator trace the identity summand vanishes. Pullback on the column of coefficients $1,C,D$ is consequently
$$
 \begin{pmatrix}1&0&0\\3&-1&0\\9&-6&1\end{pmatrix}.
$$
Its fixed condition $C=3/2$ gives $D=5/2$. The redundancy can also be seen without the chart map. Give the sphere coefficient an incoming momentum $he$. On transverse labels with $k+l+r=-he$, replacing $v(r)$ by $-v(k)-h v(e)$ and $w(l)$ by $-w(k)-h w(e)$ in the cyclic sum for $S_1$ gives $S_1=-h S_2$. Hence integrated $z^3S_1$ equals $-3z^2 S_2$. The fixed representative and $(C,D)=(0,-2)$ give the same class, as both calculations require.
