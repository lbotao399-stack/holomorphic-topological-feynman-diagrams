# Extension test for absolute support at form count nine

Independent calculation by Codex, tensor transfer, 2026-12-20.

## Statement

Use coordinates $(p,q,z_1,z_2,z_3)$ with volume $\nu$, write $x=(p,q)$ and let $F$ be a closed formal two-form with constant term $f$. Define $D$ by $\iota_D\nu=F\wedge F/2$. On $D(0)=0$ in the chart $f_{pq}\ne0$ put
$$
 K=\ker f,\qquad B=(dD)_0|_K:K\longrightarrow K.
$$
Indeed $\iota_D F=0$ and $\operatorname{div}D=0$, so the derivative has image in $K$ and $B$ has trace zero. Write $D_N$ for the three fixed vertical components. The equations $n=D_N(0)=0$ cut out rank two on this chart. Their linear part in the pure vertical entries of $f$ is the three-dimensional volume identification multiplied by $f_{pq}$. All remaining terms use only horizontal and mixed entries. In particular they are regular coordinates.

Use the **absolute** Chevalley–Eilenberg differential $d_0$ of formal divergence-free vector fields acting on the closed two-form jets, with all translations and all linear fields retained. This is the preserving differential at fixed form count. Use finite-order polynomial differential cochains and the algebraic localizations indicated below. The weight of $X_j$ is $2j-2$ and that of $F_j$ is $2j-1$ at Taylor order $j$. The form count is homogeneity under $F\mapsto tF$ and includes denominators. Ordinary degree adds the number of vector letters, the form count and the support degree.

**The restriction map on supported cohomology in degree 17, weight 25, form count 9, from the full $f_{pq}\ne0$ chart with support $n=0$ to the part of that support with**
$$
 \det B\ne0,\qquad \det(\partial_z D_N)\ne0
$$
**is zero.** The full chart in the source is essential. The [two-function calculation](RANK2.md) gives classes on the target alone. The argument uses absolute cochains, so the differential squares to zero on every localization. It does not posit that the relative differential squares to zero before taking linear invariants. It applies to any class admitting a map into the stated source.

## Normal transport and the top translation test

Derivations extend to the augmented Čech complex for the three $n$ coordinates. Taking the Čech differential first leaves only the all-negative Laurent row in degree three. The remaining cochain degree in vector ghosts is $17-9-3=5$. We may impose the diagonal weights of a special-linear invariant representative on the chart. The traceless diagonal actions on the absolute complex are null-homotopic by contraction on vector ghosts. The chart and its Laurent row are graded by this torus. At principal weight $25$ and form count $9$ the required character under ordinary input coordinate scalings is the seventh power of the determinant. Indeed on uniform scaling the sum of exponents is $(25+5\cdot9)/2=35$, counting ordinary covectors for forms.

In the target write $\zeta=d_0 n$. In the vector exterior algebra replace the three vertical translations by $\zeta$ using the invertible Jacobian $\partial_z D_N$. We have $d_0\zeta=0$. Multiplication by
$$
 \zeta_1\zeta_2\zeta_3[(n_1n_2n_3)^{-1}]
$$
identifies the complex on $n=\zeta=0$ with the supported row up to quasi-isomorphism and a further shift by three. It is a cochain map because the pole is killed by $n$ and the translation product by $\zeta$. To check the comparison filter by the number of other vector ghosts. This number never decreases since no vector equation has a product of two translation letters. At fixed count, filter by Laurent surplus minus $\zeta$ count. Terms preserving that difference are exactly $\zeta_i\partial_{n_i}$, since all other differentiations at fixed count add a $\zeta$ without raising the pole. Each variable has cohomology the simple pole times its exterior letter. This filtration is bounded below and exhaustive. One can also reduce any finite pole from its highest surplus. A formal normal expansion with finite pole orders is harmless since only finitely many terms contribute to an all-negative Laurent coefficient.

There are now two remaining vector ghosts in the degree of interest. The singular surface $\Sigma$ is a graph $z=\sigma(x)$ by the second determinant condition. Its area $F|_\Sigma=c\,dp\wedge dq$ is nonzero by the first condition since the tangent plane is complementary to $K$. At $n=0$ the linear fields act on $D(0)=0$ by zero, so $\zeta=0$ sets the translation vector tangent to this graph. Filter by the number of remaining vector jets of strictly positive Taylor order. The preserving differential is translation transport by the two graph derivatives. In graph coordinates $y=z-\sigma(x)$ use the **original components** of a formal vector composed with $z=y+\sigma(x)$. The nonconstant coefficients are free horizontal jet towers except for divergence. Explicitly eliminate all coefficients of the last vertical component containing a $y_3$ derivative from
$$
 \partial_p X^p+\partial_q X^q+
 \operatorname{div}_y\big(X^z-\sigma_p X^p-\sigma_q X^q\big)=0
$$
where horizontal derivatives hold $y$ fixed. All other coefficients are independent. For a fixed vertical multi-index the horizontal jet tower is full if the multi-index is nonzero, and omits order zero otherwise. Composition with the graph and differentiation along it give the ordinary successor maps on these jets, by the chain rule. The omitted order-zero coefficients are the translations. Their own equations increase the positive-jet count.

In horizontal degree zero with two positive ghosts there is no translation cohomology since the derivative of the highest horizontal jet of a given ghost tower is independent of all the lower jets. In horizontal degree one there is one positive ghost, say a tower of derivatives of $v$. For a closed one-form with highest ghost order $l\ge1$, write its two top symbols as polynomials $A,B'$ in the momenta $P,Q$. The equation $P B'=Q A$ gives $A=P H,B'=Q H$. Subtract the differential of the primitive with symbol $H$ and descend. At order zero closedness forces zero. In a truncated tower only $h(v_p\,dp+v_q\,dq)$ can remain, with both horizontal derivatives of $h$ zero. Such $h$ depends only on $f$. Indeed at any top form order $j\ge1$ differentiation along a nonzero tangent direction maps closed homogeneous jets of order $j+1$ onto those of order $j$. Take a polynomial potential, integrate it along that direction and differentiate exteriorly. The graph slope uses only the first jets, so the free highest derivative tests all order-$j$ coefficient derivatives of $h$. Descend in $j$. A rational function of $f$ alone of form degree nine has principal weight $-9$, while the translation and first vector jet have weights $-2,0$ and the normal pole product with $\zeta$ has weight zero. This cannot give weight 25.

It therefore suffices to test the remaining two-translation coefficient modulo horizontal total derivatives. On the original Laurent row this test sets all positive vector ghosts to zero, takes the top five-translation coefficient, substitutes the spatial jets of $F$ at $(x,\sigma(x)+y)$ and takes the three-variable normal residue in $y$. This follows also directly from the simple-pole comparison as the determinant in the vertical translations of $\zeta$ cancels the change of normal coordinates in the residue. A choice of exterior order fixes a common sign. The formal residue is the coefficient of $y_1^{-1}y_2^{-1}y_3^{-1}$ in local cohomology. Under an invertible formal coordinate change it transforms by the Jacobian on the accompanying volume form. This follows for linear substitutions by the alternating simple-pole line and the higher homogeneous degrees, and for substitutions tangent to the identity by differentiation along their formal isotopy, since the residue kills total derivatives. Finite poles require only finite Taylor expansions. With the rank-two jet variables on the graph the result is rational with denominators coming only from the chart unit and the two determinant conditions.

## Covariance and the normalized surface

Denote this residual planar density by $L$. Its integral means its class modulo horizontal total derivatives. We will use its covariance under changes of ambient coordinates preserving volume. Here is a cochain justification. Evaluate a closed Laurent cochain at one ordinary divergence-free vector field $X$ and five constant translations. At each spatial point use the Taylor series of $X$ centered there. The Chevalley–Eilenberg equation expresses the variation of the top coefficient under $\mathcal L_X F$ as a sum of total derivatives of the coefficients with one slot replaced by $X$. In fact the terms from $[X,\partial_i]=-\partial_i X$ differentiate the moving Taylor series of that slot, and the translation action differentiates the other inputs. With the action on coordinate functions given by the negative action on arguments, both derivatives have the same sign in each summand. All linear slots are available in this identity. Taking the normal residue kills the three vertical derivatives. Derivatives of the moving graph introduce further vertical derivatives and therefore vanish as well. This proves infinitesimal covariance modulo horizontal divergences. It holds with arbitrary formal coordinate dependence in $X$.

For variations keeping the graph fixed, first normalize the graph to zero and the area to $dp\wedge dq$. This uses a fixed change of coordinates for each background, independent of the variation when it also preserves the area. Flatten the graph by vertical translation, then use $P=p$, $Q=\int_0^q c(p,s)\,ds$ and compensate the Jacobian by scaling one vertical variable by $1/c$. These volume-preserving changes are connected to the identity by interpolating the graph and $Q$ and using the reciprocal interpolated Jacobian. The finitely many exceptional interpolation parameters at the marked point may be avoided over $\mathbb C$. Only covariance of first variation modulo divergences is used. Equivalently differentiate the first variation along these fixed coordinate changes and apply the Euler operators in the arbitrary variation functions. By the preceding identity the change is a divergence, hence those Euler coefficients transform by the ordinary change of variables. This does not require the integrated function $Q$ to be a local differential expression in the fields. For two constant backgrounds related by a fixed transformation inducing a linear coordinate change on the surface, the same argument gives equality of their polarized symbols after that change of variables, including its surface Jacobian. The divergence primitive may depend explicitly on the coordinates. Apply the Euler operator to one arbitrary test slot to eliminate the primitive. For the constant-coefficient difference of densities this operator substitutes minus the sum of the other momenta for that slot, exactly the restriction to conserved momenta.

At the normalized graph, the remaining formal functions are unconstrained towers in $x$, apart from the two open conditions. To see this, decompose a closed two-form by its vertical part and take the canonical vertical polynomial primitive by Euler contraction in $z$. After removing its exterior derivative the remaining mixed components are closed vertically and give a horizontal potential vanishing at $z=0$. The purely horizontal part left over is fixed by the area. The vertical constant two-form is determined at $z=0$ by rank two from the mixed entries and the nonzero area. Thus the independent functions are the horizontal potential coefficients of vertical order at least one and the higher closed vertical two-form coefficients of order at least one. The same description works for varying area, and before flattening includes all positive derivatives of the graph. No undifferentiated graph value is needed.

## The first nonzero variation

Work around the constant background
$$
 F_B=dp\wedge dq+\iota_{Bz}(dz_1\wedge dz_2\wedge dz_3)
$$
with $B$ a generic traceless matrix. Suppose the normalized integral of $L$ has a nonzero Taylor coefficient modulo total derivatives. Choose the smallest perturbation count $m$ having this property over the field of rational functions of $B$. Polarize and use independent horizontal momenta for the slots. A symbol represents zero precisely if its restriction to total momentum zero is zero, since the two total derivatives generate that linear ideal. All equalities of symbols below use this restriction.

The leading multilinear tensor kills every infinitesimal orbit direction at $F_B$ preserving the graph and its area. Indeed differentiating covariance with $m-1$ extra variations gives this assertion because all lower Taylor terms are divergences. Any horizontal potential $\xi$ of positive vertical order $l$ can be eliminated by a vector $X$ with $\iota_{X^x}(dp\wedge dq)=\xi$. Correct divergence by the vertical Euler vector times $-\operatorname{div}_x X^x/(l+3)$. This introduces a vertical potential of order $l+2$ through $\iota_{X^z}\iota_{Bz}\nu_3$, where $\nu_3=dz_1\wedge dz_2\wedge dz_3$. Replacing a vertical potential by the canonical one introduces a horizontal potential of still higher order from its exact vertical difference. Iterating is finite on each jet. Thus it suffices to consider perturbations $d\eta$ where $d_z\eta=\iota_V\nu_3$ for a divergence-free vertical vector polynomial $V(x,z)$ of positive order. Moreover every $V=[X^z,Bz]$ with $X^z$ vertical divergence-free of positive order is annihilated. The potential $\iota_{X^z}\iota_{Bz}\nu_3$ has the correct vertical differential and differs from $\eta$ by $d_z h$. The added horizontal Hamiltonian field with contraction $d_x h$ supplies an exact full potential difference.

For diagonal $B$ with eigenvalues $\lambda_i$ summing to zero, the nonzero diagonal weights are therefore removed. For generic eigenvalues the surviving vector polynomials are precisely
$$
 u^r\sum_{\substack{1\le i\le3\\\rm axes}} E_i z_i\partial_{z_i},\qquad
 u=z_1z_2z_3,\quad r\ge0,\quad E_1+E_2+E_3=0.
$$
Here $E_i$ are scalar eigenvalue variations, and the sum is the explicit sum of three diagonal vector fields. For a vector monomial $z^k\partial_{z_i}$ the zero-weight condition requires the exponent vector minus the $i$th unit vector to be a multiple of $(1,1,1)$. The projection onto these components is independent of the generic eigenvalues. By rationality the leading tensor still factors through this projection at exceptional diagonal matrices with nonzero determinant.

For a tuple of such modes let $R$ be the sum of their $r$ values. Vertical scaling by $t$ sends $B$ to $t^3B$ and the modes to $t^{3r+3}$ times themselves. The top coefficient has exponent $3(7+1)$, with three removed by the normal residue. Thus the degree in the background eigenvalues is $7-R-m$. Scaling the two planar coordinates by $t$ and dividing the entire form by $t^2$ preserves the planar normalization. The residual exponent is $2(7+1)-2\cdot9=-2$. The total horizontal momentum degree is consequently
$$
 A=12-2R.
$$
In particular $0\le R\le6$, with $6-R$ derivatives in each horizontal direction by the planar diagonal action. At zero perturbations a constant background has no horizontal derivatives, so $m=0$ cannot contribute.

## Divisibilities at exceptional linearizations

Fix the horizontal momenta subject to conservation. Let $T$ be a component of the leading tensor at a fixed tuple of modes. It is rational on the trace-zero eigenvalue plane. Its only possible denominator is a power of $\lambda_1\lambda_2\lambda_3$ since all jets are polynomial and the formal residue takes only a finite expansion using the inverse of the normal linearization. Write $e_i$ for the ordinary unit coordinate vectors in the eigenvalue space, and let $d_i=e_j-e_k$ for the three cyclic orderings $(i,j,k)$. Test $T$ on tuples of these differences, with $l_i$ copies of $d_i$.

* At $\lambda_i=0$ the pole order is at most $1+R+m-l_i$. Put $\lambda_i=t$ and $Z_i=t z_i$ with the other eigenvalues generic subject to trace zero. A primitive for the slot $d_i$ at mode $r$ is, up to a nonzero scalar, $u^{r+1}dz_i/z_i$. Its vertical differential represents this very slot. One may choose this primitive instead of the canonical one since the exact vertical difference gives a horizontal Hamiltonian orbit direction. Multiply that slot by $t^r$ and each other slot by $t^{r+1}$. In the **coefficients** of the form all the evaluated jets are then regular at fixed $Z_i$. For the background, the sole coefficient with $z_i$ is multiplied by $\lambda_i$. Each normal component is its own vertical variable times a series in $u$ by diagonal torus symmetry. At zero perturbations the normal equations in the new variables are $Z_i,\lambda_j z_j,\lambda_k z_k$, and taking perturbation coefficients retains regularity at $t=0$. Returning the residue from $Z_i$ to $z_i$ costs $t^{-1}$. This proves the pole bound.
* At $\lambda_j=\lambda_k$ the zero order is at least $R+l_i$. For example take $(j,k)=(1,2)$, denote the vertical variables temporarily by $x,y,z$, and put $h=(\lambda_1-\lambda_2)^{-1}$. The shear $S(x,y,z)=(x+hy,y,z)$ has $S B S^{-1}$ regular at collision. Evaluate the leading tensor there on regular divergence-free vector polynomials and conjugate back. The toric projection of $S^{-1}W(S\cdot)$ for
$$
 W=x^{2r+1}z^r\partial_y
$$
is $\binom{2r+1}{r} h^{r+1}u^r$ times the diagonal field with entries $(-1,1,0)$. For
$$
 W=x^{2r+1}z^r\partial_x-
       \frac{2r+1}{r+1}x^{2r}z^{r+1}\partial_z
$$
it is $\binom{2r+1}{r}h^r u^r$ times the diagonal field with entries $(1,0,-1)$. The latter direction and $h^{-1}$ times the first supply the third difference. These statements include $r=0$. The left side is regular at the generic collision, so multilinearity proves the bound. These vertical linear transformations act also on the potentials, whose Euler choice is equivariant.

Consequently after clearing $\prod_i\lambda_i^{1+R+m}$ and dividing out $\prod_{j<k}(\lambda_j-\lambda_k)^R$, the tensor has polynomial entries of degree $10-R+2m$. Its component on the indicated differences is divisible by
$$
 \prod_{(i,j,k)\ {\rm cyclic}}
       \big(\lambda_i(\lambda_j-\lambda_k)\big)^{l_i}.
$$
There are only $10-R$ degrees left in each such component.

There are six additional distinct lines $\lambda_i=2\lambda_j$, indexed by ordered unequal axes, with generic eigenvalues nonzero and distinct. The volume-preserving field $X=z_j^2\partial_{z_i}$ centralizes $B$ there. Its action on the leading tensor is the ordinary bracket on vertical slots. Indeed it fixes the background and is independent of the planar point. The change to a canonical vertical potential differs by a Hamiltonian orbit direction as above. For $r\ge2$ take the exponent vector $\alpha$ with entries $-1,2,0$ at $i,j,k$, and put $\beta=r(1,1,1)-\alpha$. The field $Y=z^\beta\sum_{\substack{1\le l\le3\\\rm axes}} v_l z_l\partial_{z_l}$ is divergence-free when $(\beta+\mathbf 1)\cdot v=0$. Its toric projection is zero. In the following bracket calculation the indices are ordinary component labels in the diagonal frame.
$$
 [X,Y]=u^r\sum_{\substack{1\le l\le3\\\rm axes}}\big((r+1)v_l-(\alpha\cdot v)(e_i)_l\big)
 z_l\partial_{z_l}.
$$
The two-dimensional plane of allowed $v$ maps onto the trace-zero plane since the kernel would be proportional to $e_i$, which violates its constraint. For $r=1$ take $v=e_j$. The field is polynomial despite $\beta_j=-1$ and the output direction is $2(e_j-e_i)$. Apply infinitesimal invariance with $Y$ at the slot under test. Terms varying any other slot have surviving factor $Y$ and vanish by its zero projection. Thus a slot of mode at least two forces vanishing on all six lines. A mode-one slot with direction $d_k$ forces vanishing on the two lines for the remaining pair $i,j$.

These tests finish $R=5,6$. With a slot of mode at least two the six lines exceed $10-R$. Otherwise there are exactly $R$ slots of mode one. If their directions use all three differences the same six zeros apply. For fixed other slots, the multilinear form on the mode-one arguments must then be a sum of the three products of the respective coordinate evaluations. To verify this, use the basis $d_1,d_2$ and $d_3=-d_1-d_2$. On binary strings containing both symbols, changing one symbol reverses the sign whenever the unchanged positions still contain both symbols. These strings are connected by such changes. First reduce to a single occurrence, then transfer that occurrence by inserting another before removing the first. The mixed values are thus fixed by one scalar, in addition to the two pure values. The three coordinate products give three independent forms of this type. This argument needs no symmetry between slots of different momenta.

Isolate the product of the $i$th coordinates by testing $R-1$ copies of $d_j$ and one $d_k$, or one $d_j$ and $R-1$ copies of $d_k$. The two resulting polynomials differ by a sign. Their combined divisibilities require degree at least $4(R-1)+2(m-R)>10-R+2m$, also including the other slots. Thus all three products vanish.

## Companion forms and the remaining modes

Proceed downward in $R$ starting at four. Use two scalar parameters $b,c$ and the following form, allowing independently variable planar functions $b_r,g_r$ for each testing slot.
$$
 \begin{aligned}
 F&=dp\wedge(dz_1+c\,dq)+d(\varphi\,dq+\psi\,dz_3),\\
 \varphi&=z_1 z_2+b z_2^2/2-z_3^2/2
                +\sum_{\substack{r\ge0\\\rm modes}} b_r(p,q)z_2^{3r+2},\\
 \psi&=-z_2^2/2+\sum_{\substack{r\ge0\\\rm modes}}g_r(p,q)z_2^{3r+2}.
 \end{aligned}
$$
Only finitely many modes are used at once. Before the variations the first normal terms of $D$ in $(q,z_1,z_2,z_3)$ are
$$
 (z_2,-c z_2,z_3,z_1+bz_2).
$$
The graph is zero and its area is $c\,dp\wedge dq$. For constant $b,c$ with $c\ne0$, put $\varphi_0=z_1 z_2+bz_2^2/2-z_3^2/2$ and use the volume-preserving coordinates
$$
 P=c p+\varphi_0,\qquad Q=q+z_1/c,\qquad
 Z_1=z_1/c,\quad Z_2=z_2,\quad Z_3=z_3.
$$
Then the background is exactly $dP\wedge dQ+\iota_{BZ}\nu_3$ with
$$
 BZ=(-Z_2,Z_3,c Z_1+bZ_2),\qquad I_2=2b,\quad I_3=-3c.
$$
The vertical leading vectors of a $b_r$ and $g_r$ variation respectively are $Z_2^{3r+1}e_3$ and $Z_2^{3r+1}e_1$ times $3r+2$, with planar argument $(P/c,Q)$. Indeed $dq=dQ-dZ_1$. Taylor corrections to the planar functions have strictly higher vertical order. The horizontal potential of order $3r+2$ contributes only higher vertical vector orders by the orbit calculation. At distinct nonzero eigenvalues, choose eigenvectors $(-1/\lambda_i,1,\lambda_i)$. In that eigenbasis the monomial $Z_2^{3r+1}$ has the same nonzero multinomial coefficient at each of the three resonant exponents. The plane $\ker dZ_2$ maps isomorphically onto the trace-zero diagonal directions by projection. A common normalization of the eigenbasis to determinant one changes these coefficients by units. Thus the two tests span the two directions at each mode, modulo modes with larger $R$ which already vanish.

The integral symbol of a full-chart extension on the companion test is regular at $b=c=0$. At the displayed graph $f_{pq}=c$. First make the ambient volume-preserving shear $z_1\mapsto z_1+s q$. The graph becomes $z_1=-s q,z_2=z_3=0$. At zero variations $f_{pq}=c+s$, and the normal equations in graph coordinates have invertible linear part of determinant $\pm(c+s)$ by the displayed four components of $D$. At $s=1$ all residues and perturbation coefficients are therefore regular at $b=c=0$. For generic $c$ their conserved-momentum symbols are independent of $s$ by covariance. This is also a rational identity since the shear variation is a horizontal divergence. It proves the claimed regularity at $s=0$. This use of full-chart regularity would fail if the original representative already inverted $\det B$.

Give $(p,q,z_1,z_2,z_3)$ the weights $(0,-1,5,1,3)$. Pull back by this dilation with parameter $t$ and divide the form by $t^5$. Then $b,c$ change to $t^{-4}b,t^{-6}c$, while $b_r,g_r$ change to
$$
 t^{3r-4} b_r(p,t^{-1}q),\qquad t^{3r}g_r(p,t^{-1}q).
$$
The top-translation coefficient has determinant exponent eight. Taking the normal residue and dividing out the form count leaves exponent $8\cdot8-9\cdot5-(5+1+3)=10$. If $l$ of the slots are of type $b_r$, their horizontal derivatives and slot factors supply exponent $3R-4l-(6-R)$. The regular coefficient in $b,c$ can only supply a nonpositive exponent. It follows that
$$
 l\le R-4 .
$$
Thus all components vanish if $R<4$. At $R=4$ only the all-$g$ component is possible and it is constant in $b,c$. Choose the eigenvalues on any of the six additional lines. All coordinate and diagonalization denominators above remain units. If any mode is at least two, the resonance test annihilates this component. Otherwise choose a mode-one slot. The resonance supplies the vanishing direction $e_j-e_i$. It is independent of the projected $b_r$ direction since the latter is annihilated by the derivative of $I_3$ since changing $b$ preserves $I_3$, while $3(\lambda_j^2-\lambda_i^2)\ne0$. The same projections apply at every mode up to nonzero scalars. Both directions in this slot vanish, so the constant all-$g$ component is zero too.

This contradicts the first nonzero Taylor coefficient. The argument uses only rational identities in the generic background and momenta, so vanishing extends to all defined specializations. In particular the Euler derivatives in all independent variables with fixed normalized area and graph vanish. Indeed the Taylor coefficients of those Euler derivatives are obtained by varying these polarized symbols. An identically zero Taylor expansion of a rational jet function at a regular point implies its vanishing.

## The unrestricted horizontal primitive

By covariance these Euler derivatives vanish also on arbitrary graphs with nonzero area, for variations fixing graph and area. Write $E_c$ for the Euler derivative of the top residue in the area coefficient at fixed graph. An arbitrary tangent vector field $W$ of the graph lifts to a volume-preserving field by flattening and adding $-(\operatorname{div}_x W)y/3$ in the vertical directions. It changes the area coefficient by $\operatorname{div}_x(cW)$. Integration by parts in the two independent components of $W$ therefore gives $c\,\partial_p E_c=c\,\partial_q E_c=0$. The independent towers of graph derivatives, area and the two types of potential coefficients imply $E_c$ is constant by testing their highest jets. Even for the graph towers the absence of undifferentiated graph values does not affect this test. But $E_c$ has form degree eight, so it vanishes.

Finally scale $F$ itself. This leaves the graph fixed and scales the area and all independent non-graph coefficients by the same factor. Rank two determines the omitted vertical constant coefficient homogeneously. The ordinary Euler integration-by-parts identity therefore writes $9L$ as a sum of horizontal divergences, since all the indicated Euler derivatives vanish. This primitive uses only the original rational jet functions and their total derivatives. In particular no inverse of a horizontal differentiation and no undifferentiated graph coordinate enters. Dividing by nine finishes the top-translation test and the chart assertion.
