# Absolute support on the entire open of map rank at least four

Take $T>0$ odd, principal weight $5T$, and degree $d=T+12$. In the absolute complex supported at $f=0$, the group on the first-jet open of map rank at least four injects into the **regular** mixed-frame calculation below. For the image of relative cohomology it suffices to test a single scalar complex, with no exterior factors from the frame.

Use the [scalar differential](mixed-moment.md) and the [grading table](mixed-support.md). Keep **nonnegative** powers of $a=h_{0,2}$. For the full regular frame take the subsets of $5,7,9$ with sum $h$ as before. The regular test spaces are
$$
 \sum e=4T-4+h,\qquad \sum S=5T .
$$
The image of a relative cocycle in absolute cohomology on the rank-four open vanishes if and only if its restriction to the fixed mixed frame vanishes in the scalar test
$$
 \boxed{\displaystyle
  h=0,\quad \sum e=4T-4,\quad \sum S=5T,\quad
  \#\{\mathrm{exterior\ factors}\}=2\bmod 4 .}
$$
In these tests one needs the actual cohomology class of the indicated differential. The injection does not assert surjectivity, nor does it remove the support of lower map ranks.

## The two restrictions at the mixed orbit

The [integrable pencil classification](../curvature-coupling/fourth-order/pencils/#the-filtration) leaves two orbits on this open, the nondegenerate transverse Hessian and the mixed rank-three restriction. The latter is closed there. One may impose support on the common-factor component throughout. Indeed the cohomology outside the integrable pencils is zero by filtering by $b+j$ and then linear-field ghosts as in [the moving frame](mixed-support.md#a-moving-frame-for-absolute-cochains), followed by the quadratic-vector equations. In the formal chart at the mixed orbit this support is just the $22$ regular normals $n=0$.

Use the same moving frame, completing all first-jet variables at the mixed representative and keeping support on $(f,n)$. Call the resulting complex the regular frame. In the punctured frame additionally invert $a$. Its complement with support at $a=0$ gives the mixed supported complex of [the previous calculation](mixed-support.md). In particular there are compatible exact triangles
$$
 \begin{array}{ccccc}
 \mathrm{mixed\ support}&\longrightarrow&\mathrm{rank\ four\ open}
           &\longrightarrow&\mathrm{nondegenerate\ open}\\
 \downarrow&&\downarrow&&\downarrow\\
 \mathrm{mixed\ frame\ support}&\longrightarrow&\mathrm{regular\ frame}
           &\longrightarrow&\mathrm{punctured\ frame} .
 \end{array}
$$
The arrows down are pullback to the moving frame and formal restriction. Localizations are extended by the differentiation rule. In the formal chart the nondegenerate condition on the common-factor component is precisely $a\ne0$. Thus after imposing normal support the punctured lower right is the pullback of the upper right. The left arrow is the supported frame equivalence. These triangles may be formed before taking the invariant model. For the lower row the formal frame map is taken on invariant cochains, with simultaneous horizontality for $K$ as in the moving-frame construction.

The supported pair arguments there work with only $(f,n)$ supported. The regular and punctured scalar computations therefore lose the single support shift of $a$, giving $\sum e=5T-d+8+h$. At each fixed excess and $S$ only finitely many powers of $a$ can occur after pair elimination. This applies to both the nonnegative and the Laurent computation. In particular no convergence assumption on an infinite expansion with a growing negative pole is needed.

## Fixed frame at a nondegenerate pencil

Use $A_*=dz'\wedge dR'$, with $R'$ half the sum of the four horizontal squares, and let $H$ be its stabilizer. Its identity component is $SO_4$. Use the same absolute fixed-frame comparison as for the mixed pencil. The $18$ tangent directions form ordinary formal de Rham pairs with complementary linear ghosts. The four mixed constant forms pair with their translation differentials. The six horizontal components of $f$ pair with the $D$-images of the six rotation ghosts since $(f\wedge A_*)^\sharp$ gives the horizontal skew endomorphism of the Hodge dual. The $22$ regular normals give the same quadratic-vector pairs. The support shift minus principal weight from all these residues is eight. There is no transverse coordinate.

By the [nondegenerate adjoint calculation](hessian.md) the remaining complex restricts to the exterior letters $c'_p$ of $(R')^p\partial_{z'}$ for $p\ge0$, including the vertical translation at $p=0$. These fields commute and preserve the pencil, so the restriction has zero differential and is a comparison by the remaining letter filtration. For a product of $v$ distinct powers the scaling of weight $5/2$ on each horizontal coordinate and zero on $z'$ gives $\sum p=T$. Each power has excess $4p-3$. Thus the fixed-frame degree is
$$
 T+8+3v .
$$
The disconnected component acts by $(-1)^{T+v}$.

The global nondegenerate calculation adds nonnegative frame degrees. In degree $T+11$ its restriction to the fixed frame is an isomorphism onto the single class $c'_T$. Indeed this is the lowest possible fixed-frame degree at this weight. It is invariant under the disconnected component since $T$ is odd. In the spectral sequence by frame degree the degree-one step on this invariant class is zero, and every higher outgoing step has strictly smaller fixed-frame degree. No incoming step can reach frame degree zero. In degree $T+12$ there is no class. The only possible frame degree is one, and $H^1(\mathfrak{sl}_5,\mathfrak{so}_4)=0$, since relative scalar one-cocycles vanish on brackets in the perfect Lie algebra. This agrees with the [quadratic transgression](hessian-transgression.md).

## The punctured frame

Adjoin $r$ with $r^4=2a$. The special-linear coordinate change is
$$
 x'=r^{-1}x,\qquad y'=r y+r^{-3}z,\qquad z'=r^2 z .
$$
Indeed
$$
 R'=\frac{q+zy+a y^2+z^2/(4a)}{r^2},\qquad
 dz'\wedge dR'=dz\wedge d(q+zy+a y^2).
$$
The determinant is $r^{-3}r r^2=1$. The scaling $S=(2,3,1)$ sends $a$ to $\rho^2a$ for scaling parameter $\rho$. Writing $L_a$ for the displayed transformation, the compensated action
$$
 L_a\,\operatorname{diag}(\rho^2,\rho^2,\rho^2,\rho^3,\rho)\,
 L_{\rho^2a}^{-1}
$$
has weights $5/2$ on the four horizontal coordinates and zero on $z'$. The deck transformation $r\mapsto\mathrm i r$ acts on $(x',y',z')$ by $(-\mathrm i x',\mathrm i y',-z')$, realizing the disconnected reflection.

Here are details of the coordinate comparison with supported jets. First remove the $17$ tangent formal pairs using the connection change in [the fixed representative](mixed-support.md#the-supported-pairs-at-the-fixed-representative). After transport by $L_a$ the normal complement can vary with $a$. Over the Laurent field choose a fixed $H$-stable normal complement to the orbit at $A_*$. Solve formally in $n$ for a linear transformation equal to the identity at $n=0$ which brings the transported pencil into this fixed normal complement. Use a fixed $H$-stable complement to the stabilizer for its logarithm. At each step the tangent equation has the invertible orbit derivative, and projection of $n$ to the new normal space has invertible linear part because the original $n$ was transverse to the full common-factor component. This operation respects the deck change. Only finite jets in $n$ are needed on any supported coefficient. In particular Laurent coefficients used in the normal change are of finite pole order at every step that acts on such a coefficient.

Transport the other jets by the same transformation and include its Maurer–Cartan differential in the linear ghost. The new constraint is that the first jet is $A_*$ plus a fixed normal perturbation. Its tangent differential solves for all $18$ complementary linear ghosts. The one extra coordinate compared with the previous $17$ tangent equations is $Da$. Equivalently, prescribe $a,Da$ and the transported fixed-frame jets, recover the old normal variables by the inverse normal transformation, and undo the connection change. Differentiating the inverse chart equations recovers precisely the old tangent constraints and the prescribed $Da$. Thus the punctured calculation after the cover is the fixed nondegenerate complex tensored with de Rham forms in $r$, followed by the mixed frame factors. The $r$-differential is ordinary formal Laurent differentiation. Its cohomology is spanned by the constant and $dr/r$, by termwise integration of all other powers.

At the two degrees needed the only possibilities are
$$
 \begin{array}{c|c}
 T+11 & c'_T\\
 T+12 & c'_T\,dr/r .
 \end{array}
$$
Both are invariant under the deck group. No positive mixed frame factor of degrees $5,7,9$ can enter in this range. This calculation can also be done before passing to those frame factors, since the indicated class at the least fixed-frame degree has no outgoing step to smaller fixed-frame degrees.

Restriction from the nondegenerate open is nonzero at $T+11$. To check this without assuming that arbitrary choices of complements preserve ghost number, restrict further to the fixed nondegenerate normal slice over the Laurent field with $r$ held constant. In the original mixed frame, before eliminating its tangent directions, use the slice $L_a^*(A_*+n_*)$, where $n_*$ lies in the fixed normal complement. The old tangent coordinates vanish modulo $n_*$ and the old transverse coordinate equals $a$ modulo $n_*$. The map on the normal coordinates is invertible. Hence formal substitution is defined on supported coefficients, with only finitely many powers of $n_*$ involved. On this slice the change of frame is constant in the jet differential, so the restriction of the global nondegenerate class is exactly its fixed-frame image $c'_T$. This proves that the right arrow of the triangles is surjective in degree $T+11$.

## Gluing and the relative image

In degree $T+12$ the upper right group is zero. The left arrow of the triangles is an isomorphism, and the preceding right arrow is onto. The exact sequences therefore identify the desired absolute group with
$$
 \ker\!\left(
 H^{T+12}(\mathrm{regular\ frame})
 \longrightarrow H^{T+12}(\mathrm{punctured\ frame})
 \right).
$$
Only the degree-$T+11$ comparison is needed for the injection.

For an input from the relative complex, the pulled-back representative can be chosen independent of the frame Maurer–Cartan generators. In moving variables the infinitesimal left $G$ insertion acts on the frame ghost and kills the transported jets and the combined linear ghost. The two contributions to the latter cancel by the connection change. The relative cochain is horizontal under this left action. If using the equivariant affine-bundle resolution of an open, one can evaluate its auxiliary coordinate on an equivariant section in the completed frame. At the fixed pencil choose a $K$-invariant dual vector pairing to one with the equation list, by reductive averaging. Divide it by its pairing at the nearby first jet and extend by the moving $G$ frame. This section is regular formally because the denominator has constant term one. Substitution of the section and its total differential respects both Cartan insertion and the differential. Thus even these auxiliary forms introduce no left frame ghost after horizontal restriction.

The remaining representative is a $K$-basic element of the fixed complex $B$. If it is exact there, it is also exact in the full frame complex. Indeed it is closed in the auxiliary completed complex with variables $x,u$ of [the frame comparison](mixed-support.md#the-frame-cohomology), since $\iota_x$ kills it. Projection to $x=u=0$ is a cohomology isomorphism there, by the displayed contraction of the invariant polynomial generator. Exactness in $B$ gives invariant exactness by averaging. Evaluating the completed primitive on the frame curvature and the transgression three-form then gives an actual frame primitive. The converse follows by projection to frame degree zero. This proves the stated scalar test for the relative image. Finally $2S-e$ is one modulo four for exterior factors and zero for commuting factors, giving $2\bmod4$ at the indicated degree.
