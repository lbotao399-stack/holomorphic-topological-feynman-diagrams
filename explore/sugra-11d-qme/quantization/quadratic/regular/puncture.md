# The regular two-parameter frame at transverse rank three

Use the absolute jet complex, with support in the constant two-form $f=0$. Let $O$ be the first-jet open deleting the three-space component and the common-factor pencils of transverse rank at most two. On the integrable locus this leaves the transverse ranks three and four. For every positive odd $T$, principal weight $5T$ and total degree $T+12$, there is an injection
$$
 H^{T+12}_{f=0}(O)_{5T}
 \ \lhook\joinrel\longrightarrow\
 H^{T+12}(\text{regular three-square frame})_{5T}.
$$
The regular frame here keeps both first-jet coefficients $l,t$ regular. In particular no lift supported at $l=0$ or $t=0$ is required to test a class on $O$.

## A common frame for the triangle

Write $Y$ for the transverse-rank-three locus in $O$, closed there. We may impose the twenty-two normal equations of the common-factor component on the whole open by the [off-integrable contraction](../../mixed-gluing.md#the-two-restrictions-at-the-mixed-orbit). Retain this support and $f=0$ throughout. In the [three-square frame](../../odd/rank-three.md#taking-the-relative-frame-before-separating-the-translations) use
$$
      A=dz\wedge d(q+lzy+t y^2),\qquad
      q=\big((x^1)^2+(x^2)^2+(x^3)^2\big)/2.
$$
Here $t$ is the Taylor coefficient of $y^2$, half the Hessian entry. Its vanishing is the additional support for $Y$. Use $G=SL_5$, $K=SO_3\times\mathbb G_m$ with torus weights $(1,-1,-2)$ on $(x^i,y,z)$, and the full linear ghost.

The upper support triangle has terms $Y$, $O$, and $O-Y$. Pull it back to the moving frame, completing at $t=0$ in the middle term, with $l$ polynomial. The resulting lower triangle has additional support at $t=0$, regular $t$, and inverted $t$, respectively. This is the [absolute moving-frame comparison](../../mixed-support.md#a-moving-frame-for-absolute-cochains) with the affine-four family of adapted frames, as in the three-square calculation, retaining the group forms. The first vertical arrow is an isomorphism. Indeed the tangent and normal splittings extend over the entire $l$ line at $t=0$ by the semi-invariant determinant argument there. Their determinants in the formal $t$ neighborhood are therefore units. The affine fibre and formal de Rham contractions apply on each finite support neighborhood. The other two arrows are restrictions, with inversion in the last term justified by the differentiation rule. The comparison can be formed on the augmented localization complexes before passing to invariants.

The regular term can equivalently use the completion in $l,t$ together. To see this, first split off the sixteen orbit directions and use the three translations in $x$, the six horizontal constant forms and the twenty-two normal equations as [supported pairs](../../mixed-support.md#the-supported-pairs-at-the-fixed-representative). The comparison for each set of pairs works with $l,t$ regular. At $t=0$ the invertible blocks are the three-square gradient, the six horizontal wedge images in the stabilizer, and the normal map. For the horizontal images one can take the rotations and $x^i\partial_y-lz\partial_{x^i}$, using fixed projections at $l=0$. Each block has a semi-invariant determinant nonzero at $l=0$ and hence constant in $l$. The inverse is formal in $t$. The only remaining constant-form pole is the $dz\wedge dy$ coefficient.

Use the excess equal to principal weight minus degree and the two scalings $S=(2,3,1)$ and $P=(1,-1,-2)$ of the three-square frame. At fixed excess the remaining higher coefficients and exterior factors have bounded total powers. Indeed all higher forms and all vectors of Taylor order at least two have positive excess, the constant-form pole adds two per extra power, and the exterior factors of nonpositive excess form a finite list. Group forms are bounded as well. The lone regular even parameters of zero excess are $l,t$ with $(S,P)=(0,-5),(2,-4)$, respectively. Their two powers are determined by these scalings after the other factors have been chosen. This argument applies to the fixed-frame complex with the finite-dimensional group forms and their simultaneous $K$ conditions. A weight $5T$ invariant class uses $S=5T$ and total $P=0$ since the compensating scalings are determinant-one changes of frame. Equivalently grade the group forms as well by their right torus weights. Thus passage to $l$ completion adds no weight components after the pair comparison. The argument for the additional $t$ support is identical with the powers of $t$ strictly negative.

## The punctured term at its least degree

It suffices to compare the punctured term in degree $T+11$. After the sixteen orbit directions take the fourth-root cover $r^4=2t$ and the determinant-one change
$$
 x'=r^{-1}x,\qquad y'=r y+r^{-3} l z,\qquad z'=r^2 z .
$$
With $R'$ half the sum of the four primed horizontal squares,
$$
 r^2 R'=q+lzy+t y^2+l^2z^2/(4t),\qquad
 dz'\wedge dR'=A .
$$
In particular this works at $l=0$. The same normal-slice argument as for [one regular parameter](../../mixed-gluing.md#the-punctured-frame) identifies the fixed punctured complex with the fixed nondegenerate frame tensored with the de Rham variables $r,dr,l,dl$, followed by deck invariants. More explicitly, after the displayed change bring the transformed normal complement to a fixed complement by a transformation equal to the identity at zero normal coordinate. Solve for it in the complement of the nondegenerate stabilizer using the orbit derivative at each normal order. The projection of the transformed normals is invertible since they are transverse to the common-factor component. Over the $l,t$ family its determinant is a unit after inversion of $t$ by the two invertible formal chart derivatives. Including the Maurer form in the linear ghost makes the two additional tangent equations precisely the equations for $Dr,Dl$. Conversely prescribe these derivatives and undo the change to recover the constrained ghosts. This checks the comparison before taking the fixed-frame cohomology. Formal changes in normal directions require only finitely many terms on each supported coefficient. In the variable $l$ one may use polynomial coefficients at each $r$ power or their formal germs. The untransformed variables $r,l$ themselves are retained, and each fixed Taylor coefficient change uses only finitely many Laurent factors. At fixed excess the numbers and orders of the other jets are bounded after tangent elimination, as above.

Termwise integration in $l$ leaves constants. In $r$ it leaves constants and $dr/r$. The deck change $r\mapsto\mathrm i r$ gives the same disconnected reflection as in the one-parameter case. The compensated $S$ scaling has weights $5/2,5/2,5/2,5/2,0$ in the primed frame, scaling $r$ with weight $1/2$ and leaving $l$ fixed. The torus acts trivially on the cohomology of the fixed complex by insertion, or by the same compensation. The [fixed nondegenerate calculation](../../mixed-gluing.md#fixed-frame-at-a-nondegenerate-pencil) gives least degree $T+11$ with one generator $c'_T$ there. Its deck character is $(-1)^{T+1}=1$. In the simultaneous $K$-basic frame spectral sequence no positive group degree is possible at that least degree. The degree-zero frame term survives since all its higher outgoing terms have smaller fixed degree. Hence the punctured group in degree $T+11$ has precisely this generator.

Restriction from $O-Y$ is onto this line. For a direct check restrict further at $l=0$ with $r$ held constant over the Laurent field, using the inverse image of the fixed nondegenerate normal slice. The change of frame is then constant, its normal derivative is invertible and the restriction of the nondegenerate class is its nonzero fixed-frame value $c'_T$. Any deviations in $l,t$ in this last restriction are multiples of the supported normals and use only finitely many derivatives.

The upper punctured term vanishes at $T+12$ by the same nondegenerate calculation. The two exact sequences, the isomorphism on the left and the surjection just proved identify the group on $O$ with the kernel of the regular-to-punctured map in degree $T+12$. This proves the injection. Its [regular frame calculation](frame.md) retains the torus curvature.
