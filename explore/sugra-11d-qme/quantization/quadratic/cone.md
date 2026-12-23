# A common lift to transverse rank at most two

Use the seventh obstruction with the [common choice through six](../frame-insertion.md#one-choice-at-order-four). Delete the three-space pencils and the common-factor pencils of map rank at most two. On this open the obstruction and the two lower equations admit a **single supported lift** to $F_0=0$ and the common-factor orbit of transverse rank two and map rank three. This strengthens the [vanishing of the obstruction on the regular frame](regular/overlap.md), which by itself would only give a lift of the last class.

## The complex of equations

Let $\mathcal R\subset\mathcal A$ be the linear-basic and invariant absolute complexes, $\mathcal U$ their quotient, and $\pi$ the projection. Throughout take the same supports in each. Put
$$
       D=Q+\epsilon V_J+\epsilon^2 V_K,\qquad\epsilon^3=0
$$
with the [degrees and weights of the Bianchi calculation](regular/bianchi.md). In cochain degree $j$ take
$$
\begin{array}{c|rrrr}
     & A & B & C & P \\ \hline
 \text{complex}&\mathcal U&\mathcal U&\mathcal U&\mathcal A\\
 \text{degree}&18+j&20+j&22+j&23+j\\
 T &7&9&11&11
\end{array}
$$
where the principal weight is $5T$. For $Y=A+\epsilon B+\epsilon^2 C$ use the cone differential
$$
        (Y,P)\longmapsto(DY-\epsilon^2\pi P,-QP).
                                                        \tag{1}
$$
It squares to zero. The last two columns form a subcomplex computing $\mathcal R$ in degree $23+j$ by the exact sequence of the three complexes. Projection to $P$ gives the absolute obstruction in cohomology. The [lifted Bianchi equations](regular/bianchi.md#transfer-and-the-fifth-input), truncated after the third input, give a degree-zero cocycle. Keep the next equation available when changing this cocycle. Both [changes on the puncture](regular/overlap.md#two-classes-on-the-puncture) leave the absolute pair fixed.

## Removing the first two columns together

Use the regular three-square frame. First choose the weight-seven lift change making the class of $A$ zero by the [first test](regular/zfifth.md) and its [nonzero pairing](regular/overlap.md#the-overlap-integral).

For $i=7,9$, apply the [group operation](../frame-insertion.md#projection-to-a-group-degree) $\Delta_i$ to $A+\epsilon B$ before restriction. This gives a cocycle in the **absolute** pair through first order. Its first coefficient is exact globally with constant-form support, as in the [fifth input calculation](regular/bianchi.md#transfer-and-the-fifth-input). Subtract a full pair boundary using such a primitive. The other coefficient is now closed globally at $T=9$, of degree $13$ or $11$.

The degree-eleven group is zero. Indeed the weight-$45$ puncture is empty in cohomology. In the [translation and linear-field filtration](../origin/toric.md#lower-global-groups-at-weight-fifty-five) at most four nontranslation slots do not supply the determinant exponent $(9+w)/2>w$ with $w$ form slots. For five or more slots five translations remain, leaving at most six slots in degree eleven. At five balanced momenta the common annihilator still requires more than $w$ form slots. At six momenta use the [signed seven-wave test](../frame-insertion.md#four-and-six-inputs) for $T=9$. The ranks $29,116,39$ exhaust the three signed tensor spaces. The same argument applies in smaller degrees. For degree thirteen all further group operations of degrees five, seven and nine therefore vanish. The entire scalar group on the regular frame in degree thirteen vanishes by the [four counts at $h=8$](regular/seventh-seven.md). This applies to any such global closed second coefficient. Thus both operated pairs are exact on the regular frame.

In the [deformed comparison](regular/physical.md#the-two-coefficients-needed-on-the-regular-frame) the corrected degree-nine generator is closed. The summand containing it in the quotient has as coefficient the entire absolute complex without this generator. Its inclusion in the absolute complex is split. The degree-nine operation reads this coefficient up to a nonzero multiple. Indeed the [flat transgression argument](regular/cube.md#detection-by-group-insertions) uses the unchanged frame action, including when the jet connection varies to first order. Thus one can remove this whole summand by a pair boundary. The identical argument with the degree-seven generator then removes it as well. This use of the full operated pairs keeps the effect of changing a primitive at the preceding weight.

In this smaller quotient take **any** primitive of the first coefficient, which exists by the first test and the split high projections. Subtract its full pair boundary. Now the second coefficient alone is closed. Its degree-five coefficient has the absolute differential with just $e_3$ adjoined. It is exact at $h=6$ by the [lower ranks](regular/lower.md#finite-ranks) and [count nine](regular/seventh-nine.md), so remove it by a boundary at the second weight only. Thus it suffices to remove a closed $e_3U'$ at $T=9$. Its relative degree is $17$. Count two has zero cohomology by the [physical ranks](regular/physical.md#dimension-bound-for-the-physical-coefficient) and count six by the [all-level ranks](regular/rotation.md#coupled-ranks). The higher counts are settled below. This proves exactness of the first two columns together. Subtractions can be made before the horizontal pair comparison by lifting primitives under the filtered quasi-isomorphism. Extend each boundary to the [full truncated Bianchi equations](regular/bianchi.md#the-extra-equation), including its later terms.

## The last two columns

With the two lower coefficients removed, the absolute $P$ is exact on this frame by [the two overlap tests](regular/overlap.md) and [the three group tests](regular/seventh-seven.md). Subtract an absolute pair boundary together with the induced quotient primitive at the last two orders. Thus take $P=0$ at $T=11$ and $QC=0$ in the quotient. The next weight is retained. By the last-column comparison in (1) it suffices to show the relative connecting class of $C$ vanishes.

The two closed high generators give no connecting term. Equivalently remove the summands containing them by subtracting closed absolute cochains. In the remaining part write a lift as
$$
               e_3 U + e'_5 W_0 + e_3 e'_5 W_3 .
$$
Here the symbols are at $T=11$. The relative connecting cochain is
$$
                (s+8\Omega_s^2)U+\Omega_s^3 W_0,                \tag{2}
$$
with the [rotation and torus curvatures](regular/radial.md). No exactness of the absolute degree-seventeen coefficient of $e'_5$ is assumed. In fact $W_0$ has no count-zero words. At level $m$ its index parameter is $h=3-4m$, and at count zero the first-index sum would be $-1-2m$.

Use the [last Bianchi equation](regular/bianchi.md#keeping-the-absolute-pair-when-the-first-class-vanishes), with the two lower inputs zero. It gives $U$ starting at count six and the joint positive-level equations at $T=11,13$. Add the weight-eleven change of supported lift in [the overlap calculation](regular/overlap.md). It starts at $C$, so it does not affect the earlier columns. Choose its multiple so the [quintic test](regular/axis.md) in these equations is zero. Thus one can subtract an $e_3$ boundary to leave the count-six term of $U$ only at level zero. The count-six part of (2) is zero since $s$ kills this level, $\Omega_s$ starts at count two, and $W_0$ starts at least at four. The remaining counts of (2) are exact by the following ranks. This proves vanishing of (1) on the regular frame after the two changes of lift.

## Higher relative counts

The [index parameter](regular/pairs.md#weight-bounds-and-filtrations) for $U'$ at $T=9$ is $h=1-4m$ at radial level $m$. For (2) at $T=11$ it is $h=-3-4r$ at level $r$. Write $m=r+1$ in the latter case. Count is two modulo four. At count eighteen the sixteen nontranslation letters cost at least $50$ by the [distinct-letter bound](regular/ranks.md#finite-ranges), exceeding the upper bound $44$ at either weight. Each further letter costs at least five against growth $3/2$ of the bound. At counts ten and fourteen, $M=(2T-5+h+n)/4<0$ is excluded by the same bound or the nonnegative first-index sum. In particular for $T=11,n=10$ the first excluded level $m=8$ would have negative first-index sum. The signed lengths lie between $-20$ and $30$, with pole at most $40$, also on the adjacent spaces.

The [replay](cone.log) using the ordinary count-one increment at each level gives the following consecutive ranks at all nonzero middle spaces.
$$
\begin{array}{c|rr|rrr}
 T & n & m & \text{dimension}&\text{incoming}&\text{outgoing}\\ \hline
 9&10&0&163604&143922&19682\\
 9&10&1&6683&6271&412\\
 9&10&2&75&74&1\\
 9&14&0&7&7&0\\
 11&10&1&90315&80047&10268\\
 11&10&2&1936&1835&101\\
 11&10&3&4&4&0\\
 11&14&1&7&7&0
\end{array}
$$
Each pair of modular lower bounds exhausts the middle dimension over the rationals. Remove each count in descending radial level using the full differential of a leading primitive. Other terms either lower the level or increase the count further. Run `bash cone.sh | cmp - cone.log` from this directory.

## Descending from the regular frame

Use the two [support triangles at rank three](regular/puncture.md) on (1), with the same supports in the relative and absolute complexes. The left comparison with support on transverse rank three is an equivalence in all needed degrees. For the relative terms this is the same [affine frame calculation](../odd/rank-three.md#taking-the-relative-frame-before-separating-the-translations) with the linear basic condition. Comparisons for (1) follow by filtering by the three weights. To get injectivity in degree zero it suffices that the **lower punctured frame** has no degree $-1$ cohomology of (1).

Here are the relative degrees in that frame. Invert the last transverse Hessian parameter and use the fourth-root cover and coordinate change of the [punctured frame](regular/puncture.md#the-punctured-term-at-its-least-degree). In the relative calculation the connected torus removes the root $r$ and its differential, since $r$ has nonzero torus weight. Explicitly contract the torus connection with $Dr/r$ and evaluate at $r=1$, retaining the deck invariants. The other parameter $l$ has the ordinary affine de Rham contraction after this normalization. The remaining frame condition is basicness for $SO_3$ on the first three horizontal coordinates of the nondegenerate pencil.

Four translation residues give shift eight in degree minus principal weight. Three mixed rotation ghosts pair with their three horizontal constant forms. The three curvatures for $SO_3$ use their supported Laurent row, contributing $-3-4m$ on the invariant part. This is the [radial filtration](regular/radial.md#the-supported-curvature) with the fourth horizontal coordinate now nondegenerate. At the preserving step the fixed calculation has the exterior letters $c'_p$ of $(R')^p\partial_{z'}$ for $p\ge0$ by the [nondegenerate adjoint calculation](../mixed-gluing.md#fixed-frame-at-a-nondegenerate-pencil). Thus for $n$ distinct such indices
$$
                \sum p=T,\qquad d=T+5+3n-4m .
$$
At $d=T+11$ either $n=2$ or $n\ge6$. In the latter case the indices already sum to at least $15>T$ at all three weights. For $n=2$ the deck transformation acts by $(-1)^{T+n}=-1$. Indeed it is $(-\mathrm i x',\mathrm i y',-z')$ and fixes the $SO_3$ curvature directions $dx'^i\wedge dy'$ as well as all paired residues. Thus the relative punctured frame has zero group at $T+11$. This uses only the preserving spaces, without a claim that curvature terms vanish.

The absolute punctured frame has zero group at $T+10$ by its least-degree bound. The quotient at $T+10$ therefore vanishes as well by the relative result. These two quotient vanishings at $T=7,9$ and the relative vanishing at $T=11$ kill degree $-1$ of (1) by its filtration. The support triangles now give the required injection.

Finally let $O$ delete all three-space pencils and all common factors of transverse rank at most two. The class just tested vanishes on $O$. Enlarge $O$ by adjoining the transverse-rank-two common factors of map rank three. Off the integrable locus use the [normal contraction](../mixed-gluing.md#the-two-restrictions-at-the-mixed-orbit) in the three terms of (1). The exact support sequence on this larger open gives the stated common lift, projecting to the original absolute class.
