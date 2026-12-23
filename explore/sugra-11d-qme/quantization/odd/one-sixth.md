# Length six on the tangent conic

At principal weight twenty, on the $s-d=-6$ tangent-conic support of [the rank-one calculation](one-tangent.md), the degree-fifteen projection through $\sigma=6$ vanishes. This extends [the length-five result](one-marker.md) by one signed length. All six mixed coefficients are still regular. The result concerns this projection, not the entire rank-one group.

Use [the three-normal complex](one-depth.md) and [its local cohomology sequence](one-fourth.md#fibre-tests-for-longer-complexes). The [profile enumeration](one-sixth.py) at length six adds $12,10,4,1$ profiles with respectively $3,4,5,6$ slots. Their total costs are bounded by $9,8,7,6$ respectively. As before $M^j$ denotes the cohomology with $j$ positive fields before the three Laurent factors are inserted.

## Two and four fields

At a generic node or a smooth cubic the only possible two-field profiles are $(1,2,5)$ and $(2,2,5)$. In the first the [node bound](one-depth.md#the-height-one-test) applies with a spectator of $z$ weight at most three. In the second the cost-two slot is repeated. Write $x_i$ for the entries of the $Y_1$ column and $u_i$ for the corresponding ordinary tests. The symmetric relations $x_i u_j+x_j u_i=0$ kill every product of two entries on this quotient. By [the sharper node ideal](one-block.md#a-sharper-node-test) the surviving monomials in the two trivial-character parameters have ordinary degree at most three, and those involving a nontrivial-character parameter have at most one further factor. Thus the mixed $z$ weight is at most six. Including the ordinary test and two fields gives at most $6+4-2=8$. At a smooth point use the six mixed coordinates themselves in this argument. Hence $M^2$ has support dimension at most one. There are no three fields on these fibres.

At the tangent centre there are no five fields. For four fields use [the first mixed variation](one-fourth.md#higher-field-counts). Apart from $(1,2,2,3)$, the four fields include both cost-one columns or all three cost-two columns. With no ordinary slot, the $Z_{0,2}$ or $Z_{0,3}$ column removes every mixed factor, and the bare $z$ weight is less than ten. The only additional ordinary slot occurs at $(1,1,1,2,2)$. Both cost-one fields are present. The repeated $Z_{0,2}$ test gives the symmetric relations just used, since the other cost-one letter is already present. At most one mixed factor remains. If the weight could then reach ten, both cost-two fields have $p=0$. The $Z_{0,3}$ column removes this factor as well. At first order the other cost-two field with $p=1$ cannot enter the selected rows by its $z$ weight, and a differentiation of the ordinary quartic would repeat a field.

At $(1,2,2,3)$ four fields are also possible on the two curves. At the cusp $Z_{0,2}$ removes all mixed factors, while at the transverse conic $zS$ and $R_*\partial_z$ do so by [the transverse linear test](one-fourth.md#the-transverse-conic). All slots are occupied. Thus $M^4$ is supported at the origin. Its zeroth local cohomology is needed with the frame letter, so the $z$ weight and negative additive number before the two low excesses lie in
$$
                       10\le h\le12,\qquad 10\le W\le14 .
$$
The [four-field ranks](one-block.md#top-maps) exclude exactly this rectangle. Its higher local cohomology vanishes by support.

For positive degree two the local cohomology sequence now has only zero terms. In degree one it remains to remove $H^1_{\mathfrak m}(M^3)$ in the frame cokernel and to hit the contribution from $H^3_{\mathfrak m}(M^1)$, in the same order as [at length five](one-marker.md#the-new-fibres).

## Three fields

By the support calculation
$$
                       H^1_{\mathfrak m}(M^3)
                        = M^3[1/c_0]/\operatorname{im}M^3 ,
$$
since the [two support curves](one-quintic.md) meet $c_0=0$ only at the origin.

* For $(2,3,4)$ the required $h$ is ten or eleven, and $8\le W\le10$ before the one low excess. By [the last top-map test](one-block.md#top-maps), $M^3/c_0 M^3$ is zero at $W\ge10$ in these $h$ degrees. Indeed this is a top cokernel, also after the translation quotient. A term with denominator $c_0^r$, $r\ge1$, has numerator of weight $W+2r\ge10$. One may divide its numerator by $c_0$ repeatedly, removing the pole.
* At the cusp all other triples have a $Z_{0,l}$ with $2\le l\le5$. Its six mixed coefficients are independent. If an ordinary quartic is repeated with that field and there is no other such fully occupied degree, the symmetric relations leave at most one mixed factor, still giving weight less than ten. For a nonrepeated degree all mixed factors are removed when the remaining ordinary tests occur at already occupied cusp degrees. In detail, for three slots there is no ordinary test. For five slots the two ordinary quartics have their $Z_{0,2}$ already present and the cost-two field $Z_{0,3}$ is available. For four slots with three distinct occupied or possible degrees use [the one-test calculation](one-quintic.md#a-linear-calculation-with-one-ordinary-test), first on the $p=0$ fields. A positive power reduces the bare upper bound to seven and needs two mixed factors, excluded there. A triple of $p=0$ fields has the repeated degree occupied and another nonrepeated field available. The only profiles where the bare weight reaches ten are $(1,1,2,4),(1,2,2,3)$. The [cusp lifts](one-quintic.md#cusp-values) remove both with zero transverse component.
* On the transverse line the [repeated quintic calculation](one-quintic.md#detection-on-the-transverse-component-with-a-repeated-quintic) treats $(1,2,2,3)$, including the frame action. For all other profiles there is a current with $p=0$. With a vertical field as well, the linear rows of these two kinds detect the six transverse and nonneutral variables and the two neutral ones respectively. If the ordinary slot has repeated degree, the symmetric relations allow at most one extra factor of weight at most two. For the only case with two ordinary slots, $(1,1,1,2,2)$, both cost-two letters are occupied and eliminate every factor. The [degree checks](one-sixth.py) give strictly less than ten. For clarity, in the remaining four-slot cases with a vertical field the ordinary degree already has all its available letters present, or it is a repeated quartic with its only current present. Thus removing a factor by a different fully occupied slot creates no additional term from the ordinary one.

For a transverse triple of currents without an ordinary slot the [last-pole bound](one-fourth.md#the-remaining-pole) is $2d-14-2p>-5$, where $d$ is the sum of costs and $p$ the sum of the powers of $R_*$. The remaining cases have a quartic test with $d=7,8$ and $p=0,1$. Use the [regular quartic cycles](one-marker.md#the-extra-transverse-test) there. A current of an unrepeated degree with $p=0$ eliminates the two transverse and four nonneutral parameters. At the profile with a cusp component these regular lifts may be adjusted by the independent cusp lifts.

For the quartic test on $z^{4-j}u^a v^b w^{j-a-b}$, $a+b\le1$, the lower bound including the pole becomes
$$
                          2d-14-2p+2-2j+2a+b+e .
$$
Indeed the three current weights sum to $d-1-3p$. The quantity $e$ is the sum of the extras of [the quartic table](one-marker.md#the-extra-transverse-test), using $4,3,2$ for any linear excess $w,v,u$ with respective absolute rotation bounds $1,1,0$. Subtract two for the scaled lifts at $j\le2,\ a=1$, and omit the paired $j=3,\ a=1$ test. The [enumeration](one-sixth.log) leaves only $j=4$, first or second position, with passive absolute weight below four. These tests vanish on the neutral line and have weights of magnitude four. Thus the frame cokernel is zero by the same finite-filtration argument as at length five.

## The generic one-field calculation

It remains to remove the top local cohomology contribution. Work first in a smooth generic fibre. Use [the active splittings](one-depth.md#smooth-fibres), writing $x_i$ for the six mixed coefficients, $u_i$ for the active tests of $Y_1=R_*\partial_z$ and $v_i$ for those of $Y_2=R_*^2\partial_z$. The two operators are $X=\sum x_i\partial_{u_i}$ and $Y=\sum x_i\partial_{v_i}$. With only one species, a term of active degree $r$ after the field has been taken has mixed degree at most $r$ by the [raising-operator argument](one-fourth.md#fibre-tests-for-longer-complexes). Each remaining active test with its possible mixed factor can thus supply at most three units of $z$ weight instead of the ordinary maximum four or seven.

If both species are assigned an active slot, the two-slot calculation with a spectator of weight at most four still excludes the one-field degree. The one additional case has two active slots of the first species and one of the second. Write the one-field cochain as $\eta_1 f+\eta_2 g$ with $f$ bilinear in $u,v$ and $g$ quadratic in $u$. Mixed degree at most two is insufficient, since $-1+2+4<10$. At mixed degree $m\ge3$ first remove $f$ by the raising operator $X$ and subtract the other component of the same boundary. Now $Xg=0$ modulo the translation relation $B=N\cdot r+2M\cdot t$. Lift $Xg=Bh$. Since $h$ has mixed degree $m$ and $u$ degree one, solve $h=Xh'$ by the same raising operator. Subtract $Bh'$ to make $g$ a polynomial kernel element.

For $g$ of bidegree $(m,r)$ in $x,u$ with $Xg=0$, direct differentiation gives
$$
 r(m+1)g=
 \sum_{i<j}
 (x_i u_j-x_j u_i)
 (\partial_{x_i}\partial_{u_j}-\partial_{x_j}\partial_{u_i})g .
$$
The sum runs over distinct pairs of the six coordinates. The antisymmetric derivatives commute with $X$. Applying the identity twice expresses the quadratic $g$ as a sum of two minors times $x$ monomials of degree $m-2$. Replace one of the remaining $x_i$ in each coefficient by $v_i$. This gives a polynomial killed by $X$ and mapped to $g$ by $Y$. Thus the three-active-slot case also vanishes.

Consequently only $Y_1$ is needed. The remaining ordinary costs and the corresponding linear and quadratic excesses $f,b$ are
$$
\begin{array}{c|cc|c}
 \text{costs}&f&b&\text{maximum ordinary }z\text{ weight}\\\hline
 (1,6),(2,5),(3,4)&0&1&11\\
 (1,1,3),(1,2,2)&1&1&11\\
 (1,1,4),(1,2,3),(2,2,2)&0&2&12\\
 (1,1,1,1)&1&2&12\\
 (1,1,1,2)&0&3&13
\end{array}
$$
For a term without active tests, all mixed variables are zero in the quotient. A term with an active test is possible only for $(1,2,3),(2,2,2),(1,1,1,2)$. In each case there is precisely one active test $u_j$ and one mixed factor $x_i$. Indeed two active tests would lose at least two units in a row with maximum twelve, while one active test without a mixed factor loses at least three even in the last row. The pair must supply at least two units. If the active test has $z$ weight zero its mixed factor has weight two. The relation $x_i u_j+x_j u_i=0$ exchanges them, so one may always use an active test of $z$ weight one.

## Incoming marked tests

In the active cases mark the slot testing $zR_*\ell$, with $\ell$ linear in the horizontal $y$ coordinates. Replace it in the source by a test on $R_*^2\ell$, keeping the mixed factor and the passive data, omitting $Y_1$ and retaining the translation and frame letters. The source has degree fourteen at length five. Multiplication in the horizontal quotient is injective on the indicated directions by [the smooth calculation](one-cubic.md#linear-calculation-at-the-weighted-form). The marked degree-seven test is an ordinary spectator. The differential increasing length by one has coefficient
$$
                      1-\frac6{9+8}=\frac{11}{17}
$$
on this replacement, by perturbing the field as in [the quartic replacement](one-cubic.md#removing-the-last-profile). The horizontal weight of $R_*\ell$ is eight. In the active quotient all terms with two mixed factors vanish, so this coefficient at zero mixed parameters suffices after multiplying by $x_i$. A term retaining the marked slot of weight zero and cost four is absent from every target in the table. Thus the active classes are hit independently. Polarization gives the same surjection with repeated spectator degrees.

For the remaining classes work modulo the active subspace. Mark a quartic of horizontal degree one or two if available. Such a choice exists since the total deficit from the displayed maximum is at most two, and a deficit of two is possible only with three quartics. Otherwise mark a cost-two test, or the cost-four test in $(3,4)$. Write the marked direction as $z^k P_j$ for horizontal degree $j=1,2$ with $k>0$. In the source use $z^{k-1}R_*P_j$. The respective source costs are three, four or six, all spectator degrees. The replacement coefficient is
$$
                k\left(1-\frac6{9+2j}\right)
                        =\frac{k(3+2j)}{9+2j}\ne0.
$$
Again multiplication is injective in the horizontal quotient, now also on the quadratic quotient modulo gradients. A term retaining this marked slot cannot contribute to the passive targets. Indeed the source test has $z$ weight at most two, three or five in its respective cost, strictly below the corresponding passive minima in the table. The only derivative that contributes to this projection is therefore that of the marked test. This proves surjectivity modulo the active terms.

Finally use [the top local cohomology argument](one-marker.md#smooth-one-field-terms). More explicitly let the active submodule of $M^1$ be the inverse image of the generic active subspace. Use regular products of annihilating ordinary tests with the specified low duals, clearing normal denominators of the chosen generic products. They are preserving cycles with the full translation and frame letters. For the active sources the incoming coefficients lie in the active submodule generically. Their product-rule defects on differentiating a normal coefficient are torsion, since every such term retains the marked slot. Thus modulo torsion these sources map linearly with torsion cokernel to the active submodule. For the passive sources the analogous assertion holds after projection to the quotient by the active submodule. The top local cohomology in the three normals kills torsion and is right exact. Hence the actual incoming images cover first the image from the active submodule and then the quotient. Differentiating the Laurent representatives adds the same product-rule defects, which vanish in these respective projections. Taking the homogeneous component and passing to the frame cokernel preserves the conclusion. This exhausts degree fifteen at the new length.

Run `python3 -IB one-sixth.py | cmp - one-sixth.log` and the [matrix replay](one-block.md) here.
