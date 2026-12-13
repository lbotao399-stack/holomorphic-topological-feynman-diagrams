# Testing arbitrary component boundaries on products of surfaces

The [compact calibration](compact.md) can use the [component classification](../even-weights/engineering.md), provided the chart comparison holds for a family of compact tests. The only term to control is a tree boundary. Varying the elliptic potential at zero amplitude and taking a combination of three product metrics removes that boundary, including all antiholomorphic and real derivatives. The same conclusion follows from four products with flat replacements.

## Sufficient comparison

Keep the physical hypotheses, differentiability and chart compatibility of [the compact theorem](compact.md#comparison-theorem-and-hypotheses), with one change to the twisted input. Allow **one fixed** translation-invariant $SU(5)$-invariant component cocycle of mass eight and charge zero at nonzero cubic coupling, with the same normalizations on the tested family. Its local Euler derivative on arbitrary compactly supported variations in the elliptic potential component must give the pulled-back first variation on every adapted chart. These derivatives must represent the global linear first variation, so their pairing with a global test by a partition of unity has the required integral. Equality modulo local total derivatives suffices. In particular the comparison holds in the normal charts used below. As in the compact theorem there can be no independent global correction to the first variation missed by chart tests.

Take two K3 surfaces $A,B$ and the same flat elliptic curve and circle throughout. It suffices to include the three metrics obtained by multiplying the surface metrics by $r^2,r^{-2}$ respectively, for $r=1,2,1/2$. Then the coefficient of the [unit class](../README.md#the-flat-fourth-chern-form) is still $a\beta/24$ with the physical conventions of the compact theorem. This gives a criterion on an identification. It does not construct an interacting transfer.

Indeed write the twisted cocycle as the unit representative times its scalar plus $QH$ modulo local total derivatives. Here $Q$ includes the component differential. The classification gives a translation-invariant primitive $H$ of mass $15/2$ and charge $-5$, allowed to use all component contractions. Take its $SU(5)$-invariant part by averaging. Only a finite part of its formal jet expression will be tested at any center. No global primitive will be used.

## Normal charts

Use [the coordinates of the compact theorem](compact.md#from-kähler-coordinates-to-an-integrable-walker-field) separately on each surface. At a chosen point start with holomorphic volume coordinates $w$ centered there, with mixed Hessian of the potential $\phi$ equal to the identity at the point and of determinant one throughout. In Taylor series treat $w,y=\bar w$ independently. Subtract pure terms of the potential and choose new holomorphic coordinates
$$
  W^i=\partial_{y_i}\phi(w,0),\qquad Y=\overline W.
$$
Their Jacobian is the mixed Hessian at $(w,0)$ and has determinant one and constant term the identity. In the new coordinates the potential equals $W\cdot Y$ plus terms with at least two factors of each of $W,Y$. Indeed its first $Y$ derivative at $Y=0$ is $W$ by construction, and conjugation gives the other identity.

Only finite Taylor orders are needed. For smooth potentials use the formal changes just described through degree twelve. To realize such a change, truncate the holomorphic coordinate map and in its target coordinates correct its determinant by integrating the reciprocal Jacobian, composed with the inverse, in the last coordinate, fixing the other coordinate. Since the determinant agrees with one through degree eleven this preserves the chosen jet. Pure terms are removable by a Kähler gauge through the same order.

Relabel these coordinates $w,y$ and set $z=\partial_y\phi$. Then $z=w$ modulo terms with at least two $w$ factors. In $(z,y)$ the symmetric Walker field $X=\partial_y^2\phi$ has at least two $z$ factors through all orders used here. In particular at the chosen point
$$
 \partial_y^k X=0,\qquad
 \partial_y^k\partial_z X=0
$$
for the requisite derivatives at fixed $z$. This includes $\partial_y^2 X$ and $\partial_y\partial_z X$. The product charts have no mixed coefficients or mixed jets between the two surfaces. All derivatives in the elliptic and real directions vanish on $X$.

## Linearizing the tree boundary

Take the [density coordinates](../density.md#the-kernel-of-restriction) and include the antiholomorphic and real differentials. At zero amplitude the background with $X^i=X^{ij}dy_j$, $\rho=1$ and all potentials zero is on shell. For an arbitrary scalar test function $c$ supported in the chart vary only
$$
 \delta\gamma=c\,dz^5\wedge dy_5\wedge dt .
$$
Since the fifth row of $X$ vanishes, $\delta\beta'=\delta(\beta+X^a\gamma_a)=0$. In the unshifted scalar equation a term with $X^aX^b\delta F_{ab}$ is zero since every nonzero $\delta F$ has index five. The cubic term in the shifted scalar equation and the two-form square in the vector equation have zero derivative at zero potential. The density equation has no such variation. In the Lie derivative of the potential the index action uses $\partial X^5=0$. The real differential repeats $dt$. Thus only the variation of the potential equation enters, with components in $\gamma^{2;1}$ given up to the common form-order sign by
$$
 H_j c,\qquad H_j=\partial_{y_j}|_z+X^{ij}\partial_{z^i},\qquad 1\le j\le4.
$$
This is the horizontal derivative in the integrability convention of the compact theorem. Only the facts that the coefficient of $\partial_z$ vanishes at the center and its divergence is zero are used below.

In $\delta(QH)$ the term differentiating the first derivative of $H$ vanishes since every jet of the equations is zero. After taking Euler derivatives of $H$ the only remaining expression is
$$
 \int\sum_{j=1}^4 P^j H_j c,
$$
where $P^j$ includes the fixed signs and is the coefficient from varying the corresponding potential component in $H$. The component has mass $-1+3/2=1/2$, so $P^j$ has mass seven. The only surviving field in it is $X^{1;0}$ of mass zero. Thus after expanding derivatives, every nonconstant monomial uses seven derivatives of these fields in total. A derivative in the real direction annihilates the background.

The volume is constant in these coordinates. Integration by parts gives the scalar Euler coefficient $-\sum_j H_jP^j$ since $\partial_{z^i}X^{ij}=0$. At the center this reduces to $-\sum_j\partial_{y_j}P^j$. Each surviving monomial uses eight derivatives, at least one antiholomorphic. **Every factor must carry at least two holomorphic derivatives** by normality. Therefore at most three $X$ factors occur. This argument works on the local Euler derivative of the formal identity. Arbitrarily high field powers in a primitive cannot affect it.

## Why mixed products vanish

The Euler coefficient after dividing by the fixed volume and testing the elliptic direction is a scalar under independent $U(2)$ rotations of both surfaces. Each such rotation can be compensated on the elliptic direction by the inverse determinant, giving an element of $SU(5)$. The product $dz^5\wedge dy_5$ is unchanged. This accounts also for any contractions in $H$ using five-index alternating tensors.

With at most three factors, a monomial involving both surfaces contains exactly one factor from at least one surface. At that surface denote its numbers of holomorphic and antiholomorphic derivatives by $j,k$. It carries $j$ lower indices and $k+2$ upper ones, since the two indices of $X$ are upper and antiholomorphic derivatives transform as upper indices. The scalar rotation forces $j=k+2$. Every scalar contraction therefore pairs these indices, but pairing any holomorphic index with either index of $X$ gives zero by symmetry and divergence freedom.

Equivalently, identify the doublet and its dual as $SU(2)$ representations using the alternating form. The first $j$ derivatives and the two indices of $X$ give the symmetric power of order $j+2$. Indeed each pair of indices within its own group is symmetric and the skew contractions between groups vanish by divergence. The other $k$ derivatives give the symmetric power of order $k$. An invariant would require $j+2=k$, inconsistent with $j=k+2$. Thus no mixed scalar survives. This uses only a necessary symmetry of the jets and also covers curved backgrounds with further relations on higher derivatives.

## Eliminating the single-surface terms

For a surface length rescaling $r$ take $\phi_r=r^2\phi$ with normalized coordinates $w_r=rw,\ y_r=ry$. Then $z_r=rz$ and $X_r(z_r,y_r)=X(z,y)$. A derivative on that surface contributes $r^{-1}$, and derivatives on the reciprocally rescaled second surface contribute $r$. The product volume is unchanged. The local Euler coefficient of the boundary therefore has only the two powers $r^{-8}$ and $r^8$. One can make the normal choices at each point first and use the corresponding rescaled charts there. Neither of the two terms needs its own global primitive.

For the pairing $I(r)$ with the elliptic variation take
$$
 \frac{65537 I(1)-256 I(2)-256 I(1/2)}{65025}.
$$
The coefficients sum to one and annihilate both powers pointwise. The resulting integral is unchanged on the unit vertex, since its [characteristic integral](compact.md#from-kähler-coordinates-to-an-integrable-walker-field) is independent of both lengths. It is likewise unchanged on the physical side, where the first variation along the parallel potential is $a\beta/24$ times that integral. This proves the assertion.

Alternatively suppose the comparison holds on the four products obtained by independently replacing $A,B$ by flat complex tori of the same respective volumes. Subtract each product with one replacement and add back the one with both replacements. In normalized product charts all jets of a replaced factor vanish. A term involving only the other factor is independent of this replacement and cancels after integration. The unit current has the original nonzero integral on $A\times B$ and zero on the other products. This proves the same comparison with this alternative test family.

## Replay

[The exact check](boundaries.py) enumerates 100 possible jet lists with eight derivatives, at least one antiholomorphic and at least two holomorphic per field. Of the 48 mixed lists, nine obey both scalar balances. The two doublet character calculations exclude each of these. Four factors with only holomorphic derivatives allow one invariant on each pair of quadratic surface jets, as required for the unit current. The replay also tests both linear combinations of backgrounds.

~~~sh
python -B boundaries.py | cmp - boundaries.json
~~~

[Receipt](boundaries.json)
