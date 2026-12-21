# Exact split-star zero classification; no simultaneous interior bright/dark zero on the angular cut

Let \(a,b\ne0\) be complex, \(U(x,y,z)=ab\,xy+a\,xz+b\,yz\), \(V=U(1-x,1-y,1-z)\), and \(T=ab+a+b\). The following statements are about the *original positive real split cube*, not the signed continued period.

## One star

For positive \(x,y,z\), the three products \((xy,xz,yz)\) run over every strictly positive projective ray, by the explicit square-root parametrization established in the angular-cut cone note. Thus a bright zero is equivalent to zero admitting strictly positive coefficients on each of \((1,1/b,1/a)\), after dividing out \(ab\).

* If both rates are nonreal, the positive combination exists precisely when their principal arguments are of opposite signs with \(|\arg a|+|\arg b|>\pi\). Indeed an imaginary-balanced positive combination of \(1/a,1/b\), when their imaginary parts have opposite signs, has real sign equal to \(\sin(|\arg a|+|\arg b|)\). A strictly positive coefficient on \(1\) can cancel it precisely when it is negative. Equality at total phase \(\pi\) gives zero already from the opposite-phase pair and cannot cancel the third strictly positive term. Same signs cannot balance the imaginary part.
* If exactly one rate is nonreal, no strictly positive combination exists.
* If both rates are real, the criterion is that at least one of them is negative, since the first reciprocal weight is positive.

The nonreal star-zero case has a unique positive projective coefficient ray. Indeed the real rank is two, and hence the one-star zero set in the split cube is a single radial line segment. The dark locus is its reflection \(X\mapsto1-X\).

## Two stars simultaneously

In the nonreal star-zero case, \(U=V=0\) at a split interior point forces \(X\) and \(1-X\) to lie on the same ray. Thus this ray is diagonal, equivalent to \(T=0\). Conversely \(T=0\) gives the full interior diagonal of common zeros. If just one rate is nonreal, there is no single-star zero and hence no common zero.

For real weights with mixed signs, divide by the nonzero \(abxyz\), and if necessary flip all signs and permute the split coordinates, writing the resulting two equations as
\[
 \gamma/x=\alpha/y+\beta/z=:A,\qquad
 \gamma/(1-x)=\alpha/(1-y)+\beta/(1-z)=:B,\qquad
 \alpha,\beta,\gamma>0.
\]
Thus the common-zero condition is exactly \(\gamma=AB/(A+B)\), with \(x=\gamma/A\in(0,1)\). Put \(P=\alpha+\beta\), \(w=\alpha/P\), \(Y=w z+(1-w)y\). An elementary simplification gives
\[
 \frac{AB}{P(A+B)}
 =\frac{Y(1-Y)}{Y(1-Y)-w(1-w)(y-z)^2}\ \ge1 .
\]
Therefore a common interior zero is possible iff the magnitude \(\gamma\) of the unique-sign coefficient is at least the sum of the opposite-sign magnitudes \(P\). To see sufficiency, on \(y=r,z=1-r\) the right side is continuous, equals one at \(r=1/2\), and diverges as \(r\to0\). At equality the zeros are exactly diagonal. For \(\gamma>P\) the two possible branches in \((Y,y-z)\) satisfy the explicit conic relation
\[
 w(1-w)(y-z)^2=(1-P/\gamma)\,Y(1-Y)
\]
subject to \(0<y,z<1\). They are transverse real regular intersections in the interior: the derivative of this relation in the independent difference coordinate is nonzero because \(y-z\ne0\), and the first original reciprocal equation has nonzero derivative in \(x\).

## Consequence on the complete angular cut \(T\in(-1,0)\)

For nonreal rates on this cut, both interior star loci exist by the prior full-cut cone theorem, but they cannot meet because \(T\ne0\). For real rates on the cut, all three original weights are nonzero and can contain only **one positive and two negative** signs (both rates negative, or opposite rate signs; both positive are impossible). Their sum \(T<0\) means the unique positive weight is smaller in magnitude than the sum of the two negative ones, so the real common-zero criterion fails. Thus nowhere on the whole angular cut can bright and dark denominators vanish **simultaneously in the split interior**, although each vanishes individually. This is not a claim about boundaries: if real \(a,b<0\) with \(T\in(-1,0)\), the boundary example \(x=y=1,\ z=ab/(-a-b)\in(0,1)\) has \(U=V=0\). Consequently any contour continuation can exploit interior separation only with separate control of boundary collisions. No conclusion about integrated branch cancellation or period arithmetic follows.
