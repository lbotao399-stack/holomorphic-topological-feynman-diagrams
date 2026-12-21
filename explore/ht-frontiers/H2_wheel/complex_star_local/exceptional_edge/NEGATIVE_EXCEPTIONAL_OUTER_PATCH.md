# A genuine two-dimensional complex outer patch on the negative exceptional locus

Consider the local real two-parameter surface in \(\mathbb C^2_{a,b}\)
\[
 a=i+u,\qquad T=-\epsilon a,\qquad b=-\frac{(1+\epsilon)a}{1+a},
 \qquad |u|\le u_0,\quad 0<\epsilon\ll1 .
\]
Orientation is \(du\wedge d\epsilon\). This is a totally real immersed two-surface, not the earlier fixed-\(a\) conditional line. Its determinant in the holomorphic coordinate pair \((a,b)\) is nonzero. It is a local candidate outer patch lying **inside** the exceptional edge locus, not a proof that it is an admissible or forced deformation of a positive contour. On this patch the complete common-X edge logarithmic counterterm has a nonintegrable two-form coefficient without an additional outer subtraction or scheme change.

## True edge geometry uniformly near \(a=i\)

For any nonreal nearby \(a\) on this locus,
\[
 \frac{U}{abxyz}=\frac1z-\frac{1}{(1+\epsilon)y}
    +\frac1a\left(\frac1x-\frac{1}{(1+\epsilon)y}\right).
\]
Real independence gives the bright interior zero \(x=z,\ y=x/(1+\epsilon)\), and reflection gives the dark ray. The joint y-edge is at \(y_0=\epsilon/(1+\epsilon)\), with the other at its cube reflection. The two other bright axes cannot meet the dark zero: the relevant ratios involve \(1+b=(1-\epsilon a)/(1+a)\) or \((a+b)/a=(a-\epsilon)/(1+a)\), each with nonzero imaginary part. There are no other boundary intersections of a bright and dark axis.

Let \(X=x+z\), \(t=(z-x)/X\), \(v=(y-y_0)/X\), and \(\kappa(a)=(a-1)/(2(1+a))\). The exact normalized charts are
\[
 \frac U X=\epsilon B_a(t)+XQ_a(t,v),\qquad
 \frac V X=D_{\epsilon,a}(t,v)+XQ_a(t,v),
\]
where \(B_a=-a(1/2-\kappa t)\), \(D_{\epsilon,a}=a[(1+\epsilon)v-1/2-\kappa t]\) and
\(Q_a=ab(1-t)v/2+a(1-t^2)/4+b(1+t)v/2\).
The dark angular determinant at \(X=0\) is \((1+\epsilon)|a|^2\Im\kappa\), with \(\Im\kappa=\Im a/|1+a|^2>0\). It has a single interior angular pole at \(t=0,v=1/[2(1+\epsilon)]\). The bright \(B_a\) is uniformly off cut for \(|t|\le1\) in a sufficiently small neighborhood of \(a=i\), by its strict imaginary gap at \(i\). At the angular strip endpoints the regular dark cut is transverse in \(v\) since \(\partial_v\Im D_{\epsilon,a}=(1+\epsilon)\Im a\), and any such crossing is bounded away from the dark pole.

## Uniform all-angle noncancellation on the actual edge

The physical Euler valuations are unchanged for nonsingular \(a\) near \(i\). In first-scale Cartesian variables the 60 nominal order-\(\epsilon^2\) singular rows vanish as a polynomial over the rational-function field \(\mathbb Q(a)\), not just at \(a=i\). To verify, insert \(b_0=-a/(1+a)\), the leading stars \(U_0=ab_0xy+axz+b_0yz\), \(V_0=-a-(a+ab_0)x-(b_0+ab_0)y-(a+b_0)z\), and the true singular angular leading factors. The \((r,s)=(3,4),(4,3)\) bins have the same rational Gamma factor, so it can be removed, as can the common nonzero \((-a)^{9/2}\) after fixing the branch near \(i\). Summing the signed rows with their remaining \((1+a)^{r-s}\) factors gives the zero polynomial exactly. Thus the scaled actual edge family again starts at order \(\epsilon^3\) after the physical split volume and inverses.

The bounded-angular and growing-\(v\) uniform scaled arguments persist with \(a=i+u\) on a sufficiently small compact interval. To see the uniformity, write \(X=\epsilon R\). On bounded \(v\) and small \(R\), the normalized bright star is off cut, and the exact dark normal chart depends smoothly on \((R,\epsilon,u)\) with uniformly nonzero determinant; cut strips crossing a \(t\) face are ordinary bounded transverse jumps. On the regular tail with \(|Rv|\) small and \(|v|\) large, the bright normalized magnitude is comparable to one, the dark magnitude is comparable to \(|v|\), and each \(R\) derivative costs at most a factor \(1+|v|\). The leading-order divided difference from the canceled order-two group is uniform in \(u\) and does not introduce an extra relative \(v\) power. The exact source pair degree \(i+k+p\ge5\), total edge degree \(i+k+p+q\ge6\), and \(q=0\) on degree six are shape-independent. After division by \(\epsilon^3\), the logarithmic counterterm angular tail has the uniform \(|v|^{-5/2}\) majorant from the common-X overlap. The bounded-\(v\) coefficient convergence and the integrable tail therefore give
\[
  G^{\mathrm{edge}}_{2,\epsilon}(a)=\epsilon^3\bigl(\Gamma(a)+o(1)\bigr)
\]
uniformly on smaller compact \(u\) intervals. The coefficient is the full angular pairing and is continuous in \(a\); no assertion of holomorphic dependence is needed. Its [exactly computed full-angle value](COMPLETE_NEGATIVE_EDGE_LOG_COEFFICIENT.md) at \(i\) is \(512\,2^{-1/4}e^{-i\pi/8}(337915+4166i)/42567525\neq0\). Reflection fixes the row labels and gives the same coefficient at the other edge, so complete edge coefficients add exactly.

## Actual two-form pullback and what fails to integrate

On the specified surface,
\[
  da\wedge db=-\frac{a}{1+a}\,du\wedge d\epsilon .
\]
In contrast to a fixed-\(a\) line, this is nonzero. In the released outer normalization \(W=ab/[8T^{9/2}(1+T)^{3/2}]\), its pullback is
\[
 W\, da\wedge db
 =\epsilon^{-9/2}\left(\frac{a^3}{8(1+a)^2(-a)^{9/2}}+O(\epsilon)\right)\,du\wedge d\epsilon .
\]
The continuous branch of \((-a)^{9/2}\) here is the principal one near \(-i\). Multiplying by the complete two-edge coefficient therefore gives a nonzero continuous leading complex coefficient times \(\epsilon^{-3/2}\,du\,d\epsilon\). Shrinking the \(u\) interval if necessary, all leading coefficients lie in one strict open half-plane after a constant rotation (by their nonzero anchor at \(i\)). Thus even a positive smooth \(u\) localization cannot cancel the singular leading integral on this surface: it is both absolutely and ordinarily signed nonintegrable. This is a genuine two-dimensional patch statement about the complete edge logarithmic **subtraction coefficient**, not merely a conditional \(b\)-density at a fixed value of \(a\).

It does not decide whether any contour homologous to the positive physical domain must include such an exceptional patch, nor whether a transverse deformation avoids it, pairs other sheets, or admits an extra outer finite part. In particular a surface meeting the exceptional locus only on a curve is not described by this section, and the complete renormalized fibre on such a transverse surface has not been expanded here. There is no unconditional outer contour obstruction theorem.

Replay: supply the existing validated compact Rows pickle. The companion proves the order-two identity over \(\mathbb Q(a)\), the normalized star identities, the angular determinant parameter, and the actual two-form Jacobian/phase. The complete edge constant at \(a=i\) and uniform tail framework are the previously staged common-X edge calculations.

Independent cold reconstruction of the exact orbit rows reproduced all symbolic source, geometry, and two-form checks.
