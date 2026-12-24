# Opposite-focus paired middle blocks, exact prefixes and certified intervals

For entry 10 let \(B_{0p}(\epsilon)\) denote \(|u|\le\epsilon,\ |v-p|\le\epsilon\), and \(B_{p0}(\epsilon)\) denote \(|u-p|\le\epsilon,\ |v|\le\epsilon\), about fixed unit \(p\). These rectangles in shape space are disjoint from each other, from both same-focus rectangles at equal radius, and from the exterior, annulus, and separated certified prolate box for \(\epsilon\le1/8\). They include all orientations and both orders of the distances to the respective foci.

| Block | signed radius-\(1/32\) interval | full radius-\(1/8\) interval |
| --- | ---: | ---: |
| \(B_{0p}\) | \([5.1271325,\,5.1359590]10^{-12}\) | \([-1.7137177,\,1.7218100]10^{-6}\) |
| \(B_{p0}\) | \([1.8985697,\,1.9586351]10^{-10}\) | \([-7.3022263,\,7.3098251]10^{-5}\) |

The two large blocks supply **absolute budgeting**, not signs. Their combined absolute budget is below \(7.483\cdot10^{-5}\), notably below the desired margin of order \(0.0025\). The nested positive controls, and the earlier tiny absolute corner budgets, must not be added when using the whole \(1/8\)-blocks. The coarser \(B_{0p}(1/16)\) is also certified positive, \([6.9737798,2.3103624]10^{-10}\), again not additive.

## Exact coupled prefix

Use local variable \(w=r n\) at focus 0 and \(p-rn\) at focus \(p\). The previous same-focus certificate supplies analytic normalized rows \(rU=\widehat U,\ r^2 V(0+r n)=\widehat V_0\), and \(rV(p-rn)=\widehat V_p\). Reflection puts an extra minus on the actual \(rU\) at \(p\). Let the larger of the two local radii be \(r\), the smaller \(\lambda r\), \(0\le\lambda\le1\), with angular directions \(n,m\) in that order, and \(A=n+\lambda m\). The mixed squared distance in either block is \(1-2r\,p\cdot A+r^2 A^2\), and after including the \(U\)-reflection sign the mixed normal numerator in both cases is \(-p_t+rA_t\). In particular the mixed denominator is analytic in the common small radius itself: the fixed-center vector is nonzero, unlike the same-focus block.

For \(0p\), set \(L_u=1,L_v=\lambda\) or vice versa according to radial order. The source after factoring one power \(r\) is
\[
 L_u z_{n_u} z_p\,[z_p+r(L_u z_{n_u}-L_v z_{n_v})].
\]
For \(p0\) the source is
\[
 z_p(z_p-r L_u z_{n_u})[z_p+r(L_vz_{n_v}-L_uz_{n_u})].
\]
The shape measure and removed star powers leave \(r^4dr\) in \(0p\) (with \(\lambda\) weight before the displayed \(L_u\)) and \(r^2dr\) in \(p0\) (with weights \(1,\lambda\) depending on which of u or v has the larger radius). The affine angular constant is \(1/32\) after averaging the two spheres and the normalized \(p\) orientation.

Expand the inverse distance by the ordinary three-term Legendre generating recurrence of \(C=p\cdot A\) and \(D=A^2\), so the resulting coefficients are polynomial in \(n,m,p,\lambda\). No angular series truncation is needed in addition to the radial Taylor truncation. All angular moments split into three independent unit spheres and are rational:
\[
 \langle z^a\bar z^b x_t^c\rangle=\mathbf 1_{a=b,\;c\ {\rm even}}\,
 2^a a!(c-1)!!/(c+2a+1)!!.
\]
The code groups terms by their individual sphere charges and parities before the coupled contraction, then integrates every nonnegative integer power of \(\lambda\) exactly. The \(p0\) degree-zero coefficient is exactly zero (also expected from the lower-v spherical cancellation). Exact first nonzero coefficients before the \(1/32\) and radial integral are \(256/8505\) at degree 0 for \(0p\) and \(128/4455\) at degree 1 for \(p0\). The degree-eight prefixes at radius \(1/8\) are approximately \(4.04615261786817\cdot10^{-9}\) and \(3.79938357720834\cdot10^{-8}\). They are not substituted for whole-block values.

## λ-sensitive analytic remainder

Use complex common radius \(|r|\le1/3\). The earlier logarithmically convex disk estimate gives \(|b|\ge2/3,\ |P|\ge4/3\) for each local star. In the same-focus \(S',G'\) forms, coefficient bounds for \(S'\) in \(Ln,Lp,-LB\) are \(13/4,9/4,1\); bounds for \(G'\) in \(Ln,Lp,Le\) are \(8,33/8,3/2\). Expanding their determinants with \(1/|bP|\le9/8\) as in that proof yields \(|\widehat U|\le198,\ |\widehat V_0|\le31,\ |\widehat V_p|\le110\). These use respectively \((9/8)^2[8(4+9/2)+(33/8)(4+13/2)+(3/2)(8+13+9)]<198\), \((9/8)[(3/2)(4+9/2)+2(33/8)+4(3/2)]<31\), and \((243/64)[(3/2)(4+4/3+13/2+3/2)+(1/3)(16+11/4+8)]<110\).

For real directions and complex \(|r|\le1/3\), the mixed distance factors \(1-r|A|e^{\pm i\alpha}\) yield inverse modulus at most \(1/(1-(1+\lambda)/3)\). The normal numerator modulus is at most \(1+(1+\lambda)/3\). Keep the \(\lambda\)-dependence rather than bounding by its worst endpoint. After factoring the explicit sources and adding the two radial orders, the remaining source-normal bounds integrated in \(\lambda\) are
\[
 M_{0p}^{\rm ang}=\int_0^1\frac{(\lambda+\lambda^2)(4+\lambda)^2}{3(2-\lambda)}\,d\lambda
 =72\log2-1619/36,
\]
\[
 M_{p0}^{\rm ang}=\int_0^1\frac{(4/3+\lambda(1+\lambda/3))(4+\lambda)^2}{3(2-\lambda)}\,d\lambda
 =56\log2-3115/108 .
\]
Apply Cauchy per direction and ratio radius, and use exact rational upper bounds on \(\log2\) from the atanh series. The radial degree-eight error is
\[
 \frac{198\,V_*\,M_{\rm ang}}{32}\,\epsilon^{d+1}
 \frac{(3\epsilon)^9}{(d+10)(1-3\epsilon)},
 \qquad (V_*,d)=(110,4)\ {\rm or}\ (31,2).
\]
It is at most \(1.717764\cdot10^{-6}\) and \(7.306026\cdot10^{-5}\) at radius \(1/8\); apply it outward to the exact prefixes. These bounds are enough for regional budgeting, not enough for signs of the larger blocks.

The generator takes arguments `8 0p 1/8` and `8 p0 1/8`; full coefficient runs take about 200–250 seconds. The short verifier carries all accepted rational Taylor coefficients through degree 8 and verifies all displayed radii without recomputing the contractions. The point checker compares analytic local rows to direct original weighted/unweighted perimeter stars at both foci; the coupled checker independently integrates both physical radius orders with tensor sphere/ratio weights at small positive radii and compares to the degree-three prefix. The original physical checks are numerical diagnostics only, independent of the exact generator and tail.


[Exact generator](remaining_nonplanar_entry10_middle_opposite_focus.py) · [interval verifier](remaining_nonplanar_entry10_middle_opposite_focus_verifier.py) · [point diagnostic](remaining_nonplanar_entry10_middle_opposite_focus_point_check.py) · [coupled diagnostic](remaining_nonplanar_entry10_middle_opposite_focus_coupled_check.py). Both exact degree-eight block prefixes were independently replayed.
