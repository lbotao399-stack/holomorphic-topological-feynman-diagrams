# Certified entry-10 middle annulus with both radii at least 8

The entire region \(8\le\min(|u|,|v|)\le\max(|u|,|v|)<64\), with both directions and both radial orders unrestricted, contributes
\[
 [9.6401536,\;49.5057494]\,10^{-6}
\]
to the normalized affine coefficient. It is disjoint from the already-certified exterior and from the local middle patch near radii 1.5 and 0.2.

Use [the exact comparable angular contractions](remaining_nonplanar_entry10_comparable_exterior.md): \(t=1/\max(|u|,|v|)\), \(\lambda=\min(|u|,|v|)/\max(|u|,|v|)\). Now \(1/8\le\lambda\le1\) and \(1/64<t\le\lambda/8\). After angular projection, the radial measure is \(t\,dt/32\) and each Taylor numerator at degree \(k\) is a Laurent polynomial in \(\lambda\) (including the \(\lambda^{-3}\) measure). Its degree-\(k\) integral is the weighted difference from the two radial endpoints:
\[
 \frac{(\lambda/8)^{k+2}-(1/64)^{k+2}}{32(k+2)} .
\]
Thus the old projected Laurent table can be reused before its \(\lambda\)-integration, with an additional exponent shift by \(k+2\) for the upper endpoint. The finite Legendre expansion is exact, so no angular truncation or cubature is required. Across the degree-10 prefix, the shifted integrals have no log channel; the unshifted lower endpoint generally does. Exact total prefix is
\[
 \frac{91859319735862503476970325776510516839957}
 {3028013341153189434839468921189674726195200000}
 - \frac{6513557955637343081811147829631}
 {17739021963946062064842084943134720000}\log8 ,
\]
or about \(2.95729514818\cdot10^{-5}\). The exact generator replays the shifted contractions. The short verifier encloses \(\log8\) rationally and applies the tail bound.

## Improved Cauchy majorants

For \(|w|\le r<1\), write \(b=\sqrt{(1-we^{i\alpha})(1-we^{-i\alpha})}\) on the branch through 1. The disk \(D(1,r)\) is convex in principal logarithmic coordinates: its membership test for \(z=e^{x+iy}\), \(|y|<\pi/2\), is
\[
 \sqrt{1-r^2}\cosh(x-\log\sqrt{1-r^2})-\cos y<0 ,
\]
a convex sublevel. Therefore the geometric mean \(b\) remains in that disk (use continuity at the closed boundary), \(|b-1|\le r\), and \(P=1+w+b\) satisfies \(|P|\ge2(1-r)\). At \(r=1/2\), \(|b|^{-1}\le2,\ |P|^{-1}\le1\). In the earlier u-star determinant formula, \(S'\) coefficient bounds on \(Ln,Lp,-LB\) are now \(16,6,1\) and \(I'\) coefficient bounds on \(Ln,Lp,Le\) are \(13,4,1\). The determinant bounds established there give
\[
 |\widehat U|\le(13(4+12)+4(4+32)+(8+64+24))4=1792.
\]
For the v-star numerator use the same explicit two-part bound with \(1/P\le1\): \(|\widehat V|\le24(2)+4(2(2)^2+2^3)=112\).

The analytic radius in \(t\) is at least \(\lambda/2\), so the endpoint-to-radius ratio is at most \(1/4\) throughout. The source is bounded by 2 after factoring \(t^{-2}\), and the mixed normal ratio is independent of \(t\) and bounded by 1. The radial remainder from truncating after degree 10 is at most
\[
 \frac{4(1792)(112)}{32\cdot64}\,
 \frac{4^{-11}\log8}{13(3/4)}
 <1.993280\cdot10^{-5}.
\]
Here the \(1/64\) comes from \((\lambda/8)^2\), and integrating the residual \(\lambda^{-1}\) yields \(\log8\). Extending the lower \(t\) limit to zero when bounding an absolute tail is conservative. Add the result outward to the exact prefix to get the stated interval.

Together with the existing entire exterior (unchanged cold replay), the disjoint covered union lies in \([3.7512142,8.8241830]\,10^{-5}\), excluding the small rationalized local patch. The remaining middle has \(\max<64\) and \(\min<8\), apart from that patch and any separately budgeted focal corners. It contains potentially both signs. This result does not certify the full middle or graph sign.

[The shifted angular replay](remaining_nonplanar_entry10_middle_annulus.py), with arguments `10 64`, and [the short exact enclosure verifier](remaining_nonplanar_entry10_middle_annulus_verifier.py) both reproduced the same result in a separate cold execution.
