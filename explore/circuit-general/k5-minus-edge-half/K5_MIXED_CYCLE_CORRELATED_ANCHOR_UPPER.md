# Correlated-anchor conditional bound for the full mixed primitive sum

This replaces only the conditional gain in K5_MIXED_CYCLE_SHARPER_FULL_UPPER.md. The old positive upper still covers the entire omitted \(v>6\) region. The portable Node verifier takes about five seconds at default parameters and gives \(P+Q<26.556\), improving the previous 27.674 upper by over one. The existing full lower \(19.522\) is unchanged.

Use the same notation \(A,B,c=(A+B)/2,z,\rho,\sigma,M,m,k,L_z\) as the earlier note. The two perimeter parameters are \(s_i=\sqrt{(x-i)^2+\rho^2}+\sqrt{(y-i)^2+\sigma^2}\) for \(i=0,1\), and each is at least \(B\). The previous angular Jensen estimate leaves the respective multipliers \(2c/(s_i+c)\) after extracting \(\pi(B-A)^2/8\).

**Angle correction.** Put \(U=(B^2-A^2)/B^2\in[0,1]\) and \(X=4k/(1+k)^2\). The worst-case multiplier with \(s_i=B\) is \(1-g(U)\), where \(g(U)=(1-\sqrt{1-U})/(3+\sqrt{1-U})\). Here \(U\ge X L_z\). Taylor with nonnegative coefficients gives \(1-\sqrt{1-U}\ge U/2+U^2/8+U^3/16\). For \(a=1-\sqrt{1-U}\), use \(a/(4-a)\ge a/4+a^2/16+a^3/64\). Keeping powers up to cubic now yields
\[
g(U)\ge U/8+3U^2/64+13U^3/512.
\]

**Two-anchor correction.** By the triangle inequality in the plane, \(s_i\ge\sqrt{(\rho+\sigma)^2+(x+y-2i)^2}\). At least one \(s_i\) is therefore at least \(C=\sqrt{(\rho+\sigma)^2+1}\) since \(\max(|x+y|,|x+y-2|)\ge1\). For that perimeter the additional reduction from replacing \(B\) by \(s_i\) is
\[
\frac{2c}{B+c}\frac{s_i-B}{s_i+c}.
\]
On \(|z|\le1\), use \(2c/(B+c)\ge2/3\), \(s_i\ge C\ge B\), and \((C-B)/(C+B)=(1-z^2)/(C+B)^2\ge (1-z^2)/(4C^2)\). Elsewhere simply keep zero. After averaging both perimeter multipliers, the additional pointwise reduction is at least \(h(z)=(1-z^2)_+/(12C^2)\). It adds, rather than competes, with the angle correction. Both reductions depend only on the even axial contrast and radii, so symmetrization remains exact. Since the resulting upper multiplier is nonnegative (it bounds the average of the positive Jensen multipliers), the earlier \((B-A)^2\le4m^2 L_z\) can still be applied to it.

With \(R=\mathbb E L_z\), Jensen gives \(\mathbb E L_z^j\ge R^j\), \(j=2,3,4\). Also
\[
\mathbb E[L_z(1-z^2)_+]\ge \max(0,(1+M^2)R-M^2).
\]
Indeed \(z^2 L_z=M^2(1-L_z)\). Hence the total gain over the old transverse ratio \(E(k)\) is at least
\[
E(k)-R+\frac{X R^2}{8}+\frac{3X^2R^3}{64}+\frac{13X^3R^4}{512}
+\frac{\max(0,(1+M^2)R-M^2)}{12(1+(\rho+\sigma)^2)} .
\]
This bound decreases in \(R\in[0,1]\), including through the max kink: the sum of the positive derivative contributions is at most \(1/4+9/64+52/512+1/12<1\). Consequently the outward upper interval endpoint of \(R\) may be used in the entire expression, with all remaining arithmetic directed.

On the unchanged 49,152-cell compact grid this certifies a transverse-normalized subtraction of at least \(0.30602036512515060399919554655452\) relative to the original baseline 31.909. The absolute directed physical upper is \(26.55523487658383976647318107842678\). The companion script k5_mixed_cycle_correlated_anchor_upper_certificate.cjs repeats the original bivariate gap check and requires no dependencies beyond Node BigInt. This is a complete bound, not a full evaluation.
