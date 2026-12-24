# Certified full positive mixed primitive sum below 27.674

This improves the full upper 31.909 in K5_MIXED_CYCLE_FULL_LORENTZIAN_CONTRAST_UPPER.md. All omitted regions retain a positive upper; no approximation to the actual period is used. The prior independent full lower 19.522 is unaffected.

## Angular gain before axial integration

Use the two common anchor-frame radii \(\rho,\sigma\), contrast \(z\), \(M=\max(\rho,\sigma)\), \(m=\min(\rho,\sigma)\), \(k=m/M\), and \(L_z=M^2/(M^2+z^2)\). For either perimeter parameter \(s\ge B\), the angular factor is
\[
F_s=\int_A^B\frac{\sqrt{(r^2-A^2)(B^2-r^2)}}{s+r}\,dr,\qquad
A^2=z^2+(M-m)^2,\quad B^2=z^2+(M+m)^2 .
\]
Write \(c=(A+B)/2\). Replacing \(\sqrt{(r+A)(r+B)}\) by \(r+c\) uses AM–GM. The remaining factor \((r+c)/(s+r)\) is concave on \([A,B]\), since \(s\ge c\). The symmetric beta weight has mean \(r=c\), hence Jensen gives
\[
F_s\le \frac{\pi(B-A)^2}{8}\frac{2c}{s+c}
\le \frac{\pi(B-A)^2}{8}\left(1-\frac{B-A}{A+3B}\right).
\]
Now \((B-A)/(A+3B)\ge(B^2-A^2)/(8B^2)=Mm/(2B^2)\ge k L_z/8\), using \(B^2\le4(M^2+z^2)\). Also \((B-A)^2\le4m^2 L_z\) by the previous contrast bound. Thus \(F_s\le(\pi/2)m^2(L_z-kL_z^2/8)\). The squared Lorentzian is even, so the previous symmetrization of the anchor weight remains valid. Under those normalized axial weights write \(R_\psi=\mathbb E L_z\). Then \(\mathbb E L_z^2\ge R_\psi^2\), leaving the conditional factor \(R_\psi-kR_\psi^2/8\).

## Exact comparison and compact rational certificate

The preceding proof gives an integrated upper by using \(E(k)=3/4-k^2/15\) for \(\rho\ge\sigma\), \(E(k)=5/6-2k^2/13\) for \(\sigma\ge\rho\), with \(E(k)\ge R_\infty\ge R_\psi\). Therefore the gain
\[
G=E(k)-R_\psi+kR_\psi^2/8
\]
is nonnegative on the entire half-plane. Moreover \(R_\infty-R_\psi\ge(9/20)/(1+8M^2)\). To verify, use the preceding notation \(D,Q,H,T,\mathcal L\) (script D,Q,H,T,R), set \(P_0=2HD^2\mathcal L-3L^4T\), and expand
\[
20M(1+8M^2)P_0-54L^4D^2\mathcal L.
\]
Its 38 or 40 nonzero coefficients are nonnegative after the same radius-order substitutions \((\rho,\sigma)=(X+Y,X)\) or \((X,X+Y)\). This proves that the simple gain can safely replace any weaker interval gain.

Set \(v=2M\). The base transverse-min majorant measure divided by \(\pi^{5/2}\) is \(w_j(v,k)\,dv\,dk\), where
\[
w_0=\frac{v(1+3k^2v^2)}{(1+v^2)(1+k^2v^2)^2},\qquad
w_1=\frac{vk^2(1+3v^2)}{(1+k^2v^2)(1+v^2)^2}.
\]
These follow directly by multiplying \(4\sqrt{\pi}\rho\sigma C(\rho)D(\sigma)m^2\) by the Jacobian \(v/4\). The checker evaluates the rational axial formula \(R_\psi\) from the preceding proof after canceling the common \(M\) factors; it extends continuously to the compact cells touching \(v=0\). Its upper endpoint can be clipped to one by probability normalization. Since \(R\mapsto E-R+kR^2/8\) decreases for \(R\in[0,1]\), the cell uses the upper endpoint of \(R_\psi\) to bound \(G\) below, also taking the larger of this bound and the uniform gap above.

On \([0,6]\times[0,1]\) use width \(1/64\) in both coordinates, and both orderings, i.e. 49,152 cells. Multiply directed nonnegative lower endpoints for \(w_j\) and \(G\) by exact cell area and sum. Fixed scale \(10^{32}\) integer arithmetic rounds all interval bounds outward. The lower correction is \(0.24210451050706274425053794249020\) in normalized units; the uniform-gap part alone certifies \(0.19553645100261926079267145567757\). The uncomputed region \(v>6\) makes a nonnegative correction and need not be integrated.

Subtracting the certified correction from \(601\pi^2/3120-361/4680\) before multiplying by \(\pi^{5/2}\), and using \(\pi<355/113,\sqrt\pi<177246/100000\), gives a directed upper \(27.67334572806909988037016325485429\). In particular the verified **full** bracket is \(19.522<P+Q<27.674\). The companion k5_mixed_cycle_sharper_full_upper_certificate.cjs is dependency-free Node BigInt, default about four seconds, and checks both polynomial certificates and the lower Riemann sum. This does not evaluate the full original mixed period.
