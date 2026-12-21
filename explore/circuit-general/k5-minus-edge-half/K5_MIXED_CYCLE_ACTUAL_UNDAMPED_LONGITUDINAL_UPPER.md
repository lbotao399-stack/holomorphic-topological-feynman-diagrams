# Retaining longitudinal transfer slack sharpens the actual undamped upper

This is an addendum to the balanced two-site undamped upper. It leaves the exact angular NTT/CRT grid, elliptic upper and full rim estimates unchanged, but improves the uniform constant multiplying both by retaining part of the exact two discarded moving-edge exponents. No finite spectral cutoff or asymptotic estimate enters.

In upper half-plane coordinates with boundary anchors \(A_0=0,A_3=\infty,A_5=1\), set \(x=e^s\sin\varphi,\ z=e^s\cos\varphi\), \(|\varphi|<\pi/2\), and \(l=\log\cos\varphi\). The two opposite boundary Poisson logarithms are \(s+l-\log2\) and \(-s+l-\log2\). For any pair their unit-Lipschitz property implies
\[
 h_{ij}\ge\max(|\Delta s+\Delta l|,|-\Delta s+\Delta l|)
          =|\Delta s|+|\Delta l|.
\]
At the balanced transfer coefficients \(5/8,3/8\) on xu and \(1/8,3/8\) on yu, the signed Poisson ratio exponents are \(\Delta s+\Delta l/4\) and \(\Delta s/2-\Delta l/4\), respectively. Dividing the exact \(e^{-h_{xu}-h_{yu}/2}\) by these transferred weights therefore leaves a factor at most
\[
 e^{-2(s_x-s_u)_+-(s_y-s_u)_+}.
\]
Both transverse corrections are bounded by one: the discarded exponent parts are \(-|\Delta l|-\Delta l/4\) and \(-|\Delta l|/2+\Delta l/4\). This strengthens the earlier replacement of the longitudinal factor by one.

After bounding the elliptic J from above as a function of \(h_{xy}\), the remaining pair factor, hyperbolic measure, and all three transferred profiles are invariant under the common reflection \(s\mapsto-s\); the opposite anchors are exchanged and the third is fixed. Average the remaining positive factor with its reflection. If their negative exponents are \(a,b\ge0\), then \(e^{-a}+e^{-b}\le1+e^{-a-b}\). Here \(a+b=2|s_x-s_u|+|s_y-s_u|\). Write \(\mu(s)ds\) for the u profile's longitudinal marginal. It is even and nonincreasing in \(|s|\) (see below). Layer cake bounds
\[
 \int \mu(s)e^{-2|s_x-s|}e^{-|s_y-s|}\,ds
 \le \int \mu(s)e^{-3|s|}\,ds=:I_{u,3},
\]
because every three-superlevel-set intersection is an intersection of intervals, with length maximal when their centers all agree. Consequently the exact uniform spare-site multiplier in the upper can be improved from \(I_u\) to \((I_u+I_{u,3})/2\). Uniformity in x,y lets this multiplier be used unchanged for the compact NTT part and bilateral radial rim.

## Positive 2D calculation of the spare-site moment

For the transferred u powers \((5/4,5/4,1)\), rely on exact polar area \(ds\,d\varphi/\cos^2\varphi\) and \(P_{A_5}=\cos\varphi/[2(\cosh s-\sin\varphi)]\). Setting \(t=\sin\varphi\) gives
\[
 \mu(s)=\frac2{\pi}\,2^{-7/2}\int_{-1}^1
          \frac{(1-t^2)^{1/4}}{\cosh s-t}\,dt
 =\frac1{\pi}\int_0^1 (1-v^4)^{1/4}
          \frac{2v^4}{\cosh s-1+2v^4}\,dv ,
\]
where the last equality uses \(t=1-2v^4\) and explicitly removes the angular endpoint singularity. This proves the asserted monotonicity of the marginal and also, independently, \(\mu(0)\le1/\pi\). On changing \(p=e^{-s}\), the damped moment is the exact positive compact integral
\[
 I_{u,3}=\frac2\pi\int_0^1p^2dp\int_0^1 (1-v^4)^{1/4}
       \frac{4pv^4}{(1-p)^2+4pv^4}\,dv .
\]
The ratio increases separately in p,v; the remaining v weight decreases. Directed upper sums keep exact p² mass on each of 512 intervals and take the opposite monotone v endpoints on 512 intervals, capped by the exact ratio maximum one. No remainder or divergent boundary contribution is discarded. The full \(I_u\) upper remains the independent balanced beta formula from the base proof.


Cold directed replay: Iu upper 0.423851622931579, attenuated Iu,3 upper 0.116488639267388, averaged spare multiplier upper 0.270170131099485. Compact variable upper 3.29212834589818, whole rim upper 0.0933708526446914, analytic base upper 18.7520942887055, so **physical actual undamped P+Q <22.137593487249**. Runtime 4.04 seconds, EXIT0.


The [balanced baseline](K5_MIXED_CYCLE_ACTUAL_UNDAMPED_BALANCED_UPPER.md) defines the physical normalization and exact azimuth correlation. Combined with [the independent directed lower](K5_MIXED_CYCLE_DIRECTED_SPECTRAL_LOWER_REFINED.md), the complete undamped interval is \(19.76794935<P+Q<22.13759349\). The [directed compiled replay](k5_mixed_cycle_actual_undamped_longitudinal_replay.cpp) was run with `g++ -O3 -std=c++17 -fno-fast-math` and independently reproduced the compact, rim, and total bounds.
