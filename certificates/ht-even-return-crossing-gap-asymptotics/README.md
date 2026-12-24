# Physical mixed crossings: analytic expansion and explicit gauge-gap remainder

Private proof note. Correct public first-eight count-48 pin: 8dacc18b6e4cbec79656008f7b13aa2cd4356022, certificates/ht-even-return-first-eight-s48/README.md. The statements use the same protected primitive O5 intersection as that theorem (the other 35 aligned primitive ranges unchanged and all 36 shared additive coefficient errors of radius 10^-9). All rows use a single coefficient tuple, source convention, and limiting entry. Only integer high counts represent diagrams; real high counts below refer to the analytic upper branch, not to derivatives inferred from sampled integers. Raw crossing source is not a signed amplitude.

## Analytic implicit expansion

Put t=1/s, y=1/g, z the actual perturbed limiting reciprocal entry, h(t,y) the actual high upper height, and L_r(y)=Xi(r,y) the fixed-low physical upper source. The high source is Xi(s,y)=(h(t,y)-y)/t. The limiting equation is independent of y and its simple upper root is h(0,y)=z. Write h(t,y)=z+t a(y)+t^2 b(y)+t^3 c(y)+O(t^4), with a(z)=A. Define Δ_r(y)=L_r(y)-a(y). At the physical mixed crossing δ=z−y_r, the exact defining equation gives δ=tΔ_r(z−δ)−t^2 b(z−δ)−t^3 c(z−δ)+O(t^4). Its δ derivative in the implicit zero equation at (t,δ)=(0,0) is one. The analytic implicit solution there is the physical mixed crossing for sufficiently large s, by the independently verified branch identification, transversality, and uniqueness.

All jets on the following right hand sides are evaluated at y=z. The coefficients of δ=d1 t+d2 t^2+d3 t^3+O(t^4) are
- d1=Δ;
- d2=−Δ'Δ−b;
- d3=Δ'(Δ'Δ+b)+(Δ''/2)Δ^2+b'Δ−c.
At fixed y, implicit differentiation of H(t,h(t,y),y)=0 gives a=−H_t/H_h and b=−(H_tt+2H_th a+H_hh a^2)/(2H_h), evaluated at (0,z,y). The third height coefficient is c=−[H_ttt/6+H_tth a/2+H_thh a^2/2+H_hhh a^3/6+(H_th+H_hh a)b]/H_h. The exact first Gaussian moment identity is H_t(0,h,y)=H_t(0,h,0)+y^2 H_hh(0,h)/12. Consequently a'(y)=−y H_hh(0,z)/(6H_h(0,z))<0 for positive y, since both denominator derivative and numerator's H_hh are strictly negative in the pinned t=0 certificate. The physical early slope has −2r<L_r'<0; the local high curvature gives 41/100<b(z)<29/2. The first-shared limiting source differences give d1>1/4; these signs do not determine Δ' or d2.

With common raw crossing source U_r=L_r(y_r), the expansions are
g_r=1/z+d1 t/z^2+(d2/z^2+d1^2/z^3)t^2+O(t^3),
U_r=L_r(z)−L_r'(z)d1 t+[−L_r'(z)d2+(L_r''(z)/2)d1^2]t^2+O(t^3).
Positive leading corrections imply eventual strict decrease in real s along the analytic implicit branch, for each fixed shared perturbation. This is an analytic derivative in t, not a derivative of integer samples, and no numerical cutoff for derivative sign or for the third-order Taylor remainder is asserted. Compact common input and uniformly simple pinned roots give local uniformity without a quantitative cutoff for the higher jets.

## Uniform leading gauge remainder, with exact constants

Pinned source: [the ratio and convexity certificates](https://github.com/lbotao399-stack/holomorphic-topological-feynman-diagrams/tree/48f814dfd11c47401e56006f31d0c5fc4a0899c6/certificates/ht-even-return-quantitative-crossing-separation). The ratio chart uses t∈[0,1/64], y∈[2,21/5], actual height shift x=h−8t in [18/5,41/10], H_h<0, H_y≤0. Its checked derivative bounds identify h_y≤0 on the actual continuing upper root. The convexity box is t∈[0,1/160], |y−z|≤η=1/1600. The exact wrapper asserts 41/50<h_tt<29 in that local box and |a'|<11/2 for 0<y≤z using the explicit first-heat formula. z∈[3.63151,3.86287], (z_lo−η)^2>13, and A>167/16>41/4. The published early fixed-low certificates give L_r(z)<15 and −2r<L_r'(y)<0 on the relevant physical interval. For rows 1–3 and 4–6 use fixed-low components of 15919167442e6ebe074949e9b1aca49c270deb8a; for rows 7–8 the independent fixed-low cap L_r(z)<A+7/6 from the count-230 packet also suffices, since A<977/80. No finite high-count domain from an older mixed comparison is extrapolated.

All actual mixed roots lie below z and obey 0<δ<(19/4)/(s−16): at that root Xi_s(y)>A+sδ and L_r(y)<15+16δ. Write L=L_r and Δ=L(z)−A. For s≥160, D_z=Xi_s(z)−A lies in (0,29/(2s)) by the local t curvature at y=z. Let E_y=Xi_s(y)−Xi_s(z)−sδ, which is nonnegative, not subtracted from the high source. The exact crossing identity is
sδ−Δ=[L(y)−L(z)]−D_z−E_y.
The two subtracted terms are nonnegative; hence only 16δ is needed for an upper bound. Lower bounds use D_z and E_y, not a sum of absolute low and high excursions.

For s≥160, the pinned global tilted comparison wrapper forms exact MtyAbs=(Mty+Mth Ly+Mhy Lt+Mhh Lt Ly)/dH on t∈[0,1/160], y∈[2,21/5]; it is a bound on |h_ty| by the implicit mixed derivative formula. The asserted 1+Ly+MtyAbs/160<5/3 yields MtyAbs<320/3, and h_y(0,y)=0. Thus 0≤E_y≤(320/3)δ. Because sδ<95/18 and y>z_lo−19/576>7/2, one obtains
−(31183/54)/s < sδ−Δ < (760/9)/s.
The exact gauge identity is g−1/z=δ/z^2+δ^2/(z^2 y). Its correction term is nonnegative. Every fixed row's leading gauge remainder therefore lies in a common interval of width at most
[(35743/702)+(95/18)^2/(13·(7/2))]/s^2 < 52/s^2.
Subtracting two errors costs the width, not twice the larger endpoint. The bound holds for every pair a<b and all common integer s≥160:
|g_a−g_b−[L_a(z)−L_b(z)]/(z^2 s)|<52/s^2.

For s≥7616, δ<η and sδ<119/25. One may instead use the local identity sδ−Δ=[L(y)−L(z)]−[a(y)−A]−e, with 0<e<29/(2s) and 0≤a(y)−A<(11/2)δ. This gives
−1017/(25s)<sδ−Δ<1904/(25s).
Now y>18/5 and z^2>13. The common per-row error interval width is at most
[(2921/325)+14161/29250]/s^2 < (19/2)/s^2.
Thus the pairwise gauge remainder improves to 19/(2s^2) on this tail. At all stages Δ and z depend on the same shared input tuple, not independent perturbations. Derivative formulas are used on charts actually covering the interpolation path in continuous t at fixed y, not on a finite interval outside their verified domain.

For comparison, s(y_b−y_a) tends to L_a(z)−L_b(z), s(g_a−g_b) tends to that positive fixed-low gap divided by z^2, and U_a−U_b tends to that fixed-low gap without scaling. The strict fixed-z gap is the δ=0 special case of the established shared-source low core. The argument supplies an explicit error only for the stated leading gauge gap (and easy fixed-low raw drift bounds), not for a higher-order remainder, a complex analytic radius, monotonicity onset, a sharper count-order cutoff, or any extrapolation below 48. The explicit remainder is an analytic consequence of the pinned interval bounds; it uses no additional numerical fit.
