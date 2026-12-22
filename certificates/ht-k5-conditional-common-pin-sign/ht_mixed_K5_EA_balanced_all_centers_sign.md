# All balanced axial centers: exact below-cutoff all-mode negative conditional sign

For balanced axial positions s_L=m−h, s_M=m, s_R=m+h, the actual all-weighted-mode full-height regular contribution is strictly negative whenever
 1497/1000 ≤ exp h < r_*,
where r_* is the sharp pointwise threshold. There is NO restriction on the center m. In particular this covers the requested robust exp h≥1.49708 for every finite center. At an exactly zero pin use its natural unnormalized physical conditional height integral (the separately normalized pin probability does not exist there); that integral is absolutely convergent and has the same sign. This is a balanced conditional statement, not the full axial integration.

Keep the same original physical n=exp(−L), all-mode positive generating beta mass Jtot(n), and pin factors db_i/(C_i−b_i), C_i=cosh s_i. Put P_Q=Π_i∫_(-1/2)^(1/2)db/(C_i−b) for the cube Q. The previous cube-phase Jensen argument is already UNIFORM in C_i≥1: its conditional second moment E[b²]≤1/10 and E[b/c]≥0 did not use the earlier center restriction. Therefore E_Q[n]≥5/54, and the positive generating Jensen bound gives
 M_Q=∫_Q n Jtot Π db/(C_i−b_i) > .192 J_0(0) P_Q
using just the first five nonnegative terms. The middle-kernel improvement on that cube is >4/15 with the same actual shape geometry; it also has no center dependence.

## Bound the entire actual pin phase, even at the singular center

We show M=∫ n Jtot Π db/(C_i−b_i)<360 J_0(0) P_Q uniformly in m. The earlier bound by products of unregularized FULL pin masses cannot be used near a zero pin. Instead choose i to be the axial pin closest to zero. The two OTHER pins have absolute axial value ≥h/2 from their spacing; h/2≥log(6/5) on the stated range, so C≥61/60. Their full pin masses divided by cube masses are at most
 C log[(C+1)/(C−1)] ≤ (61/60) log121 <6.
Indeed cube mass≥1/C by the log series (or convexity), and C log[(C+1)/(C−1)] is decreasing by its positive expansion in C^(-2). This estimate does not require the two densities to be equal.

For the closest pin, keep actual geometric damping. On an edge of axial separation d, D≥d and the exact Fermi identity gives
 exp(−D)=c_i c_j [1+exp(−2D)]/[2(cosh d−b_i b_j)]
        ≤ c_i c_j K_d,
 K_d=[1+exp(−2d)]/[2(cosh d−1)].
Since the three axial gaps are h,h,2h, decreasing K and exp h≥149/100 give K_h²K_(2h)<256 by the exact rational check. Hence n≤256 Π c_i²≤256 c_i² on the chosen pin. Also n≤exp(−4h)<1/5 and Jtot<5J_0(0) as before. Thus it suffices to integrate R(b)=min(1/5,256(1−b²)) against that ONE pin. Symmetry gives for every C≥1 (including C=1 with the phase regularization)
 C ∫_(-1)^1 R(b)/(C−b) db ≤ 2∫_0^1 R(b)/(1−b²) db
 ≤ (1/5)log4095+1/4 <2,
where the last estimate splits at b=1−1/2048. The first integrand denominator bound follows from C²/(C²−b²)≤1/(1−b²). Thus the chosen pin's phase-weighted integral divided by its cube pin mass is strictly <2. Multiplying the two ordinary pin factors and the exact Jtot bound proves M/(J_0(0)P_Q)<5·2·6²=360. This is actual same-owner finite control, with no absolute pin-mass divergence left. At exact zero pin, even the absolute signed score is integrable since K_w is uniformly bounded at fixed axial gaps; this defines the unnormalized conditional statement there.

## Sign

The exact opposite-score threshold function T(r)=r−1/r+(r²−r)/(r³+1) increases to 1 at r_*. The previous normalized signed lower is
 E−A > P·M[−L0(1/T−1)+(4/15)M_Q/M],
 L0=2sinh h≤5/6.
At the rational left edge r=1497/1000 the debt is <.000129; the uniform same-owner gain is >(4/15)·.192/360>.000142. Hence the entire actual height-integrated regular score is strictly negative for every center m as asserted, even below the pointwise barrier. All inequalities use exact rational checks and positive analytic bounds, no quadrature. The global full-axial regular sign and endpoint remain unresolved, with no publication.
