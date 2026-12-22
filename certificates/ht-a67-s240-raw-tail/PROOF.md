# Analytic transfer from reciprocal count zero

## Pinned inputs and actual branch


- Commit 48f814dfd11c47401e56006f31d0c5fc4a0899c6, certificates/ht-even-return-quantitative-crossing-separation: convex.py blob 8edbb900016306afa94dc5623654daaba23d434f proves real reciprocal 0 <= t <= 1/160 on the local tube containing y=z; check.py blob a096070b9a00a979a4cbb2b1219d8d561ae42090 checks 41/50 < h_tt < 29, and ratio.py blob f009b71bb8f2adaa65f8bb90f85fbc7b245cf3ce supplies the simple physical tilted high chart. The convex bootstrap also gives 41/4 < A < 62/5 at A=h_t(0,z). At fixed z, 0 <= (h-z)/t-A < (29/2)t; this suffices to enter the continuation chart. No archived finite high-entry interval below t=1/160 is extrapolated.
- Commit 8dacc18b6e4cbec79656008f7b13aa2cd4356022, certificates/ht-first-eight-s128/r78/check.py, blob 9f28e2001a8f26a494a1df860fdd8290d338e2b6: fixed low-to-low polynomial comparison on the closed shared-input detuning strip 0 <= z-y <= 1/96. The high-count variable is absent from these inequalities. Use the comparison pointwise to rank the two crossing y values, not an integer-order theorem to claim continuous monotonicity.
- From the latter commit, certificates/ht-even-return-shared-exterior-threshold-drift/axis_exterior_portable.json and certificates/ht-first-eight-s128/high-entry/affine_inputs.json, respectively the OLD and ALIGNED inputs, SHA-256 9afbe410c752a199b3375c4b8403166e4a7188f251ed60d15d83087e3c3bba04 and 02822b98d1db0d10f38b2fb90013332943bc82a1099b000534e529a751d43bef. Preserve original bytes, including final LF.



fixed-z convexity and 41/4<A<62/5 start v=(h-z)/t inside [10,13]. By wide chart, decreasing y by E=7/800 changes v upward by less than (16/5)E, still strictly inside [10,13] using 62/5+(29/2)/240+(16/5)E<13. H_h does not vanish there. Independently using 0<h_tt(t,z)<29 (on axis only), Taylor gives 0<=v(t,z)-A<(29/2)t. Hence 0<=v-A<(29/2)/240+(16/5)E<.09 on the genuine branch. The narrow high derivatives can now be used, without presupposing them to enter their own tube. At y=z endpoint high-minus-low is <29/(480)-.67<0; at y=z-E it is >240E-.92-9.39E>0. Derivative is -1/t-k+ell, strictly negative. Fixed-low 7–8 contrast from earlier pin applies on [0,1/96] including E; gives y7<y8. Published cap and contrast pin 8dacc18b6e4cbec79656008f7b13aa2cd4356022; separate axial convexity pin 48f814dfd11c47401e56006f31d0c5fc4a0899c6. These predecessor pins should accompany the packaged continuations; old order by itself is not the argument.

The verified fixed-entry signs give \(.73<\Delta_7<.92,.67<\Delta_8<.85\), slope windows \((8.25,8.34)\) and \((9.31,9.39)\), and \(0<G=L_7(z)-L_8(z)<.089\). The fixed-entry shared projected slope difference lies between \(41554/40000\) and \(43166/40000\). Applying the two verified low curvature caps \(31/50\) over \(E=7/800\) permits each slope to move by at most \(217/40000\); hence the differences used below are strictly between \(1.028\) and \(1.09\), at both common and distinct positions. The lower bound is shared-tuple, not a difference of independent extrema. The narrow chart verifies \(-3<h_y/t<0,-3.6<h_{ty}<0,-1<h_{yy}/t<0\) on the actual off-axis strip. Use \(0<h_{tt}(t,z)<29\) only at the axis. The exact limiting guard \(S(0)<-7/50\) follows from the 96-node typed cover (six empty, 23 direct product and 67 paired).

## Signed scalar comparison


Fix actual common primitives and errors. Put \(f=(h-z)/t,\ A=h_t(0,z),\ k=-h_y/t,\ W=f-h_t\), \(L_r(y)=\Xi(1/r,y),\ \ell_r=-L_r'\), \(\delta_r=z-y_r,\ T_r=\delta_r/t,\ P_r=\delta'_r(t),\ \Delta_r=L_r(z)-A,\ J_r=L_r(y_r)-L_r(z),\ F_r=h_t(t,y_r)-A\). Here a prime on \(L_r\) means a y-derivative. Along the crossing,
\[
D_r=1+t(k_r-\ell_r),\quad
D_rP_r=T_r+W_r=\Delta_r+J_r-F_r.
\]
At y=z, the signed high-minus-low crossing expression is negative by \(f(t,z)-A\le29t/2<.67\); at y=z−E it is positive by \(sE\ge2.1 >.92+16E\). Its y derivative is strictly negative by the accepted slope bounds. Thus the true real branch lies inside \((z-E,z)\), where the fixed-low pointwise contrast applies. Also \(P_r>0\), because \(F_r\le (29+3.6T_r)t\) is uniformly smaller than \(\Delta_r\). At the actual crossings,
\[
T_{7},P_{7}<.989,\qquad T_8,P_8<.922,\qquad T_8>.598,\ P_8>.528.
\]
For example, \(T_r\le d_r/(1-M_rt)\) and \(P_r\le d_r/(1-M_rt)^2\); the lower bounds follow from \(T_8\ge\Delta_8-(14.5+3T_8)t\) and \(P_8\ge[\Delta_8-(29+3.6T_8)t]/(1+3t)\).

Write \(\eta=y_8-y_7>0,\ T_\eta=\eta/t,\ \eta_t=P_7-P_8,\ H_*=1-8.34t\). Since \(0<k_y<1,\ |W_y|<3.6\), and \(0<\ell_8-\ell_7<1.09\), the common high source identity and the difference of the two equations above give
\[
T_\eta\le\frac{.089+1.09\,.922t}{H_*}<.097,\quad
\eta_t\le\frac{(1+3.6t)\,.097+(1.09+E)\,.922t}{H_*}<.107,\quad
\eta_t\ge-\frac{1.09\,.922t}{H_*}>-.005.
\]
In particular no sign assumption \(\eta_t\ge0\) is needed.

Let \(S(t)=\ell_7(y_7)P_7-\ell_8(y_8)P_8=\partial_t(U_7-U_8)\). Expand \(P_r-\Delta_r=J_r-F_r+t(\ell_r-k_r)P_r\) and subtract \(S(0)=\ell_7(z)\Delta_7-\ell_8(z)\Delta_8\). Bound the six pieces as follows:
- Sum of the positive excess interval in \(\ell_7J_7-\ell_8J_8\) and the excess slope-squared response: \(8.34^2(T_\eta+\max(0,\eta_t))t\). For the negative portion, integrate the same-position slope difference over \([y_8,z]\), then combine with the signed factor \(\ell_7(y_7)-\ell_8(y_8)\). Together with the squared response this gives \(-1.028(8.25+9.31)(T_8+P_8)t\).
- On the heating term, \(F_7\ge F_8\ge0\) because \(h_{ty}<0\) and \(y_7<y_8\). Therefore \(\ell_8F_8-\ell_7F_7\le1.09(29+3.6T_8)t\).
- The signed \(k\) term contributes at most \(t[3\cdot1.09P_8+E\cdot8.34P_8+3\cdot8.34\max(0,-\eta_t)]\), using \(0\le k_8-k_7\le E\).
- Curvature of the two low branches shifts their fixed-entry slopes by a contribution of at most \(.62(T_7\,.92+T_8\,.85)t\).

Thus the exact coefficient of the uniform error is at most
\[
8.34^2(.097+.107)+1.09(29+6.6\cdot.922)+.00875\cdot8.34\cdot.922
+3\cdot8.34\cdot.005+.62(.989\cdot.92+.922\cdot.85)
-1.028(8.25+9.31)(.598+.528)=33.34842127<33.35 .
\]
The rational check in `check-transfer.py` reproduces the displayed combination. Therefore \(S(t)<-.14+33.35/240=-1/960<-1/1000\). The \(s\)-derivative of the physical raw-source gap is \(-S(t)/s^2>1/(1000s^2)\). The published finite slab joins this bound at the same physical simple branch. No result is asserted below 128 or for another pair.