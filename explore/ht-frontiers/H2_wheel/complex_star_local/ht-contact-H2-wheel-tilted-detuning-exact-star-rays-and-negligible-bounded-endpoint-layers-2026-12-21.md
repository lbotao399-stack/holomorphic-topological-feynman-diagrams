# Exact star rays and negligible bounded endpoint layers on the physical tilted path

For the same detuning \(a=i,\ T=i\epsilon,\ b=-(1-\epsilon)(1+i)/2\), \(0<\epsilon<1\), the two real split-star zero rays are explicit:
\[
 U=0:\quad (x,y,z)=(s,s/(1-\epsilon),s),\quad 0<s<1-\epsilon;
 \qquad
 V=0:\quad (x,y,z)=(s,(s-\epsilon)/(1-\epsilon),s),\quad \epsilon<s<1.
\]
Indeed dividing \(U\) by \(abxyz\) gives \(1/z+(1/b)/y+(1/a)/x\), with \(1/a=-i\) and \(1/b=-(1-i)/(1-\epsilon)\). Its real and imaginary parts give exactly the bright ray. The dark ray is its reflection. On these rays the companion values are respectively \(V=i\epsilon(1-s)\) and \(U=i\epsilon s\), and the normal determinant of \((\Re U,\Im U)\) with respect to \((x,y)\) on the bright ray is \(-\tfrac12(1-\epsilon)s^2\). The dark determinant is obtained by \(s\mapsto1-s\).

The dark ray crosses the **single** face \(y=0\) transversely at \((\epsilon,0,\epsilon)\): its \(y\)-derivative as \(s\) varies is \(1/(1-\epsilon)\ne0\). The bright ray similarly crosses \(y=1\) at \((1-\epsilon,1,1-\epsilon)\). At fixed nonzero detuning these are not ambiguous pairings with the half-space indicator. In the smooth zero chart \((w=V,s)\) near the \(y=0\) crossing, the half-space is \(s\ge g(w)\) for smooth real \(g\); integrating a compactly supported smooth test along \(s\) first gives a smooth transverse test for the canonical homogeneous finite part. The companion \(U=i\epsilon^2\) at the crossing is on its regular branch. This supplies an actual transverse distribution-level definition at the face crossing; it does not assume that multiplying point distributions with a discontinuous boundary test is always allowed.

## Bounded full-vertex scaling gives no \(\epsilon^{-1/2}\) mass

For either vertex choose a smooth compact cutoff in the scaled coordinates \(Y=X/\epsilon\) (or \(Y=(1-X)/\epsilon\)), and keep the physical positive octant. In a bounded rescaled bright-end chart,
\[
 U=\epsilon^2 U_\epsilon(Y),\qquad
 V=\epsilon V_\epsilon(Y),\qquad
 V_\epsilon(Y)=i-L_\epsilon(Y)+\epsilon U_\epsilon(Y).
\]
Here \(L\) is the linear form in the complementary-star expansion. The limiting scaled bright ray is \(Y_x=Y_y=Y_z\), on which \(V_0=i\). The limiting dark ray is \(Y_x=Y_z=Y_y+1\) and there \(U_0=iY_x\). These loci are separated on every bounded scaled domain, and the latter meets only the face \(Y_y=0\), in the transverse manner just described. Thus the two singular factors can be paired separately and uniformly with smooth local changes of coordinates for small \(\epsilon\); the regular opposite factor stays away from its principal cut near each respective ray. Away from these rays and the coordinate axes, the bounded integrands converge off the cut surfaces.

Near the scaled origin \(U_\epsilon\) is homogeneous quadratic, \(V_\epsilon\) is regular and near \(i\). Introduce the real radial coordinate \(\rho=Y_x+Y_y+Y_z\) and the positive simplex direction. Around the bright direction use the uniform transverse angular finite-part chart. Along an axis of the simplex the two leading complex terms in \(U_\epsilon\) are non-antipodal uniformly (the three precursor phases are constant here), so their sum is bounded below by a constant times that axis's two small coordinate sum. The exact compact numerator pair exponents are at least five, giving absolute angular integrability there for the inverse power \(11/2\). For the radial variable each source row's outgoing shape degree plus twice its remaining bright-star power is at least nine:
\[
 d_{\rm out}+2p=9\quad(M=4),\qquad
 d_{\rm out}+2p=M+5\ge10\quad(M\ge5).
\]
Thus the radial factor near \(\rho=0\), after the \(\rho^2d\rho\) measure and the \(\rho^{-11}\) bright inverse, is integrable even at the bright vertex. The same reasoning holds for the reflected physical endpoint. These local pairing bounds are uniform for every fixed bounded scaled test set.

For the exact source row with angle total \(K=k+l\), \(M+N+K=18\), the angular coefficient is \(O(\epsilon^{\min(K,9/2)})\). The row's total \(\epsilon\)-power with inverse stars and the full \(\epsilon^3\) split volume is
\[
 d_{\rm out}+2p+q+\min(K,9/2)-\frac{27}{2},
\]
where \(p=\max(M-5,0)\), \(q=\max(N-5,0)\), and the outgoing degree is \(15-M-2\mathbf1_{M=4}\). The first three terms equal \(18-K\), except for \(N=4\), when they equal \(19-K\). Because \(K\le7\), the displayed exponent is at least \(2\) for every original physical row. Therefore every fixed **bounded** rescaled endpoint test contributes \(O(\epsilon^2)\) under this local canonical pairing. It cannot change the interior \(\epsilon^{-1/2}\) coefficient.

This does **not** remove the longitudinal trim uniformly. Matching regions with \(\epsilon\ll s\ll1\), their reflections, and complete boundary partitions still need estimates. No claim about the full unlocalized wheel leading coefficient is made merely from these compact scaled endpoint bounds.
