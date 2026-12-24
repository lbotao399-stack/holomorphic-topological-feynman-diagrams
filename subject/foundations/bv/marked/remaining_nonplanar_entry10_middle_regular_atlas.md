# Residual middle atlas and a signed regular compact box

Use \(r=|u|,\ s=|v|\), \(c=(c_u,c_v)\) where \(c_u,c_v\in[-1,1]\) are the polar cosines about the unit \(p\), and \(x=\cos\phi\in[-1,1]\) is the relative azimuth cosine (arcsine measure). Then
\[
 b=\sqrt{r^2+1-2r c_u},\ d=\sqrt{s^2+1-2s c_v},\quad
 \rho_u=r\sqrt{1-c_u^2},\ \rho_v=s\sqrt{1-c_v^2},\quad
 z_u=rc_u,\ z_v=sc_v
\]
(the \(z_u,z_v\) in this geometric chart denote axial heights only, not the original dynamical holomorphic coordinates), and
\[
 |u-v|^2=(\rho_u-\rho_v)^2+(z_u-z_v)^2+2\rho_u\rho_v(1-x).
\]
The prolate variables for the known boxes are \((\xi_u,\eta_u)=(r+b,r-b)\), \((\xi_v,\eta_v)=(s+d,s-d)\). This marks the certified disjoint pieces and the exact remaining geometry without relying on any estimate of its sign.

## Atlas with no double counting

1. Remove the certified entire exterior \(\max(r,s)\ge64\), then the certified middle annulus \(\min(r,s)\ge8,\ \max(r,s)<64\), leaving \(\max<64,\min<8\).
2. On that remainder remove the four certified joint focal boxes at radius \(\delta=1/8\): \((r,s),(r,d),(b,s),(b,d)\le(\delta,\delta)\) respectively. The same-focus and opposite-focus large-box certificates are disjoint; do not add nested signed controls or tiny absolute budgets. There is at most one small focal distance per vertex since the focus separation is 1.
3. Remove the positive separated prolate box \([2,5/2]\times[3/4,1]\) for u and \([9/8,3/2]\times[-1,-3/4]\) for v. Its older small tensor-Gauss patch is already contained. All these removals have full azimuth.
4. Remaining **unintegrated** separated focal strips are four domains: one \(x_{\rm pos}\in\{u,v\}\) lies within \(\epsilon(y,F)=\min(1/8,|y-F|/8)\) of a focus \(F\in\{0,p\}\); the other position \(y\) has both focal distances at least \(1/8\). Still intersect \(\max<64,\min<8\) and exclude prior certified boxes. In particular, the lower-v strip **does overlap** the positive separated prolate box where \(s=(\xi_v+\eta_v)/2<1/8\); allocate this polygon to only one enclosure. The relevant pair of focal radii in chart 4 is \( (r,b)\) or \((s,d)\) for the active vertex, and \(s,d\) or \(r,b\) for the retained. This condition keeps the existing single-focus Taylor radius at least twice the integration radius, and gives algebraic piecewise endpoints in the retained prolate distances. No source or angular integral over these enlarged strips is being discarded or claimed evaluated.
5. The **regular focal-trimmed residual**, after allocating the four strips, has \(r,b,s,d\ge1/64\) uniformly; further inequalities from the earlier subdivisions are retained, so the complement is disjoint. The mixed diagonal is \(r=s,\ c_u=c_v,\ x=1\). For a paving one can separate an axial collar (\(\min\rho_u,\rho_v\) small) from off-axis charts and on the latter use the earlier symmetrized Frobenius logarithmic decomposition. The regular descriptor is focal-trimmed, not a claim that the mixed diagonal or axes are harmless without a chart or explicit error. Axial and mixed-diagonal budgeting and the four separated strips remain the main unresolved geometry.

## One nontrivial signed regular box

Rationalize each prolate pair with \(\xi=(1+w^2)/(1-w^2)\) and \(\eta=h(1-y^2)/(1+y^2)\), \(h_u=+1,h_v=-1\). Use the box centered at \((w_u,y_u,w_v,y_v)=(23/64,21/32,19/64,47/64)\) with halfwidth \(1/64\) in all four variables and full azimuth. It lies in the regular residual and is disjoint from all previously certified pieces: the u prolate \(\xi\) is near 1.3, the shape radii are comparable and below 1, and every focal distance exceeds \(1/8\) on the box. This box is on the **negative** side:
\[
 [-1.6959720,\;-1.6882110]\,10^{-10}
\]
for its complete normalized affine contribution. It is not the sign of the entire regular region.

Use the exact degree-five projector and order-16 tensor Gauss with rational root brackets and outward beta moments, as for the previous compact prototype. The cold point-quadrature weighted-mean enclosure was \([-0.00017748850524038838,-0.00017736880496802023]\). Here the meridional squared distance at the chart center is a better geometric Cauchy bound than \(|r-s|^2\). For each of the four variable disks of radius \(3/64\), the others ranging over the real box, let \(D_{\rm mer}>0\) be center meridional distance. Let \(\Delta\) bound combined cylindrical displacement. The squared complex mixed denominator differs from its real center value \(D_0^2\) by at most \(2D_0\Delta+\Delta^2\), uniformly in azimuth. Since \(D_0\ge D_{\rm mer}>\Delta\), the absolute lower bound is at least \(D_{\rm mer}^2-2D_{\rm mer}\Delta-\Delta^2\); use an exact rational upper bracket for \(D_{\rm mer}\) in its negative term. This sharpens the older worst-radius estimate and leaves positive checked bounds in all four directions. Integral-minus-Gauss normalized mean error is below \(3.470395\cdot10^{-7}\) by a Cauchy geometric series through degree 31 and tensor telescoping. Multiplying by the exact box volume gives the stated signed interval.

The sibling takes arguments `16 64` and was run with OPENBLAS_NUM_THREADS=1; its binary64 dot/error guard and rational root, branch and disk checks are the same as the independently audited earlier prototype. The one-box runtime was about 65 seconds with other replays running. This validates a negative regular region and a tighter analytic cylinder guard, but does not fulfill the remaining global shape enclosure.


[Signed regular box replay](remaining_nonplanar_entry10_middle_regular_atlas.py).
