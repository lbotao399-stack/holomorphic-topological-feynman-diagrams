# The limiting second gauge has the opposite straight-window sign

Use the same fully integrated signed fixed-exterior even-return family. Let z be the **lower** simple positive root of the limiting polynomial R, y=1/g0, t=1/r, h=ξ/r+y, H(t,h,y)=G_t(h−y,y), and B(t,y)=H(t,y,y). Let A=−B_t(0,z)/R′(z)<0 as in the [fixed-gauge root proof](../ht-even-return-critical-source-window/README.md). Here the sign of R′(z) is positive, unlike at the first gauge. The analytic source root near z extends outside the positive-source region; count it as physical only when ξ>0.

The exact second-order conclusions are:
1. At the fixed limiting second gauge y=z, the continued lower raw source is ξ=A+F/r+O(r^−2) with **F∈(0.03178349,0.10419056)**. It is negative eventually (and the all-count axis monotonicity already excludes a positive lower branch at this gauge for every finite count). The positive upper branch is distinct and persists. The virtual lower root approaches its negative limit from above.
2. The actual moving second-gauge axis is y_second(r)=z+A/r+L/r²+O(r^−3), **L∈(0.03241984,0.10497594)**. Hence on the **exact straight equality path** y=z+A/r the lower raw source is L/r+O(r^−2)>0 eventually. This is the opposite sign from the limiting first-gauge straight window. More generally y=z+A/r+η/r²+o(r^−2) gives ξ=(L−η)/r+o(r^−1), so η<L gives an eventual additional positive branch, η>L does not; equality at this second order is not decided.
3. The second entry g_second(r)=1/y_second(r) has negative 1/r² coefficient, rigorously in **(−3769.00952935,−54.59593053)**. Independent separate intervals for the positive A²/z³ and negative −L/z² do not certify that sign.

To verify these results, use the notation of the [limiting first-gauge proof](../ht-even-return-critical-second-order/README.md):
  D=R′(z)=B_y>0, X=B_t, Y=B_yy, W=B_tt/2, J=B_ty,
  Kf=W D²−X(J−zY/6)D+X²Y/2,   K=WD²−XJD+X²Y/2.
All derivatives are evaluated at (0,z). Then F=−Kf/D³ and L=−K/D³. The gauge coefficient combines exactly, before enclosure:
  A²/z³−L/z² = [X²D+z K]/(z³D³).
The analyticity, gauge-window orientation, and relation H_th=B_ty−zR″/6 are as in the first-gauge proof. With D>0 and z>0, the three claimed signs follow from Kf<0, K<0 and X²D+zK<0.

The exact low-root relation eliminates A0=−Σ_(j=1)^7 A_j z^j before evaluating any derivative, so no division or z scaling is needed. The old A0 box is retained for the initial rational limiting low-root isolator. The accepted O5/T0/T1 and predecessor covariance-neutral affine primitives feed the exact shared centered arithmetic from the first-gauge replay; there is no new quadrature. Bisection in z alone into two closed rational leaves suffices, with all other independent primitive intervals kept unchanged. The replay checks exact derivative and nonlinear numerator signs on both leaves, then applies positive-denominator quotients and strict outward rational display. This proof does not determine a higher-order transition when η=L or extend the family beyond the fixed exterior.

Independently replay:
~~~sh
python3 replay.py ../ht-all-even-return-physical-phase/phase_inputs.json
~~~
The compact replay uses the independently enclosed limiting low root, eliminates A0 by its exact root identity, reconstructs raw moment Taylor rows from the directed shared coefficients, and applies exact centered-affine arithmetic on the two covering leaves. No raw integrals or new propagation enter the replay.
