# Eventual adjacent upper-source crossings near the limiting first gauge

Scope: the same fixed exterior, physically fully integrated even-path family; actual counts are positive integers r, loop count 8+2r. For every sufficiently large r, the upper positive source branches at counts r and r+1 intersect exactly once over the gauges g∈(.2,.5) where both branches exist. The crossing is transverse. Their crossing gauges approach from above and tend to the first limiting critical gauge g*=1/z_H, where z_H is the larger positive simple root of the limiting pure polynomial. The common **raw** source at the crossing tends to a finite strictly positive value a1(z_H), certified in (7.72149,19.58567). This is eventual, with no claimed numerical onset count.

Write y=1/g, t=1/r, w=xi/r, h=w+y. The fixed actual normalization is P_r(z)=10^28 r^(-7)Q(r,rz,0). Use H(t,h,y)=E P_r(h+y(X_r−1)) for integer counts and its exact polynomial extension in t,h,y by centered moments; the extension has no noninteger physical interpretation. Let P0(h)=H(0,h,y) and D=P0′(z_H)<0. Since P0 is independent of y, the implicit function theorem and compactness of y∈[2,5] give one analytic h(t,y) near z_H for all sufficiently small |t|, with common t radius and smooth derivative estimates uniform in y. Its power series begins
  h(t,y)=z_H+a1(y)t+a2(y)t²+O(t³).
The corresponding w=h−y is the physical upper branch wherever it is positive for integer r, by the already proved phase result, the negative source derivative, and the nonzero prefactor preserving roots. At its axis threshold, y_H(t)=z_H+a1(z_H)t+O(t²) by the same implicit function argument applied to h(t,y)−y=0.

With u=t/(1+t)=1/(r+1), analytically continue the adjacent raw difference as
  Delta(t,y)=h(u,y)−y+[h(u,y)−h(t,y)]/t.
The numerator quotient has no singularity at t=0 since u−t=O(t²). Directly substituting the analytic power series, uniformly in C¹ with respect to y, gives
  Delta(t,y)=z_H−y−a2(y)/(r(r+1))+O(r^−3).
The order-t term cancels exactly. Hence Delta_y→−1 uniformly on [2,5]; Delta(t,2)>0>Delta(t,5) eventually. This gives a unique transverse formal crossing and
  y_r=z_H−a2(z_H)/(r(r+1))+O(r^−3),
  g_r=1/z_H+a2(z_H)/(z_H² r(r+1))+O(r^−3).
The independently certified fixed-limiting-gauge raw expansion (see the separately verified [fixed-critical second-order signs](../ht-even-return-critical-second-order/README.md)) reads xi_r(z_H)=A+F/r+O(r^−2). But xi_r(z_H)=r(h(1/r,z_H)−z_H), identically, so F=a2(z_H). Its exact 2.690<F<18.035 test therefore implies y_r<z_H and g_r>1/z_H for every sufficiently large r. The actual real gauge derivative of the raw difference at the crossing tends to z_H²>0. Both r and r+1 positive-source branches exist there: their y-axis thresholds exceed y_r by a1(z_H)/r+O(r^−2), and a1(z_H)>0 is separately verified below. Each common raw source tends to a1(z_H), by substituting y_r and t in r(h−y). Every other simultaneous positive branch point in this gauge range corresponds to the same analytic upper branch (use the proved all-count phase and the large-count entry brackets); uniqueness of Delta then excludes any additional crossing. For large r, on the jointly positive portion, the larger-count raw root is smaller below g_r and larger above it.

To certify the sign of a1 without any new integrations, write P_j(z)=sum_k [t^j]c_k(t) z^k. On the line h=y=x, define E(x)=P1(x)+x² P0″(x)/12, T(x)=P1′(x)+x²P0‴(x)/12 (derivative in h at fixed y, not the derivative of E), and K(x)=P2(x)+x² P1″(x)/12+x⁴P0^(4)(x)/288. Then
  a1(z_H)=−E(z_H)/P0′(z_H),
  a2(z_H)=−[K(z_H)+T(z_H)a1(z_H)+P0″(z_H)a1(z_H)²/2]/P0′(z_H).
The exact verified O5/T0/T1 family affine coefficients (including corrected r3) give strict opposite signs for P0 at 3.63151 and 3.86287. Cover this bracket by 48 rational cells, discard any cell with strict P0 sign throughout, and bound D,E,T,K and P0″ by exact affine Bernstein on remaining cells. D is strictly negative throughout all retained cells. Exact interval operations give the stated open a1 enclosure and −701<a2<348. The coarse independent a2 enclosure does not determine its sign. The above stronger positive bound uses exact elimination of the limiting root relation before the nonlinear arithmetic; it is a separate pinned dependency. No finite r cutoff or extrapolation to lower branches is assumed.

## Independent compact replay

Run:
~~~sh
python3 replay.py ../ht-all-even-return-physical-phase/phase_inputs.json
~~~
The exact Bernstein sign and ratio check independently reproduces the common-source limit enclosure. The separately linked second-order proof, not the weaker direct estimate of a2 above, certifies the side of the gauge approach. No raw or width integration is rerun.
