# Exact Dirichlet normalization for the true two-site B radial batch

Let \(\rho=(2/\pi)(P_0P_3)^{3/2}P_5\) be the physical normalized
two-site density for the spare coefficient, so
\(\|\rho\|_2^2=15/(1024\pi)\). This improves the radial energy
uncertainty by factor sixteen, not a whole-period statement.

With positive-sign differential convention \(\Delta=\operatorname{div}
\nabla\), each \(\Delta\log P_a=-1\) (check \(P_\infty\propto y\)
in the upper half-plane, and use isometry). Thus
\(\Delta\log\rho=-4\). The identity
\(\Delta\rho^2=-8\rho^2+4|\nabla\rho|^2\) integrates to zero.
For rigor, integrate against smooth radial cutoffs exhausting
hyperbolic space; \(|\nabla\rho|\le4\rho\) and \(\rho\in L^2\)
so the integration-by-parts boundary error
\(\int\nabla\chi\cdot2\rho\nabla\rho\) tends to zero by bounded
cutoff gradients and \(L^2\) exterior decay. Consequently
\[
                   \|\nabla\rho\|_2^2=2\|\rho\|_2^2 .
\]

Let \(v\) be uniform on the circle of unit tangent directions at p.
For each distance r, by Cauchy along the geodesic and invariant
Liouville measure on the unit tangent bundle,
\[
 \int dA_p\,\mathbb E_v|\rho(\exp_p rv)-\rho(p)|^2
 \le r^2\cdot\tfrac12\|\nabla\rho\|_2^2
 =r^2\|\rho\|_2^2 .
\]
One direct invariance verification uses upper half-plane coordinates
\((x,y,\theta)\), where the geodesic vector field is
\((y\cos\theta,y\sin\theta,-\cos\theta)\); its divergence against
\(y^{-2}dx\,dy\,d\theta\) is zero. The angular average of the
squared directional derivative at a site is exactly half
the squared gradient. The Cauchy-geodesic step and subsequent
direction and position averages are nonnegative and finite.

Insert this into the exact homogeneous radial energy identity.
For any positive radial integrable k with finite distance second
moment, the energy correction is bounded by
\[
 \tfrac12\|\rho\|_2^2 \int k(d)d^2\,dA
\]
instead of the prior bound with 8 replacing 1/2.
For the third-difference radial batch, use \(d^2\le2(H-1)\)
as before: the lower now is \((15/512)(M_0-M_1)\), with upper
\((15/512)M_0\). Without changing the prior exact M0,M1 code
or C++ compact trace, replay the new standard-library helper
ht_mixed_K5_B_radial_shift_dirichlet_mass_20261221.py with args 6 2048.
For shift 1/64 its exact outward lower rises substantially while
the upper is identical; this is an independent improvement of
the all-support residual, valid for adding to the same g kernel.
For the earlier sharp distance cap its error coefficient is
now \(15\delta^4/4096\), again exactly factor sixteen smaller.
No density derivative has been estimated from samples.
