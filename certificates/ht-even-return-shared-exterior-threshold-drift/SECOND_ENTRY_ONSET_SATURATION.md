# Quantitative lower-branch birth near the limiting second gauge

Keep the same shared exterior/source perturbation box and the all-count second-entry proof. Write t=1/r, y=1/g, z for the lower simple limiting zero (the limiting second gauge is g_*=1/z), and y_2(t) for the reciprocal gauge of the second axis entry. The value at a finite-count axis entry is zero and is not a positive raw source.

For every allowed shared coefficient vector the joint analytic lower branch satisfies
   y_2(t)=z−a t+L t²+O(t³),
with rigorous strictly outward intervals
   a ∈ (0.01104961,0.01370274),   L ∈ (0.03251816,0.10453913).
Unlike a sign extrapolation from the archived source, these bounds include simultaneous independent ±10^−9 perturbations of the 36 normalized triangular monomial coefficients. They therefore hold on the matched shared 20D physical neighborhood within 10^−1089. The limiting zero lies in the rational bracket (159257/40960000,5191/1310720). All asymptotic remainders below can be chosen uniformly across the shared coefficient box on each bounded offset range, with no optimized radius or remainder constant claimed.

## Count of first positive lower root

For g just above g_* set δ=z−1/g>0. The monotone second threshold has one formal real crossing count r_c(δ) tending to infinity, obtained by inverting δ=a t−L t²+O(t³). It obeys
   r_c(δ)=a/δ−L/a+O(δ).
At the actual integer counts the lower branch is positive exactly for r>r_c(δ) (for sufficiently small δ); in particular its first count is floor(r_c)+1, including if r_c itself is an integer. The existing strict threshold ordering excludes any earlier accidental positive lobe.

In the original gauge distance Δg=g−g_* one gets a sharper sign on the constant:
   r_c = a/(z² Δg) + [a/z−L/a] + O(Δg),
   a/z−L/a ∈ (−4.66856166,−0.07390819).
The strictly negative correction applies to the **real interpolated onset count**, not to a floor-rounded integer intercept. It follows from the same root-conditioned cubic that fixes the second threshold's negative 1/r² coefficient, not by independently subtracting the broad positive quantities.

## Saturation and first-integer spacing

Let h(t,y) be the analytic small root in the centered coordinate h=ξ/r+y. For each fixed bounded real s≥0 put r=r_c+s. Then
   ξ_lo(r_c+s, y) = δ s [1+O(δ)],
   ξ_lo(r_c+s, y)/(r_c+s) = (δ²/a) s [1+O(δ)].
At s=0 both are exactly zero. At the first physical integer, s belongs to (0,1]; it can be arbitrarily small, so there is no uniform positive multiple of δ bounding that first raw root from below across all nearby gauges. The multiplicative error above nevertheless remains uniform even as s→0. A bounded number of subsequent raw roots are spaced δ[1+O(δ)] per count and the corresponding normalized roots are spaced (δ²/a)[1+O(δ)]. Larger-scale saturation: if δ→0 and rδ/a→ρ>0, then the continued raw root differs from a(ρ−1) by o(1), and (ξ_lo/r)/δ→1−1/ρ. For ρ>1 the branch is eventually positive and for ρ<1 it is absent. The equality limit ρ=1 by itself does not decide positivity; the offset law resolves that finer scale.

Indeed h(t,y)=z+A(y)t+F_2(y)t²+O(t³) with A(z)=−a. At fixed y=z−δ the raw root equals rδ+A(y)+F_2(y)/r+O(r^−2), and its derivative in formal real r is δ+O(r^−2) by analyticity. For bounded offsets from r_c, r^−2=O(δ²). Integrate this derivative from the exact zero at r_c to r_c+s, producing the claimed uniform relative estimate even for arbitrarily tiny s. Dividing by r_c+s gives the normalized estimate. For the scaling limit use rδ/a→ρ, A(y)=−a+O(δ), and r^−1=O(δ). All these branches are mathematical continuations; only integer counts, positive gauge and strictly positive raw source are physical.

Uniformity uses the compact accepted scalar box enlarged by the stated coefficient perturbations. The previously directed positive F_h tube near the limiting lower root stays strictly positive with compact margins, so the implicit h(t,y), its bounded derivatives through the required order, and the axis inversion all have a common local parameter neighborhood (and a stays uniformly away from zero). No uniform-in-count numerical integration is assumed.

## Exact coefficient proof and replay

Use B(t,y)=F(t,y,y), and at (0,z) put D=B_y>0, X=B_t>0, Y=B_yy, W=B_tt/2, J=B_ty. Then
   a=X/D,
   K=WD²−XJD+X²Y/2,
   L=−K/D³,
   a/z−L/a=(X²D+zK)/(z D² X).
The latter numerator remains strictly negative in the joint box, while K stays strictly negative and D,X positive. The exact verifier isolates the lower limiting root anew using the perturbed boxes, eliminates A0 via R(z)=0, and uses shared centered affine arithmetic with exact interval remainder in two rational covering cells. It has no reliance on estimated widths of independent large terms. It verifies the lower critical-window sign under these perturbations and does not re-test the upper gauge.

Run python second_entry_onset_portable.py axis_exterior_portable.json with sibling axis_exterior_portable.py. Same pinned scalar input projection, standard library only. No new quadrature, source-evaluator launch, active-width computation or external write. Numerical strings above are deliberately outward from exact terminating rational bounds printed by the replay.
