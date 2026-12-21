# Joint k=2 reconstruction across the leading narrow anchor transition

This is a constructive four-fixed-width conditional theorem. Fix a positive annulus [a,b], a location separation Δ>0 and an absolute weight floor. Normalize two ordered signed atoms by TV=1 and first weight positive. There is a fixed neighborhood |U0|≤κ of the leading inverse-moment transition, fixed four positive sufficiently narrow widths, and a reconstruction from their projective readings with parameter error ≤Cε for sufficiently small absolute projective angular noise ε. The estimate is uniform throughout that transition neighborhood, including U0=0, with constants depending on the fixed annulus/gap/floors and chosen widths. No determination of the exact moment-anchor label is used or inferred. The theorem concerns only the corrected Gaussian averaged ratio kernel.

## Reciprocal chart and a joint rational parameterization

In s=L² write NN/(C_N L)=A(s), DD/(C_N L³)=B(s). Their Watson coefficients are [s^j]A=a_j U_j and [s^j]B=d_j U_(j+1), where U_j=Σ(w_i/x_i)(x_i^−2)^j and the a_j,d_j are the exact coefficients in the earlier replay. For first ordered x1<x2, put u_i=x_i^−2 and ω_i=w_i/x_i. Then U1=ω1(u1−u2)+u2 U0. Since ω1 and u1−u2 have positive floors, U1 has a uniform positive floor for small |U0|, even on both sides of U0=0. Use the observable
  Y(s)=s N(L)/D(L)=A(s)/B(s)
directly from the projective line [N:D]. This is a safe chart through an NN pole: B(s)=d0 U1+O(s) is bounded away from zero for sufficiently small positive s. No U0 rescaling is needed.

Use moment coordinates m=(m0,m2,m3)=(U0,U2,U3)/U1 and m1=1. Throughout the transition strip these are bounded and the node sum/product are rational:
  S=(m2−m0m3)/(1−m0m2),   P=(m2²−m3)/(1−m0m2).
For small enough κ the denominator stays away from zero. The separated positive roots of u²−Su+P and inverse weights λ1=(1−u2m0)/(u1−u2), λ2=m0−λ1 recover nodes and original weights proportional to λ_i x_i, followed by TV normalization and orientation. This map and its derivatives extend on a fixed positive-radius neighborhood of the compact admissible moment class, by gap and positivity; interim reconstructions may use a slightly enlarged annulus. Also m4=S m3−P m2 is rational there. Thus the exact forward Y(s;m) is differentiable uniformly in these joint coordinates, including across m0=0.

## A uniformly invertible rational cubic coefficient map

Let y_j be the narrow Taylor coefficients of Y(s;m), through j=3. Watson division gives exact formulas
  y0=m0/d0,
  y1=(a1−d1m2 y0)/d0,
  y2=[(a2−d1 y1)m2−d2 y0 m3]/d0,
  y3=[(a3−d2 y1)m3−d1 y2 m2−d3 y0 m4]/d0.
Let T(m)=(y0,y2,y3). At m0=0, set b*=a1/d0, α=(a2−d1 b*)/d0 and β=(a3−d2 b*)/d0. The exact signs a1,d0,d1,d2>0 and a2,a3<0 give α,β<0. Then y2=α m2 and y3=β m3−(d1/d0)α m2². The Jacobian of T is lower block triangular at m0=0, with determinant αβ/d0≠0; its first column below y0 need not vanish. Compactness and the rational formulas give a uniformly bounded inverse Jacobian for sufficiently small fixed |m0|, throughout the needed neighborhood. It is important not to claim the full Jacobian is close to the map obtained by simply deleting m0 terms; the correction below uses the full DT.

## Four fixed-width reconstruction with controlled correction

Choose fixed s_j=c^j s_* for j=0,1,2,3, c>1 fixed and s_*>0 sufficiently small given the model bounds. From each projective line form Y(s_j)=s_j N/D. On these fixed widths the projective chart conversion is uniformly Lipschitz: the physical DD component divided by C_N L is s_j B(s_j), and A(s_j),B(s_j) are bounded while B has a positive floor. Thus the projective angular distance from D=0 has a positive fixed lower bound; any sufficiently small reading error yields coordinate error at most C_(s*) ε. One can use the coarse bound C ε/s_* for the coordinate error. Fit the cubic interpolant in s to the four readings, and denote its observed coefficients by Ĩ_j. For exact kernel input, let I_j(m) be this same interpolant's coefficients and F(m)=(I0,I2,I3).

Watson expansion through s³ has uniform O(s⁴) remainder in C¹ with respect to m on the enlarged neighborhood: the Laplace split can be differentiated in location (or apply Cauchy on a fixed complex x neighborhood with Re x² bounded below), and the rational moment-to-node map has bounded derivatives. Then fixed-ratio interpolation gives I_j−y_j=O(s_*^(4−j)) in C¹, so ||F−T||_(C¹)=O(s_*). Measurement errors give ||Ĩ−I||≤C ε/s_*⁴, a fixed multiple of ε since the widths are now fixed. This is a rigorous bounded-tail estimate, not the claim that the exact data are a cubic.

For a starting point, compute the rational preliminary coordinates
  p0=d0 Ĩ0,
  p2=d0 Ĩ2/(a2−d1 Ĩ1),
  p3=(d0 Ĩ3+d1 Ĩ2 p2)/(a3−d2 Ĩ1).
These delete only terms visibly multiplied by y0 in the exact formulas. The listed denominators stay bounded away from zero near the transition, and the resulting error is O(|m0|+s_*+ε/s_*⁴). The preliminary is therefore as close as needed for a uniformly controlled local correction by choosing the fixed transition strip and widths small and then noise sufficiently small. It is not the final estimator.

At p compute the full rational Jacobian inverse C_p=DT(p)^−1. Use the iteration
  m^(n+1)=m^(n)+C_p[(Ĩ0,Ĩ2,Ĩ3)−F(m^(n))],     m^(0)=p.
Here F is evaluated from the exact Gaussian kernel at the same four widths, with nodes/weights given by the rational/quadratic inverse above; no new observations are taken. A concise validation is as follows. Pick a uniform small ball radius R contained in the smooth inverse neighborhood around each admissible point, reducing R until the Lipschitz variation of DT over 2R times the uniform bound on C_p is ≤1/4. Reduce s_* so the C¹ difference F−T gives another ≤1/4. On the R-ball around p the iteration derivative then has norm ≤1/2. Choose the preliminary error and reading error small enough that the center displacement is ≤R/2 (the exact F is uniformly Lipschitz there). The ball is invariant and the map contracts to its unique solution m_hat in the ball. Comparing the fixed point to the true parameter gives
  ||m_hat−m|| ≤ 2 ||C_p|| ||(Ĩ0,Ĩ2,Ĩ3)−F(m)|| ≤ C ε.
The smooth Prony inverse gives the same conditional bound for locations and normalized signed weights. The exact Gaussian integrals used in F admit controlled evaluation: truncate their known positive Laplace densities at v=V with tail ≤constant·exp(−V a²/max s_j), use the analytic v^−1/2 density after v=t² at zero, and the known bounded/continuous formulas on compact positive v. Fixed evaluation error simply appears as an additive bounded per-iterate perturbation, amplified by at most a factor two in the contraction estimate. Thus exact integrals are not a noise-free measurement assumption; they are kernel computations.

This algorithm reconstructs parameters uniformly near U0=0 using fixed widths and a reciprocal scaled chart, not the unstable narrow valuation itself. It does not contradict the impossibility of stable exact anchor LABEL recovery without floors: the reconstructed small U0 may be smaller than the error. No assertion is made about global reconstruction from these four widths outside the stated transition neighborhood, or about optimal sample count.