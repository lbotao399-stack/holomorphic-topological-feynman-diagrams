# Exact local regularity of the physical positive-part Haar mass

Use the pinned prephase full radial Haar measure and exact first-onset/unique angular branch. The independently staged coefficient is \(C(r_*)\in(1.40024\cdot10^{-6},1.40026\cdot10^{-6})\). The stronger local result is
\[
 I_+(r)=(r-r_*)_+^{9/2} C(r)
\]
with real-analytic \(C\) strictly positive near \(r_*\). Consequently the positive-part mass is \(C^4\) but not \(C^5\) at onset. The ordinary signed Haar mass stays real analytic (and negative) across this point. The different regularity is caused by cutting out a sign region, not by a pole or a nonanalyticity of the signed integral.

## Parameter-analytic local calculation

In each of the four symmetry-equivalent, complete positive-support charts, use \(\tau=v^2\) and local input angle \(x\). The exact physical measure times normalized score is
\[
 \tau^2 A(r,x,\tau) U(r,x,\tau)\,d\tau\,dx,
\]
where \(A\) is strictly positive real analytic at \((r_*,x_*,0)\). This follows from the exact carrier identity in [the carrier and coefficient proof](28-POSITIVE_HAAR_MASS.md): \(\sin^3\alpha\,d\alpha/dv\) supplies \(v^3\) times an even analytic factor, \(g^2\) supplies \(v^2\) times an even analytic factor, and \(v^5dv=\tau^2d\tau/2\). Products \(D_+D_-\), K, and all remaining source and Jacobian factors are analytic even in v and strictly positive at the branch. The local x-coordinate used for the exact optimization and the actual input angle differ by an analytic diffeomorphism (same at \(\tau=0\)), so this structure does not depend on keeping the seed or actual angle coordinate. The derivative in \(\tau\) of the local normalized maximum is strictly negative at onset by the verified physical boost derivative.

Let \(X(r,\tau)\) be the unique analytic maximizing angle near onset, \(M(r,\tau)=U(r,X,\tau)\). Since \(U_{xx}<0\), write \(U=M-(x-X)^2D(r,x,\tau)\) with \(D>0\) analytic, by factoring the Taylor remainder. The analytic local change \(\xi=(x-X)\sqrt D\) makes \(U=M-\xi^2\). The new measure factor \(\widetilde A\) remains analytic and strictly positive. For \(M>0\), integrate over \(|\xi|<\sqrt M\):
\[
 \int_{-\sqrt M}^{\sqrt M}(M-\xi^2)\widetilde A(r,\tau,\xi)\,d\xi
   = M^{3/2} B(r,\tau,M).
\]
Here \(B\) is analytic and positive near onset. Proof: put \(\xi=\sqrt M z\); the odd terms of the analytic expansion in \(\xi\) integrate to zero on \([-1,1]\), and even terms yield convergent integer powers of \(M\), with constant factor \(4\widetilde A(r,\tau,0)/3\).

Let \(\tau_c(r)\) be the unique analytic cutoff, \(\tau_c'(r_*)>0\). The maximum factors as \(M=(\tau_c(r)-\tau)D_1(r,\tau)\) with analytic \(D_1>0\). Thus for \(r>r_*\) near onset each chart contributes
\[
 \int_0^{\tau_c(r)}\tau^2(\tau_c(r)-\tau)^{3/2} C_1(r,\tau)\,d\tau
 = \tau_c(r)^{9/2}\int_0^1 t^2(1-t)^{3/2} C_1(r,t\tau_c(r))\,dt
\]
with analytic \(C_1>0\). The last integral is analytic in r by uniform convergence on compact t, or a common complex-neighborhood majorant. Since \(\tau_c(r)/(r-r_*)\) extends analytically with strictly positive limit, the claimed factorization follows after summing four charts. For \(r≤r_*\), the positive part is zero by the exact onset characterization. No other charts contribute near r_* because exact sign localization puts all positive placements near these four branch symmetry copies.

The full signed Haar formula integrates the original signed row, not its positive restriction. For r near r_* (strictly less than 1 and away from source collisions), all compact angular denominator factors are bounded uniformly away from zero, including the spectator if left unintegrated. All beta markers are analytic in this interval since true opposite distances remain positive. Extend to a common complex neighborhood of each local r interval, using analytic fractional-root branches there. Uniform domination on compact angles allows integration of the analytic full signed row. Thus full signed mass is analytic; the one-sided fractional exponent is solely a property of positive selection. Any externally reinstated fixed positive analytic source phase multiplies C analytically and leaves exponent/regularity unchanged.

Dependency for explicit original Haar normalization and checked coefficient: ht_k5_right_onset_actual_positive_haar_mass_20261222.md. Dependencies for local uniqueness, simple transverse cutoff, and sign localization: ht_k5_right_onset_unique_generic_angle_and_radial_crossing_20261222.md and ht_k5_right_finite_onset_at_infinite_shear_factorization_20261222.md. No additional numerical or Fourier computations enter this analytic addendum.
