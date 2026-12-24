# Analytic log-cell cubature controlled by the sharp physical mass and tails

This replaces the catastrophic uniform-cutoff derivative bound by an error that decays geometrically in the local quadrature order and uses the real absolute graph mass only once. It also permits lower orders in tail shells with a precomputed cut profile. It still has a large six-dimensional cell count and is not an executed full-period quadrature or sign certification.

## Outer chart and uniform complex polydisc

In each branch parameterize the two normalized triangle ratios by \(u_i=\log(z_i/z_3)\), \(i=1,2\), and the one held split by \(w=\log(\theta_3/(1-\theta_3))\). Keep the four integrated split fractions and the two scales real. The six outer coordinates range over \(\mathbb R^6\). The analytic outer Jacobian per branch, before the two-scale factors, is
\[
 z_1z_2z_3\theta_3(1-\theta_3)\;
 \frac{z_1z_2z_3}{\Delta(a)^3\Delta(b)^3}.
\]
Fix any real reference outer point. In a complex polydisc of radius 1/64 about it, each logarithmic exponential multiplier differs from one in modulus by at most \(e^{1/64}-1\le1/63\). Each normalized \(z_i\), and each of \(\theta_3,1-\theta_3\), therefore changes by relative modulus at most \(2/(63-1)=1/31\): the denominator is a positive weighted mean of the exponential multipliers at the real reference point. This comparison remains uniform as a real coordinate goes toward a boundary and holds even when an inner split is very small but fixed real positive. Each \(a_i,b_i\) changes by relative modulus \(<(32/31)^2-1<1/15\), each positive quadratic \(\Delta(a),\Delta(b)\) by \(<(32/31)^4-1<1/7\). The raw times in either branch (ratio of one such numerator to one such quadratic) therefore change by \((1/15+1/7)/(1-1/7)=11/45<1/4\). The complex outer Jacobian modulus is bounded by \((32/31)^8(7/6)^6<4\) times its positive real reference value per branch.

## Comparing to a real max-chart positive envelope

At every fixed real choice of all variables, choose a maximal physical time \(t_m\) among the 13 edges, including the b chart edge 1. Keep label m fixed for nearby complex outer points, irrespective of their apparent magnitudes. The b-chart signed coefficient can be expressed using the m-chart Wick partitions and the *unscaled* complex times: the projective chart transition contributes \(t_m^{-13}\), while the m-chart determinants contribute \(t_m^9\) and three top covariances contribute \(t_m^3\). Thus the unscaled Wick expression has the extra factor \(t_m^{-1}\). This is the analytic continuation of the chart-invariant signed projective density, with the same orientation. Equivalently the basic projective form's m component is \(t_m\) times the b component at \(t_b=1\), up to the fixed coordinate orientation. Importantly, this argument does not require absolute convergence of an unscaled b-labelled unsigned Wick sum outside its own maximal chart.

Write \(M=C\operatorname{diag}(t)C^T\) and let \(M_0\) be the positive real reference matrix (here the full cycle matrix, not a deletion matrix). The relative operator perturbation \(\|M_0^{-1/2}(M-M_0)M_0^{-1/2}\|\le1/4\): represent it as the compression of the diagonal relative time perturbation by a real isometry from the cycle covariance normalization. Hence determinant modulus is at least \((3/4)^6\det M_0\), and the analytic determinant half-power can be taken using the matrix logarithm. Complex covariances satisfy
\[
 |K_{ef}(t)|\le (4/3)\sqrt{K_{ee}(t_{\rm real})K_{ff}(t_{\rm real})}.
\]
For holomorphic deterministic source currents, the exact weighted spanning-tree representation gives a bound by the maximum absolute tree current on that edge, times \((5/3)^6\): the numerator contains degree-six positive time monomials weighted by real tree currents; the product of complex time factors is at most \((5/4)^6\) times its real counterpart, and the normalized determinant denominator is at least \((3/4)^6\) times real. This argument applies to the complex perturbations because the tree identity is rational.

Combining the two Jacobians, three Wick covariances, determinant \(U^{-3/2}\), hol current factors of degree six, and \(t_m^{-1}\) gives a uniform comparison
\[
 |F(\mathbf{z})|\le C_0 E(\mathbf{u}),\qquad
 C_0=16(4/3)^{13}(5/3)^{36},
\]
when the complex outer point \(\mathbf{z}\) is within sup distance 1/64 of the real \(\mathbf{u}\). Here \(F\) is the actual six-variable signed density after all the inner integrations, and \(E(\mathbf{u})\) is the following positive real envelope integrated over those same inner variables: take the real max-edge chart at each point, current maxima from the spanning-tree formula, absolute shuffle/cycle-minor weights, and covariance factors \(\sqrt{K_{ee}}\) for all six top edges with the hafnian count 15, using the same physical normalization and Jacobian. Its total integral is bounded by the existing cycle-birth calculation (\(<1.184\times10^{12}\) after the universal physical factor). To justify holomorphic integration at every real point, \(E\) need only be pointwise finite almost everywhere: for any real reference outer point with potentially exceptional pointwise envelope, choose an arbitrarily close real point with finite envelope and compare, using a slightly larger margin. Continuity and Fubini give the analytic representative on all required polydiscs. For the quadrature bound below one can directly choose a real point of finite envelope within each cell. No termwise unsigned complex integration on a nonmaximal b chart is invoked.

## Aggregate tensor Gauss bound independent of the tiny physical cutoff

Take any logarithmic box covering the retained shape domain (for example, when the physical tail uses \(\eta=10^{-20}\), take \(|u_i|\le48,\ |w|\le94\)). Partition into rectangles of coordinate halfwidth at most \(h=1/320\). Around each cell center use a complex polydisc of radius \(\rho=1/80\). Every point in that polydisc is within 1/64 of each real point in the cell, since \(\rho+h=1/64\). The supremum of \(F\) on the disc is therefore bounded by \(C_0\) times the **average** of the positive envelope in the cell. Applying multivariate Cauchy estimates and truncating the Taylor polynomial to degree at most \(2n-1\) in each coordinate bounds its uniform remainder by
\[
 C_0\,\mathrm{avg}_\mathrm{cell}E\;
 \frac{6(h/\rho)^{2n}}{(1-h/\rho)^6}.
\]
This is the union bound for Taylor index tuples with some coordinate ≥2n. The tensor n-point Gauss–Legendre rule integrates that polynomial exactly and has positive weights with total equal to volume, so its error is at most twice the displayed bound times volume. Summing all cells costs the absolute envelope mass only once:
\[
 \big|\text{interior quadrature error}\big|
 \le 2 C_0 (1.184\times10^{12})\,
      \frac{6\,4^{-2n}}{(3/4)^6}.
\]
With n=25, the right side is below \(4.2\times10^{-6}\), before independent node evaluation errors and the known exterior tail. This does not depend on powers of the tiny cutoff. Each midpoint/node evaluation can be interval-certified by the already established inner corner and compact-scale estimates; Gauss nodes and weights are themselves real algebraic and may be enclosed rationally. No actual evaluation of the entire Cartesian log box is claimed.

## Cut-profile variation

Define \(R(\mathbf{u})=\max(0,\max_i(|u_i|-2),\frac12\max_i|w_i|)\). The earlier star conductance comparison implies \(R>r\) only when some physical branch has time min/max ratio below \(e^{-r}\): otherwise all \(|u_i|\le r+\log3<r+2\) and \(|w_i|\le2r\). Thus the same sharp physical prefix formula bounds the positive envelope mass of \(R>r\). Label disjoint cells by lower bounds on their minimum R, group by nonoverlapping integer or dyadic shell ranges, and apply the error formula with each group's interval order and its tail mass bound in place of the global mass. This gives a rigorous variable-order scheme and an exact way to omit sufficiently distant shells, without pretending the sign is constant within a shell. The proof still leaves many cells in the central region.

Exact constants replay:
Standalone [exact replay](period_physical_six_loop_log_cell_analytic_cubature_replay.py).
