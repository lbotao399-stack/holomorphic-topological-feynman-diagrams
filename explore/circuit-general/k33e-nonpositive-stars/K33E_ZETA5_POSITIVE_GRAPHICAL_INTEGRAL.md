# A positive graphical integral for the exact signed K3,3+e combination

Source: explore/circuit-general/three-stars/ordinary.md in the holomorphic-topological-feynman-diagrams repository, branch research/ht-kernel-frontiers-20261220. Its exact simple-pole table, row (n,p,q)=(2,0,0), column 00, gives −40ζ(5) for the circular finite part of ∫ F²/(z z̄) d²z/π, where the same file defines F=4i D(z) with D the real Bloch–Wigner dilogarithm. Thus the repository already supplies a positive integrand channel after substituting F²=−16D². Below is an elementary independent convergence/value replay, not a numerical recognition or new theorem about zeta irrationality.

Let
I = ∫_ℂ D(z)^2/|z|² d²z/π.
For z=r e^(iθ), 0<r<1, the ordinary Li₂ and log series in D(z)=Im Li₂(z)+arg(1−z) log|z| give the exact sine expansion
D(r e^(iθ)) = Σ_(n≥1) r^n (1/n²−log(r)/n) sin(nθ).
For each fixed r<1 it converges absolutely in angle. Angular orthogonality with dθ/π gives the sum of the squared coefficients, so Tonelli permits radial termwise integration. The Bloch–Wigner inversion D(1/z)=−D(z), combined with invariance of d²z/|z|² under inversion, doubles the unit-disk value. For completeness the inversion follows from dD=log|z|·d arg(1−z)−log|1−z|·d arg z: under z→1/z this differential negates, and the integration constant is zero by conjugation at z=i. The integral is therefore
I = 2 Σ_(n≥1) ∫₀¹ r^(2n−1) (1/n²−log(r)/n)² dr
  = 2 Σ_(n≥1) [1/(2n⁵)+1/(2n⁵)+1/(4n⁵)]
  = (5/2) ζ(5).
This proves absolute convergence of the positive integral (in particular no hidden cutoff subtraction at 0,1,∞), so the repository table's finite part is its actual integral in this case. D is not identically zero, hence strict positivity follows on an open set.

Together with the previous exact K3,3+e witness it gives
2A+2C−(13/5)B = ζ(5) = (2/5) ∫_ℂ D(z)^2/|z|² d²z/π.
This is a positive representation of the value of the signed graph combination in a different graphical coordinate integral, over the whole complex plane. It is **not** a claim that the original same-chart signed Schwinger integrand can be made pointwise nonnegative by mere graph relabeling or a demonstrated positive change of variables. The earlier counterexample ray for that original numerator remains valid.

A quantitative but elementary cutoff comes for free. Retain only the first M sine modes on the disk and double its integral, i.e. use the corresponding Fourier projection and inversion for the exterior. Orthogonality gives ζ(5) approximation S_M=Σ_(n=1)^M 1/n⁵, and the integral-test bounds are
1/[4(M+1)^4] ≤ ζ(5)−S_M ≤ 1/(4 M^4).
The projection error is positive in the integrated norm, although the pointwise squared truncated values need not be monotone. This is only the ordinary partial-sum rate; a common denominator is lcm(1,...,M)^5, and no approximation estimate relating diminished error to that denominator strongly enough for irrationality is claimed. The exact sum-of-squares representation and finite rational enclosures add no arithmetic conclusion about ζ(5).
