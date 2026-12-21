# Exceptional square: a strict, nonzero beyond-all-orders lattice effect

For the normalization Q=[[2,−1],[−1,1]], write D_an for the convergent analytic model of the previous note. As ρ↓0,
D_Q(ρ)−D_an(ρ) = (8π/27) ρ^(5/2)e^(−2π/ρ)(1+o(1)).
In particular the actual amplitude does not equal its convergent formal Taylor series. This is a real analytic heat-kernel lattice effect, not a gauge anomaly or a choice of Borel summation.

Only dual unit vectors and circle modes m=1,2 can contribute at exponential rate e^(−2π/ρ): the contour-shift estimate of the prior note with σ∈(1/√2,1) excludes all longer reciprocal vectors and all m≥3 by a strict exponential gap. By square symmetry the four unit vectors give equal scalar Fourier values. Put ξ=2π/ρ and use angular-frequency Fourier transform on the x-axis.

## First link: two phase cancellations and the nonzero second moment
After canceling the massless factor, m=1 has numerator J+ρ² equal to the arithmetic mean of the two x-shift denominators. Its Fourier transform thus equals the real Fourier average of products of three mass-one denominators (centers ρ e₁, ±ρ e₂) and one mass-two denominator (center 0). For k parallel to x, label the heavy Feynman weight z∈[0,1], and normalize the others to t₁,t₂,t₃, Σt_i=1. Set t=t₁ and q=|t₂−t₃|. With normalized simplex measure, (t,q) has density 2 on t,q≥0, t+q≤1. Then the phase is cos[2π(1−z)t] and the completed squared mass is
M²=1+3z+ρ²[(1−z)−(1−z)²T], T=t²+q².
Using Γ(4) Feynman combination and the two-dimensional massive Fourier transform, the expression is
2π ∫₀¹ (1−z)² dz · (1/2) E_{t,q}[(ξ/(2M))³ K₃(ξM) cos(2π(1−z)t)].
The 1/2 is the volume of the unnormalized two-simplex. The opposite x center gives the same real phase. Averaging y instead exchanges t and q under this measure and leaves the result unchanged.

Put k₀=2π (so ρ=k₀/ξ), z=v/ξ. Expansion of ξ(M−1) through order ξ⁻² gives
3v/2 + ξ⁻¹[k₀²(1−T)/2−9v²/8] + ξ⁻²[k₀²v(−1+2T)/2−3v k₀²(1−T)/4+27v³/16].
Terms in the Bessel prefactor and (1−z)² have no T dependence at order ξ⁻¹, and only affine T dependence at ξ⁻². At v fixed the order 1 and order ξ⁻¹ averages vanish using the exact moments below. At order ξ⁻² only three pieces survive: phase quadratic, cross of phase linear with exponent linear in T, and square of the exponent linear in T. Their sum is
−(k₀²v²/2) E[t² cos(k₀t)] +(k₀³v/2) E[tT sin(k₀t)] +(k₀⁴/8)E[T² cos(k₀t)] = (v−2)².
The elementary exact moments are E[cos]=E[T cos]=E[t sin]=0, E[t²cos]=−2/k₀², E[tT sin]=−8/k₀³, E[T²cos]=32/k₀⁴. They follow by integrating q∈[0,1−t] with density 2, then integrating polynomials by parts at k₀=2π.

For rigor split v≤C log ξ and its complement: since M≥√(1+3z) and ξ(M−1)≥c v on z≤1, a sufficiently large fixed C makes the complement smaller than any needed polynomial order after removing e^(−ξ); the Bessel expansion with uniform remainder and the Taylor bounds on the first part are dominated by polynomials in v times e^(−c v). Including the leading K₃ asymptotic √(π/(2ξM))e^(−ξM), the prefactor and simplex measure give
ĝ₁(e₁/ρ) ∼ (π/8)√(π/2) ξ^−1/2 e^(−ξ) ∫₀∞ e^(−3v/2)(v−2)² dv
= (5π/27)√(π/2) ξ^−1/2 e^(−ξ).

## Second link and net coefficient
At m=2 the only mass-one denominator is s+1; write g₂=H_ρ(w)/(s+1). In H, every other line has mass at least two and shifted centers O(ρ). At w=(−i,0), ρ=0, evaluate H₀=−12/(8·81)=−1/54. For a cutoff near y=0, shift the x contour below that simple pole to a fixed imaginary level between 1 and 2, extracting
π∫ e^(−ξ√(1+y²)) H_ρ(−i√(1+y²),y)/√(1+y²) dy
with the cutoff inserted. For the complementary |y| bounded away from zero a smaller fixed shift strictly greater than one is possible without crossing poles. All shifted-contour terms have a strict exponential gap; Laplace at the nondegenerate y=0 saddle gives ĝ₂(e₁/ρ) ∼ 2π H₀√(π/2) ξ^−1/2e^(−ξ) = −(π/27)√(π/2) ξ^−1/2e^(−ξ). Standard contour deformation is justified by rational integrable decay and the uniform mass separation; the cutoff may be taken with sufficiently small fixed support.

Adding the two links leaves +(4π/27)√(π/2) ξ^−1/2e^(−ξ) per unit vector. Multiplying by four and by the overall ρ² in the Poisson remainder, and using ξ=2π/ρ, proves the stated strict positive asymptotic.
