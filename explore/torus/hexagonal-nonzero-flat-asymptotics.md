# Both exceptional hexagonal rays have nonzero flat corrections, with different powers

For Q_+=[[1,−1/2],[−1/2,1]] (60°) and Q_−=[[3,−3/2],[−3/2,1]] (120°), write λ=2/√3 and D_an for the corresponding analytic model. As ρ↓0,
D_{Q_+}−D_an ∼ (π²√λ/9) ρ^(3/2) exp(−2πλ/ρ),
D_{Q_−}−D_an ∼ (11π/(18√λ)) ρ^(5/2) exp(−2πλ/ρ).
Both are strictly positive, so on neither ray does the locally convergent formal Taylor series equal the actual amplitude. The λ-normalization and removed origin are the same as in the averaged hex note.

## Exact phase moments and weighting
For a fixed shortest reciprocal k, choose the three unoriented unit source axes represented as a=(1,0), b=(1/2,√3/2), c=(1/2,−√3/2); shortest k=(0,2/√3) has projections (0,1,−1). The rotationally averaged kernel depends on the ray only via ν=1 or 3. Its m=1 product decomposition from the previous note has an average over 8 sign choices taking one shifted denominator from each axis, total weight 1−ν/2; and for each of 3 omitted axes i and either choice j of which remaining axis to split, it retains the ± pair on the third axis and one sign on axis j. Each of the two signs in this latter construction has weight ν/24. Both families retain the unshifted mass-two denominator. This explicit symmetrized split accounts for the negative weight in the ν=3 first family without assuming positivity of the integrand.

For each triple of chosen signed centers and normalized simplex weights t_i, denote p=Σ t_i(k·c_i), T=|Σ t_i c_i|², and let E be the signed mixture of normalized simplex integrals. Let k₀=2π and K=2πλ=λ k₀. The needed real moments are
ν=1: E cos(k₀p)=0, E[p sin(k₀p)]=−2/(3k₀), E[T cos(k₀p)]=1/k₀².
ν=3: all three above moments vanish; E[p²cos(k₀p)]=−2/k₀², E[pT sin(k₀p)]=−9/k₀³, E[T²cos(k₀p)]=27/k₀⁴.
Exact BigInt rational replay hepp_HT_torus_hex_flat_phase_replay.cjs/.json computes all six moments for both ν. Specifically integrate t₃=1−t₁−t₂, using |(X,√3Y/2)|²=X²+3Y²/4 and integer p labels. Polynomial antiderivatives of t₂^n e^(2πi m t₂) reduce to the recurrence I_n(m)=1/(2πim)−n I_(n−1)(m)/(2πim) for m≠0,n>0, I₀(m)=0, and I_n(0)=1/(n+1). The replay stores exact Laurent coefficients in (2πi)^−1, so no trigonometric quadrature or approximate zero tests occur.

## Saddle and simple-pole competition
Use angular frequency ξ=K/ρ and heavy Feynman weight z=v/ξ, as in the square asymptotic. The combined squared mass is M²=1+3z+ρ²[(1−z)−(1−z)²T], and phase cos(k₀(1−z)p). The common Fourier prefactor after heavy-variable rescaling is (π/8)√(π/2) ξ^(3/2)e^−ξ times the v integral with weight e^(−3v/2). Expand as in the square proof: when E cos=0 the first surviving candidate at ξ⁻¹ is k₀v E[p sin]+(K²/2) E[T cos]. For ν=1 this equals 2/3−2v/3 and its weighted integral is 4/27. Thus one shortest vector has ĝ₁∼(π/54)√(π/2) ξ^(1/2)e^−ξ. The m=2 scale below is one full inverse power smaller, so cannot cancel it.

For ν=3 the first order vanishes. The second weighted phase moment is
−(k₀²v²/2)E[p²cos]+(k₀K²v/2)E[pT sin]+(K⁴/8)E[T²cos]=v²−6v+6,
using λ²=4/3. All affine T and lower phase terms vanish by the listed moments. The weighted integral is 52/27, giving ĝ₁∼(13π/54)√(π/2) ξ^−1/2 e^−ξ. At m=2, regardless of ν, the simple mass-one denominator has residue multiplier H₀=−1/54 at w=−i k/|k| and ρ=0, because J=3,J_+=8 and all P_i=9. The identical contour/Laplace argument as at square gives ĝ₂∼−(π/27)√(π/2) ξ^−1/2 e^−ξ. Their net coefficient is +(11π/54)√(π/2). Both saddle expansions use the fixed compact simplex and the v≤C log ξ cutoff with exponentially bounded complementary scaled tail; signed finite mixture does not affect the error estimates. The next reciprocal shell and higher m have strict exponential gap as proved in the averaged hex note.

Finally multiply these per-vector answers by exactly six shortest vectors and the ρ² Poisson factor. Substituting ξ=2πλ/ρ gives the two physical coefficients at the top. The ν=3 correction differs from the square despite the same ξ power; ν=1 even has a different fractional power. All signs refer to the actual normalized directed amplitude relative to its analytic formal sum, not to a gauge anomaly.
