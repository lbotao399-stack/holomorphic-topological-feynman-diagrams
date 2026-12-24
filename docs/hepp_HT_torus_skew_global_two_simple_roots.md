# Global radius classification for the specified skew torus: exactly two simple reversals
For the fixed reciprocal Gram Q=[[9/400,3/40],[3/40,1]] and the earlier axial unequal-time orientation-odd directed coefficient D_Q, there are exactly two zeros on (0,∞), both simple. They lie in (.441,.443) and (1.603,1.604), with sign + before, − between, + after. This claim is only about this fixed skew coefficient, with no general shape or anomaly claim.

The complete coverage is: new Poisson proof (0,.27], new exact six-cell positive bridge [.27,.3], previous compact positive bridge [.3,.4], exact two-root compact classification [.4,2], previous positive [2,3], exact coth-positive [3,24], and analytic positivity for ρ≥24. No gap remains. All intervals are closed where they join. The earlier derivative enclosures prove simplicity and uniqueness within the two narrow brackets, while all outside pieces have strict sign.

## New small-ρ Poisson estimate
Let h=ρ, Δ=√detQ, P,Qv the physical reciprocal basis, A=P+Qv, B=Qv, N the linear functional with N(P)=1,N(Qv)=−1, and x=h p where p ranges over the reciprocal lattice Λ. In particular |A|²≤1.21, |B|²=1, N(A)=0, N(B)=−1. Rewrite the original signed lattice sum for D_Q/h² before origin folding as
Δ h² Σ_(m≥1,x∈hΛ) m² (N(x)/h)/[(|x+hA|²+m²)(|x+hB|²+m²)(|x|²+(m−1)²)(|x|²+(m+1)²)].
As before the origin has zero numerator and is omitted in the massless m=1 case. Use four Schwinger times s,t,u,v, T=s+t+u+v, M=sA+tB and E=s|A|²+t|B|²−|M|²/T≥0. The normal mass weight is exp[−m²(s+t)−(m−1)²u−(m+1)²v]. Complete the spatial Gaussian square: exp[−T|x+hM/T|²−h²E].
Poisson in x gives its normalized weighted sum as
(π/T)e^(−h²E) Σ_(k∈Λ*) exp[−π²|k|²/(h²T)] exp[2π i k·M/T] [−N(M)/T − iπN(k)/(h²T)].
The continuum k=0 is nonnegative at every set of times since −N(M)=t. Call its integrated sum C(h). Replacing exp(−h²E) below by exp[−1.21 h²(s+t)] and scaling all four times by 1/(1+1.21h²) yields
C(h) ≥ C(0)/(1+1.21h²)^3, C(0)=π S_odd/4.
The old rational interval proves S_odd>.4572; all constants below use this conservative lower bound.

Split the total heat time at T=L/h², L=200. Write K=Σ_(m≥1)1/[m⁴(m+1)²] <.262 (m=1 gives 1/4, and the rest is bounded by (1/9)Σ_(m≥2)m^-4). For T≤L/h² subtract the continuum and use the real pair k,−k. In the term with N(k), the sine factor is bounded by 2π(|k·A|s+|k·B|t)/T. Drop exp(−h²E) and exp[−(m−1)²u] for the error magnitude. Integrate the remaining total-time factor over 0<T≤L/h² (enlarging its domain from T≥s+t+v). With z=π²|k|²/L, the two elementary integrals are h² e^−z/(π²|k|²) for T^−2, and h⁴(1+z)e^−z/(π⁴|k|⁴) for T^−3. Integrating s,t,v gives K for each s or t moment. The resulting dual error is ≤h² E_D where
E_D=K Σ_(k≠0)e^−z [1/(π|k|²)+2|N(k)|(|k·A|+|k·B|)(1+z)/(π|k|⁴)].

For T≥L/h² return to the primal Gaussian and pair p,−p. Its odd shift contributes at most 2h²|p·M| exp(2h²|p·M|) times the centered Gaussian. Young's inequality and |M|²≤T(s|A|²+t|B|²) show
e^(−h²T|p|²−h²(s|A|²+t|B|²)+2h²|p·M|) ≤ e^(−h²T|p|²/2) e^(h²(s|A|²+t|B|²)).
Now integrate u, bounded by [2/(h²|p|²)]e^(−L|p|²/2), again dropping the (m−1)² damping. For h≤h₀=.27 use K′=K/(1−1.21 h₀²)^3 to handle the s,t rates. The bound on the primal long-time trace is h² E_P with
E_P=4Δ K′ Σ_(p≠0) e^(−L|p|²/2) |N(p)| (|p·A|+|p·B|)/|p|².
The long-time continuum part that was subtracted is at most h² E_C with E_C=πK/L. These split estimates make all errors individually absolute despite the massless time direction in m=1; no conditionally summed Ewald series is assigned a value.

## Exact rational shells and signs
Replay hepp_HT_torus_skew_short_poisson_positive_replay.cjs and .json encloses E_D, E_P and the positive continuum lower bound by directed fixed-point arithmetic (π enclosure and the interval exp routine from the exact coth exterior replay). The primal squared norm at coordinates (i,j) is (9i²+60ij+400j²)/400, while the dual squared norm is (1600i²−240ij+36j²)/27 and N(k)=(1720i−156j)/27. The dual dot products |k·A|+|k·B|=|i+j|+|j| are integers. The code uses dual box |i|,|j|≤40 and primal box ≤10. Their omitted sums are each bounded by .001 BEFORE the prefactors: outside the dual box, with s=max(|i|,|j|)≥41, |k|²≥.9s², z≥.044s², and the bracket is <1 by |N(k)|≤9|k|, |k·A|+|k·B|≤2.1|k|. Count 8s per shell and use exp(−.044s²)≤2^−s. Outside the primal box the analogous bracket is ≤18.9, |p|²≥(9/800)s² and exp(−100|p|²)≤2^(-10s) for s≥11. These are both below the loose .001 allowances. Use Δ<.13.
The certified upper E_D+E_P+E_C is 3.62535240160313087544694. The certified lower C(0)/(1+1.21 h₀²)^3 is .27865007409656875216592. Thus D_Q/h²≥.01436188401970051134583>0 uniformly for 0<h≤.27, comparing the two bounds at the same worst endpoint h₀. Neither a sample-based extrapolation nor a formally subtracted contact enters.

## Last compact bridge
Replay hepp_HT_torus_skew_final_short_bridge_replay.cjs and .json uses the exact midpoint/first derivative/second derivative interval scheme from the preceding positive bridges, with 6 contiguous milli-radius cells [.270,.275] through [.295,.300], M=16 and physical ellipse R₀=60 (43490 inversion reps). The smallest outward lower bound for T=ρ⁴D_Q/Δ is .0003831953531168825. Analytic circle tail is 200ρ_max⁶/[3(M−1)^3] (omitted spatial physical h_m=(m−1)/ρ≥50), spatial tail is 600Σm²/59⁶. Thus the bridge is rigorously positive and joins the full-axis classification stated at the start.

## Certificate dependencies
- [Two simple roots on [.4,2]](https://github.com/lbotao399-stack/holomorphic-topological-feynman-diagrams/commit/8861908b1bb188c93b42bf76cdfb44652150371f).
- [Exact circle sum](hepp_HT_torus_odd_exact_circle_coth_collapse.md) and [coth enclosure on [3,24]](hepp_HT_torus_skew_short_threshold_and_complete_large_exterior.md).
- [Compact bridges [.3,.4] and [2,3]](hepp_HT_torus_skew_positive_compact_bridges.md).
- [Trapezoid bound for radius at least 24](hepp_HT_torus_skew_bounded_zero_support_quantitative.md#long-circle-exact-calibrated-quadrature-envelope).
The five supplementary BigInt replays are standalone Node scripts in the repository's scripts directory.
