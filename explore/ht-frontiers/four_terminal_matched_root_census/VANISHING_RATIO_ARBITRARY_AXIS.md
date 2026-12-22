# Full physical real-axis census for arbitrary vanishing matched ratio
Set ε=η−1/6→0+, r=r_ε the exact born positive zero of limiting J, δ=λr with arbitrary λ→0 (including faster than exponential decay). The actual physical finite-real phase axis has exactly **two simple roots**, both positive:
ξ_born=1/λ−1/2+o(1), and ξ_old=ρ_+(η)/δ+O(1).
There is no additional negative, zero, small positive, or escaping real phase root. These statements concern this adjacent vanishing λ limit, not λ→∞ or nonreal roots.

The earlier adaptive negative bridge proves strict negative sign for all ξ≤0 at arbitrary λ→0. The positive root positions above are from the already staged all-rate local match and separate old-root result. Here are the missing global positive phase exclusions.

## Polynomially resolved side ε⁴≤λ≤1, λ→0
The earlier ε² lower-cutoff proof works with the cutoff ξ_*=ε^-5. On 0≤ξ≤ξ_*, finite-part normalized bracket γ−logλ+K_match(ξ)+error is strictly decreasing: exact K′<0 on compacts, first derivative in log ξ tends to −1 for large ξ, and both error bounds are exponentially small even after fixed polynomial phase losses. It is positive at zero and negative at ξ_* because λ ξ_*≥ε^-1. Opposite signs and derivative give exactly one simple born zero. On ρ=δξ≥ρ_*=δ ε^-5 up to fixed small ρ0, one has ρ_*/r∈[ε^-1,ε^-5]; the exact limiting paired-moment slope on this stretched polynomial interval gives I(ρ_*)≥c ε log(1/ε). The paired bracket A+2Bh remains below a negative margin thereafter up to ρ0: it strictly decreases while B>0 (A′,B′,h′<0), and once B≤0 it is at most A≤−c. The Iδ−I error on this window is O(ε⁵) plus exponentially small wedge truncation, hence cannot change sign. Thus there is no further small-ρ positive zero.

## Tiny side 0<λ≤ε⁴: before and across the born root
For 0≤ξ≤ε^-3, the fixed-phase finite-part formula can be used with polynomial phase losses uniform even for arbitrarily tiny δ: δ(1+ξ)^m(1+log(1/δ))/ε→0 since log(1/δ)≥c/ε and δ exp suppression beats these factors. The bracket γ−logλ+K_match(ξ) is bounded below by log(1/ε)+o(1), using K_match(ε^-3)=−3log(1/ε)−γ+o(1). Since B<0, actual G<0 there.

For ξ≥ε^-3 until scaled ρ=δξ=r/2, the limiting logarithmic derivative admits the stronger uniform estimate
∂_(logρ) I = 6aε+O(ρ(1+|logρ|)^2),    0<ρ≤2r.
Indeed m0=2/a+O(ρ log(1/ρ)), ρm0′=−ρm1, m1=log(1/(aρ))+log4−2−γ+O(ρ log(1/ρ)), and ρm1′=−1+O(ρ log(1/ρ)). These give ρh′=−a/2+O(ρ(1+|logρ|)^2). Insert into I=−(2η+1)m0(A+2Bh)/4 with B=6ε+O(ρ) and multiply differentiated terms; the factor m0′ times S costs at most O(ρ(1+|logρ|)^2) even if log(1/ρ) is arbitrarily large. Since ρ log²(1/ρ) is increasing for sufficiently small ρ, the error is uniformly o(ε) on ρ≤2r. Integrating from I(r)=0 gives I(ρ)≤−c ε log(r/ρ) for ρ≤r/2.

The physical comparison error O(δ/ρ)=O(1/ξ)≤O(ε³) is negligible relative to this margin. Its cutoff term poly(ξ)e^−ξ/2(1+log(1/ρ)) must not be bounded absolutely by a polynomial in ε^-1, because λ may be super-exponentially small. Instead divide directly by ε log(r/ρ): since log(r/ρ)≥log2 and log(1/ρ)=log(1/r)+log(r/ρ), this relative error is bounded by poly(ξ)e^−ξ/2 times O(ε^-2). It vanishes uniformly for ξ≥ε^-3, however small λ is. This proves strict negative sign before the born window, without losing a phase gap at ε^-3.

On ρ∈[r/2,2r] the same exact limiting slope has positive lower scale cε, and the finite-δ comparison plus first log derivative error is O(λ)+exponentially small=o(ε). Both opposite faces persist and strict slope yields exactly one simple positive root. This is the all-rate local matched root. On [2r,ρ0], I≥cε from the slope at 2r and the usual paired bracket monotone/negative argument up to ρ0; the error is O(λ)+exponentially small since ρ≥2r and log(1/ρ)=O(1/ε). Hence the actual sign is positive throughout the remaining small scaled window.

## Large scales and complete count
In either λ range, compact scaled positivity covers ρ∈[ρ0,1] because limiting critical J is positive there. The uniform far-right negativity and pinned old-root comparison give precisely one simple zero for all ρ≥1. Combined with the prior all-rate nonpositive theorem and the above complete positive windows, this proves full real-axis uniqueness of the two simple roots uniformly across these adjacent vanishing-ratio paths. No rate assumption remains, and no physical density atlas or global convexity assumption is used.

Dependencies: [VANISHING_RATIO_NEGATIVE_BRIDGE.md](VANISHING_RATIO_NEGATIVE_BRIDGE.md), [VANISHING_RATIO_LOCAL.md](VANISHING_RATIO_LOCAL.md), [VANISHING_RATIO_FULL_AXIS.md](VANISHING_RATIO_FULL_AXIS.md), [../FOUR_TERMINAL_JOINT_CORNER_FINITE_DELTA_TRANSFER.md](../FOUR_TERMINAL_JOINT_CORNER_FINITE_DELTA_TRANSFER.md), [../FOUR_TERMINAL_JOINT_CORNER_LOCAL_ROOT_CENSUS.md](../FOUR_TERMINAL_JOINT_CORNER_LOCAL_ROOT_CENSUS.md) and [FAR_RIGHT.md](FAR_RIGHT.md).
