# Uniform physical real-phase census in a full two-parameter joint-corner rectangle
There exist constants ε_*>0 and δ_*>0 such that for every independent pair 0<ε<ε_* and 0<δ<δ_*, with η=1/6+ε, b=(1−δ)^−1 and t=(1−ηδ)/(1+ηδ), the following is the complete inventory of finite real physical phase roots. The old positive scaled root is always present and simple. In addition:
- δ<δ_zero(ε): one simple positive root.
- δ=δ_zero(ε): one simple root at ξ=0.
- δ_zero(ε)<δ≤δ_c(ε): one simple negative root.
- δ_c(ε)<δ<δ_f(ε): two simple negative roots.
- δ=δ_f(ε): one negative double root.
- δ>δ_f(ε): no other real root.
The exact thresholds δ_zero, δ_c, δ_f are the previously certified zero-phase event, physical tail endpoint sign event, and actual negative Watson double fold. They are strictly ordered for all sufficiently small ε and satisfy δ_zero/r_ε→L_0, δ_c/r_ε→L_c, δ_f/r_ε→L_c with L_0<L_c and r_ε the exact born limiting root. At δ_c an escaping root at infinity is not counted; at δ_f multiplicity refers to original physical ξ. A common single cutoff can be taken as min(ε_*,δ_*). This provides existence, not a numerical cutoff.

## Sequential proof of a uniform rectangle
Suppose no such ε_*,δ_* exist. For every n choose a false instance with 0<ε_n<1/n and 0<δ_n<1/n, after discarding small n before all thresholds are defined. Put λ_n=δ_n/r_(ε_n), and pass to a subsequence converging in the compactified positive half-line [0,+∞].
1. If λ_n→0, the independently derived arbitrary-rate vanishing-λ all-axis theorem gives exactly two simple positive roots along this sequence. Since δ_zero/r_ε→L_0>0, eventually δ_n<δ_zero, precisely the first row.
2. If λ_n→L∈(0,∞), choose a fixed compact positive ratio band containing L and every late λ_n. The verified compact matched-ratio theorem gives the exact six threshold rows uniformly on this band, including sequences tending to either nominal ratio or hitting a threshold exactly.
3. If λ_n→∞, the independently derived arbitrary-rate divergent-λ theorem applies because ε_n→0 and δ_n→0 are both guaranteed by construction. It gives exactly the old simple positive root. The upper threshold ratio δ_f/r_ε→L_c finite forces eventually δ_n>δ_f, exactly the final row.
Each case contradicts the false sequence. Thus the census is uniform on some full rectangle, with no inequality coupling δ and ε. The endpoint theorems are statements along every joint sequence with the respective ratio limit and δ→0, not merely particular power-law paths. The compact-ratio theorem supplies the finite subsequence cases. No uniform phase-location expansion across the entire rectangle is inferred; previously published locations and errors remain tied to their specific windows. The direction η>1/6 and δ>0 approaching this corner is essential; no subcritical η or nonreal phase statement follows.

Inputs: [UNIFORM_MATCHED_CENSUS.md](UNIFORM_MATCHED_CENSUS.md), [VANISHING_RATIO_ARBITRARY_AXIS.md](VANISHING_RATIO_ARBITRARY_AXIS.md), [DIVERGENT_RATIO_AXIS.md](DIVERGENT_RATIO_AXIS.md). All counts in these inputs use actual physical amplitudes differing only by positive gauge prefactors.
