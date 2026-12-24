# Uniform physical real-phase inventory on all compact positive matched-ratio bands
Fix joint path η=1/6+ε with ε→0+, and let r=r_ε be the exact born small positive zero of limiting J on this path. Write λ=δ/r. For every fixed compact K⊂(0,∞) there exists ε_K>0 such that for every 0<ε<ε_K and every λ∈K the actual physical finite-real-phase inventory is as follows. There is always precisely one simple old positive scaled root in its positive ρ≥1 window. In addition:
- δ<δ_0: one simple positive root.
- δ=δ_0: one simple root at ξ=0.
- δ_0<δ≤δ_c: one simple negative root.
- δ_c<δ<δ_f: two simple negative roots.
- δ=δ_f: one genuine negative double root.
- δ>δ_f: no additional real roots.
There are no further finite real zeros in any row. An escaping root at infinity is not counted; in particular no extra finite root at δ=δ_c. Exact δ_0<δ_c<δ_f are the shifted zero-phase threshold, physical D(0)=0 threshold, and actual Watson double fold, respectively. The word double refers to multiplicity in original physical phase ξ, not a limiting profile zero.

## Audited thresholds (same ε and joint path)
Let L_0=4exp(γ−8/3), L_c=4exp(γ−2)>L_0 and τ=(δ_c/ε)^(3/2). Previously audited results give
- log[δ_0/(L_0 r)] = [(4−13 L_0)/216+o(1)]r/ε², with negative leading coefficient, and strict phase sign determined by order at the exact δ_0 near L_0.
- log[δ_c/(L_c r)] = [1/54−L_c/24+o(1)]r/ε², also negative. This is a density endpoint sign transition, not a finite multiple phase.
- log(δ_f/δ_c)=τΘ_f, with Θ_f=(32√2/27)Γ(3/2)η^(3/2)+O(δ_c/ε²)>0, a true double root and local transverse fold in the refined negative phase window.
The first two ratios tend to distinct constants, so δ_0<δ_c exactly for all sufficiently small ε; positivity of Θ_f gives δ_f>δ_c. Moreover δ_f/r→L_c.

## Uniformity proof by failure sequences
If the stated inventory were not uniform on a fixed compact K, there would be ε_n→0 and λ_n∈K at which the row is false. Take a subsequence with λ_n→L∈K.
1. L<L_c. The already audited separated-below theorem yields exactly two simple real roots (one bounded matched and one old positive) uniformly on a compact ratio subband below L_c containing all sufficiently late λ_n. For these, δ_n<δ_c(ε_n) because their ratios are separated. If L≠L_0 the bounded matched phase has strict limiting sign, positive for L<L_0 and negative for L>L_0, exactly the sign of the eventual order with δ_0 (its ratio tends to L_0). If L=L_0, all late λ_n lie in the uniform shifted-zero-phase band; that theorem determines positive/zero/negative side by exact δ_0, even for sequences hitting it or exponentially close. The false row is impossible.
2. L>L_c. The separated-above theorem, proved independently using absolute deep Watson error below positive D0, gives exactly one old positive simple root. Also δ_n>δ_f eventually since δ_f/r→L_c. Contradiction.
3. L=L_c. For all late terms δ_n>δ_0. Write Θ_n=log(δ_n/δ_c)/τ_n. Any real sequence admits a bounded subsequence or one tending to +∞ or −∞ in the extended real line. In the bounded case the uniform boxed full-axis theorem gives precisely the negative counts (including exact δ_c and δ_f, and arbitrary closeness or strict side) plus the old positive root. If Θ_n→+∞, the unbounded-supercritical bridge gives only the old positive root, and δ_n>δ_f eventually because Θ_f stays bounded. If Θ_n→−∞, the unbounded-subcritical bridge gives one simple negative plus old positive, with δ_n<δ_c. Each case contradicts false rows.
Thus the inventory is uniform; this argument does not assume overlap between separated compact λ bands with λ→L_c, nor compare approximate thresholds in place of the exact ones.

## Nominal ratio checks
At exact nominal δ=L_0 r, δ lies strictly above δ_0 and below δ_c for small ε. The small physical root is strictly negative by its signed drift, with the old positive root the only strictly positive root. At exact nominal δ=L_c r, the corrected δ_c shift lies below nominal by order r/ε² in log ratio, while τ/(r/ε²)∼ L_c^(3/2)√(r ε)→0. Thus Θ_nom→+∞ and δ is strictly above δ_f; the unbounded-supercritical bridge applies and exactly the old simple positive root remains. There is no finite double at the nominal L_c ratio.

## Inputs and restrictions
This is a physical full-axis census restricted to η=1/6+ε>1/6 with ε→0, δ=λr_ε and λ ranging in fixed compact subsets of (0,∞). It does not cover λ→0 or λ→∞, fixed ε outside the asymptotic range, arbitrary t/b paths, or nonreal phase zeros. Root-position expansions are those of the corresponding prior windows, not claimed uniform across this whole classification. Sign and multiplicity statements use positive gauge normalizers throughout. Input proofs: [SEPARATED BELOW](SEPARATED_BELOW.md), [SEPARATED ABOVE](SEPARATED_ABOVE.md), [BOUNDED WATSON CENSUS](BOUNDED_WATSON_CENSUS.md), [UNBOUNDED SUPERCRITICAL](UNBOUNDED_SUPERCRITICAL.md), [UNBOUNDED SUBCRITICAL](UNBOUNDED_SUBCRITICAL.md), and [ZERO PHASE](ZERO_PHASE.md).
