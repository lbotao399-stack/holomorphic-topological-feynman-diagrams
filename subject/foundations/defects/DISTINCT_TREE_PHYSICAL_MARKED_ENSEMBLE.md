# A positive ensemble of four fully physical assignments isolates the marked switch

> **Normalization audit:** Absolute prefactors of articulated assemblies are provisional pending a comparison between the original real Schwinger measure and the closed surrogate. Relative ratios and standalone blocks are separate. See the [index notice](../../../HT_EXACT_REDUCTIONS.md).


Use the three-K4 detachable path from [the distinct-articulation rule](DISTINCT_ARTICULATION_SIGN_CORRELATION.md), mark the middle block at its two distinct articulation sites 0,1, and keep the leaf reference sources and their physical winning chord labels fixed. In the middle use λ=(-μ,+μ,ℓ,−ℓ). This note proves a sign switch for a positive equal-weight ensemble of four full physical image-summed assignments, and identifies precisely the obstruction to isolating the reflected endpoint contribution by a single label using these permutation identities. It makes no claim that any one assignment in the ensemble has opposite signs.

## Exact marked symmetry decomposition at this source

Let J_ij be the native middle-block marked coefficient with only ij reflected, and E=−J_01 its tree-gauge version. Set F(μ,ℓ)=J_02(μ,ℓ), U=(F(μ,ℓ)+F(μ,−ℓ))/2, V=(F(μ,ℓ)−F(μ,−ℓ))/2, and W=J_23. Each is a homogeneous cubic in the two source coordinates. Block site permutations that individually interchange 0,1 or 2,3 preserve the marked subset. The ordinary edge permutation is even; a native edge reversal contributes its image sign as before, independent of the marks. Thus

    J_03=U−V, J_12=−U+V, J_13=−U−V,

using cubic oddness under simultaneous source sign reversal. W is even in μ and odd in ℓ. The all-negative signed class, which can be represented by reflecting all six edges, is odd under either interchange individually because the reversed edge is reflected. Its cubic restricted to (μ,ℓ) is therefore odd in each variable, which is impossible in homogeneous degree three. It vanishes on this source plane (no claim is made for general marked sources outside it). The all-direct block cannot contribute in the detached all-site localization.

Apply the same tree-gauge conversion to the other six signed classes. For middle chord labels (α,β,γ) its marked physical coefficient is exactly

    K_mid = αβ E
            + [γ(α−β)−α−β] U
            + [γ(α+β)+α−β] V
            + γ W.

In every single assignment both brackets are ±2: either α=β or α=−β and precisely one of the differences/sums is nonzero. Thus the elementary swap identities do not isolate E in any single assignment. The bracket estimate for E alone consequently cannot decide a full single-label sign. The same underlying obstruction has a direct label interpretation: the switch reversing the marked or complementary pair fixes its reversed edge, but that reversal flips the reflected-image coefficient, so a physical label assignment is not itself fixed by that swap on the directed chart.

## Explicit full physical ensemble

Middle edges are (01,02,03,12,13,23). The left copy has order (04,05,06,45,46,56), the right has (17,18,19,78,79,89). Append the physical root edge (r0). In each leaf use edge labels (D,D,N,D,D,N) and the reference local source. Set the root edge to N. For each of the four pairs α=β∈{±1}, γ∈{±1}, the middle edge vector is

    (αβ, αγ, −βγ, α, β, γ),

where + is N and − is D. In particular the first entry has been changed from the isolated even-profile label convention: the articulation at 1 changes its global parity constraint. These assignments satisfy all ten actual global parity equations product incident χ=(-1)^(1+outdegree). The outer tree labels and leaf labels do not vary. In a global direct-tree representative the chord weights are exactly the stated independent middle and leaf chord labels; changing a tree label has no direct-tree image coefficient. The tree gluing sign calculation then applies in each physical assignment, including all signed image terms. A balanced middle block may connect two unbalanced leaves in the signed circuit join, so the joined-block veto by itself would not remove it here. Instead the exact differential pullback to standalone block coordinates holds also for balanced blocks. Each standalone K4 candidate has top degree nine in its four spatial and five projective time variables. In a balanced block its artificial signed translation vector annihilates every real edge argument (switch to ordinary differences), while hol rows have no real spatial dependence. Thus that standalone top wedge is identically zero, and so is its glued pullback. This argument also handles a balanced leaf and requires no integral over its free translation.

Average the four actual physical amplitudes with positive weights 1/4. In the localized value, the mean coefficient vector of (E,U,V,W) is (1,0,0,0). Thus both leaves contribute their actual image-summed localized magnitude 1/6, the middle uses the marked E (normalized magnitude 1/24 at ℓ=0), and the distinct-site tree gives the factor 1/4. At μ=1 the ensemble amplitude is, up to the same fixed common sign for all ℓ,

    (1−κℓ²)/3456.

By [the exact marked-κ bracket](DETACHED_K4_MARKED_KAPPA_BRACKET.md), it has strict opposite signs at ℓ=1/2 and ℓ=1, with respective magnitude lower bounds (7/512)/3456 and (835/860160)/3456. The whole inward lower-chain error at fixed δ is bounded by the same high-pivot estimate applied separately to each actual physical label (not assigned to an already summed approximate coefficient). The positive average error is therefore <10^-9 for 0<δ/A≤10^-466, smaller than both localized margins. Hence the ensemble switches signs also at that named finite width. The exact constant is the subsequent localization limit, and the result is not a switch for any one fixed label.

Exact combinatorial and arithmetic check: check_distinct_tree_physical_marked_ensemble.py verifies the global parity, the fixed-label bracket obstruction, the ensemble stencil, and both finite-width margin comparisons.

[Exact global parity and ensemble replay](check_distinct_tree_physical_marked_ensemble.py).
