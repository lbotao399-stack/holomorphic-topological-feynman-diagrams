# Cycle-aware certified boundary tail for the actual two-scale six-loop shape integral

This is an absolute bound on the regions discarded by compactifying the *two branch shapes*, at the actual fixed source λ=(2,2,1,1001/1000,−1001/1000,−2,−2,−1). It improves the previously loose full-time tail and does not assume that the signed automorphism average is positive. No complete interior signed cubature is certified.

**Sharper top covariance via first cycle birth.** In each global max-edge chart, order the 12 free times increasingly and append chart time t_b=1. Let P_k be the increasing prefixes. For a top edge e, let ℓ_e be the first position where e lies on a cycle of P_ℓ. If this happens immediately on adding e, use K_ee≤1/t_e, K=Cᵀ M⁻¹ C. Otherwise e is a bridge in P_(ℓ−1). Choose a vertex cut exposing e as the only crossing edge among that prefix. For any circulation j=CᵀX, conservation gives j_e as a signed sum of the other cut edges. Weighted Cauchy–Schwarz yields
j_e² ≤ (Σ_(f≠e on cut) 1/t_f) Σ_f t_f j_f² ≤ (β_e/t_ℓ) XᵀMX,
where β_e is the minimum number of other graph edges crossing such an exposing cut. Taking the supremum over X proves K_ee≤β_e/t_ℓ. Use the rational factor ceil(4√β_e)/4 to upper-bound the square root in the top product. The replay explicitly checks all chart-deleted graphs still have every edge on a cycle (also follows from 3-edge-connectivity here), so each birth occurs inside the free order.

Consequently the ratio exponent slack for prefix P is now
α_I(P)=|P|−(3/2) h(P)−(1/2)|I∩cyc(P)|,
where cyc(P) is the set of nonbridges in that prefix. Each edge covariance prefactor is charged on the transition where it first enters a cycle; a newly added edge closing a cycle needs no prefactor. All α≥1 on this graph: a singleton costs no covariance power, and for larger proper P the earlier strict forest-rank bound already gives at least one. Keep the exact spanning-tree hol current maxima and valid physical partition weights of ../physical_six_loop_compact_log_flow_and_tails.md, with hafnian matching factor 15.

**Tail event specific to a branch.** The two shape gauges divide each branch time by its own branch maximum, not the global maximum. For branch A its min/max ratio is exactly the product of ratio coordinates s_k over the active prefixes with 1≤|P_k∩A|≤5. The same applies to B. Inactive prefixes are integrated with their original factor 1/α_I(P). In each active prefix use x_k=−log s_k. The active log sum exceeds a=log(1/ε) precisely on the discarded branch region. Group its rate-one exponentials (j of them) into Gamma(j,1). Conditioning on faster rates gives the following upper bound after unnormalized integration:
ε·[Σ_(r=0)^(j−1) a^r/r!]·∏_(active α>1)1/(α−1)
for j≥1, times the inactive weights; for j=0 use ε with the same accelerated product (Chernoff at 1). The conditional bound holds also if the faster sum already exceeds a, because exp(faster−a)≥1 then. The union bound for the two branches is allowed even where both fail; one automorphism orbit weight can sum the two branch coefficient arrays, since all graph automorphisms either preserve or exchange the two branches.

**Exact global coefficients and practical-size cut budgets.** The exact prefix DP threads the ordered-prefix activity test, number j of active rate-one ratios, and bridge cut factors; all transitions are integer after a common rational denominator at each depth. It finds max j=5 and the divided-normalization tail bounded by
ε Σ_(j=0)^5 C_j Σ_(r=0)^(max(0,j−1)) a^r/r!,
with approximate C=(8.30302152265277e14,1.0709902233189722e15,2.5524451578389112e14,5.2688160522580945e13,7.88036400932429e12,5.724677965489938e11). Exact fractions are printed by the replay. For no cutoff the same cycle-aware covariance bound gives complete absolute mass ≤9.4665654468e12 (divided normalization). Restoring the physical factor |(-1/2)^3|=1/8, the discarded shape-tail bounds are respectively
- ε=10^(-18): <0.03101 (use a<42);
- ε=10^(-19): <0.00356 (use a<44);
- ε=10^(-20): <0.000435 (use a<47).
The exact rational inequalities are asserted in the code. This is substantially sharper than the loose sqrt(ε) exponent or tilting all global-time prefixes. Absolute tail control is valid after the two full signed scale integrations by triangle inequality, so applies directly to the compact branch shape representation even though its signed density changes sign. Interior ten-dimensional certified cubature remains open.

Portable exact standard-library replay (141 orbit representatives, all 2232 ordered signed partition locations included through their absolute weights):

Standalone [exact prefix-DP replay](sharp_branch_shape_tail_replay.py).
