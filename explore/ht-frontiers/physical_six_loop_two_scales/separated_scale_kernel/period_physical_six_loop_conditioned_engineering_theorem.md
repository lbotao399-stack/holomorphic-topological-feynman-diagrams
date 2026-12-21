# Consolidated conditioned engineering theorem for the complete six-loop period

This gives a single certified architecture covering the retained six-dimensional integral, combining comparable-shell whitening, a universal positive separated fallback, and a geometry-certified omission. It is not an executed global integration. In particular the final signed coefficient contractions and the positive absolute-coefficient budget may still be very large.

## 1. Tail, grid, and rigorous sector labels

Use the certified log-coordinate cube \(|u_i|\le48\) in the four effective conductance ratios and \(|w_i|\le94\) in the two held split logits. The physical time-ratio cutoff \(\eta=10^{-20}\) bounds the omitted exterior mass by \(4.35\cdot10^{-4}\). Partition into log boxes with angular/logit coordinate width at most \(1/160\), and use the previously certified 25-point tensor Gaussian rule on retained complete log cells. Its analytic quadrature error is \(<4.2\cdot10^{-6}\), before node/kernel evaluation errors. Angular labels below are assigned to whole two-dimensional angular log cells by rigorous interval bounds on all \(z_i\), never just by their centers. Cells not wholly classifiable receive an ambiguous label and are retained. The logit coordinate factor is unchanged; omitting complete angular cell products removes their full 6D cells, so there is no unaccounted quadrature of a discontinuous pointwise indicator.

Use core cutoff \(\tau=1/200\). A certainly core angular cell has \(\max_i z_i\le1-\tau\). In a deep corner i label the depth \(t=1-z_i\) by shell number j when \(\tau R^{-(j+1)}<t\le\tau R^{-j}\), \(R=9/8\). Boundary cells may remain ambiguous. Since \(e^{48}<10^{21}\), every coordinate reaches \(z_i>1/(3\cdot10^{42})\); hence \(t>2/(3\cdot10^{42})\) and there are at most H=780 relevant shells per corner. A certainly core cell has \(\Delta(z)\ge\tau(1-\tau)\) and impedance condition at most \(4/\Delta(z)<805\): if the maximum z coordinate is ≥1/2, use its product with the rest, and otherwise \(\Delta(z)=(1-\sum z_i^2)/2\ge1/4\). Everywhere on the retained log cube the weaker \(\kappa\le2\cdot10^{43}\) follows from \(\Delta(z)\ge(2/3)\min_i z_i\).

Omit products between two definitely different-corner cells only if \(j_A+j_B\ge K=536\). Then \(t_A t_B\le\tau^2R^{-K}\le10^{-32}\). The graph-mask joint tail proof bounds their omitted absolute physical mass by \(6.4\cdot10^{-5}\): for both depths ≤τ and product ≤\(10^{-32}\), the summed witness threshold obeys \(L\ge\log((1-\tau)^2/(4\cdot10^{-32}))\). For each critical count its gamma-tail factor is decreasing in L, and at this lower bound \(\exp(-3L/4)<3\cdot10^{-24}\) and \(3L/4<56\). This gives exactly the k=16 bound of the refined path-charge table. No depth or corner omission is made on ambiguous cells.

Of H²=608400 possible shell-label pairs for each ordered pair of distinct corners, this eliminates 464484 (76.35%), leaving 143916; these are block counts, **not** an assertion about what fraction of quadrature nodes, CPU time or physical mass those labels carry.

## 2. Exact low-rank and fallback coverage

At a fixed corner, same and adjacent shell pairs admit the same rank-144 positive whitening rule at \(10^{-6}\) relative scale-kernel tolerance. For adjacent shells use a fixed reference depth at their shared boundary; every depth in either shell is within R of that reference. The generalized trace bound of the comparable-sector theorem, followed by independent determinant normalization per branch, gives whitened eigenvalues in [8/9,9/8] with no constraint on the ratio of their minor conductances. For a same shell choose any reference depth within it. There are at most 7014 ordered same/adjacent distinct-label or diagonal products across the three corners (\(3(3H-2)\)). A larger shell offset may still be comparable if tested separately, but is not required for this guarantee.

Every retained pair not handled this way has a rigorous universal positive fallback: the fixed-hotspot disk rule with relative scale tolerance \(10^{-6}\) needs at most \(R_g=60,903,552\) features at the conservative global \(\kappa\le2\cdot10^{43}\). Certainly core–core pairs can instead use \(R_c=8,804,352\) features at \(\kappa\le805\), though a single shared fallback is sufficient for correctness. For smaller selected blocks, use the cheaper of a direct exact conic recurrence and the separated fallback. These ranks certify relative error in the **positive scalar scale kernels**, not in the signed graph period. They may be increased to meet an absolute period budget.

## 3. Masked fallback without a quadratic shell or triangle-pair sum

The condensed signed coefficient matrices \(C_k\), \(31\le k\le55\), already include the source, radial Beta and b insertion. Let \(M(z)\) be the branch moment vector after integrating its held-split coordinate by the chosen Gaussian rule, with the two other split angles already represented by the exact conditional masters or certified numerical enclosures. Its dimension is d (use the sparse, permutation-closed occurring monomials only). At any positive scale-master H node, for every shell class build the branch vectors
\[
 V_{a,c,i}(H)=\sum_{z\ \mathrm{in\ class}\ (c,i)} \omega_z\,M(z)
                    [\mathrm{tr}(HZ(z))]^{-a},\qquad 1\le a\le25.
\]
All entries and weights are nonnegative; core and ambiguous nodes have separate vectors. Build *both* prefix and suffix sums in depth order for each corner, without subtracting two nearly equal vector sums.

For a classified A shell (corner c, depth i), its fallback partners are:
- core and ambiguous B cells;
- same-corner prefixes \(j\le i-2\) and suffixes \(j\ge i+2\) (same/adjacent are assigned to whitening);
- different-corner prefixes \(j<K-i\) in each of the other two corners (later depths are omitted).
These sets are disjoint. For A core or ambiguous labels include every B class, unless running a separate certainly core–core fallback, in which case exclude just that class pair and charge it to its own kernel. Thus for each H one can compute the fallback contraction by one \(V^T C_k V_{\rm partner}\) per A class and exponent, where the partner vector uses only a constant number of prefix/suffix sums. The same computation with \(|C_k|\) gives the positive absolute-coefficient error budget with the exact same masks, without taking a numerical difference between two large positive block sums. The whitening pairs are computed separately in their common references. The Laplace master approximation is a finite separated representation in both arguments, so this procedure no longer needs either a quadratic shell-pair loop or a quadratic triangle-pair conic table in the fallback.

## 4. Costs and honest end-to-end error ledger

At the illustrative earlier grid \(S=384000^2=147456000000\) angular nodes per branch and 752000 held-split nodes, the factorized moment table still has up to \(27,721,800,192,000,000\) distinct branch-vector calls when exploiting coordinate and leaf exchanges. Those can dominate cost and are not yet practically evaluated. A cheap same/adjacent shell can meet the 144-feature rule with a common reference, so the total number of scalar-kernel feature/shape encounters in this part (counting both branch arguments per product block, before the fixed exponent count) is at most \(6\cdot144\,S=127,401,984,000,000\). A single universal fallback uses at most \(R_g S=8,980,594,163,712,000,000\) universal-node/triangle-node pairs, about 605 times fewer than the previously counted 5.4358×10²¹ distinct scale-pair conic calls; this is an **analytic sampling count**, not a speedup claim. Per H, sparse signed contractions require \(O(BN_C)\) operations, where \(N_C=\sum_k\operatorname{nnz}(C_k)\) and \(B\le2342\) is the count of A classes (three shells lists plus core and ambiguous). Weighted feature assembly and prefix/suffix storage per H require \(O(25(S+B)d)\); a total arithmetic bound is \(O(R_g[(25 S+25 B)d+B N_C])\) for the fallback, plus the branch moment table and cheap product blocks. The older blockwise direct fallback can be cheaper on small sparse subsets. The counts explicitly expose what remains expensive: certified branch-feature computation, the universal shape/feature loop, and the signed coefficient contractions—not a lost unknown exponential denominator.

For a target absolute budget assemble:
- exterior physical tail \(<4.35\cdot10^{-4}\);
- omitted deep incompatible pairs \(<6.4\cdot10^{-5}\);
- analytic quadrature \(<4.2\cdot10^{-6}\);
- kernel perturbations and node precision separately.
For each positive separated kernel block with relative error ε use absolute contribution bound \(\varepsilon/(1-\varepsilon)\) times its computed positive \(|C_k|\) masked sum, and increase rank or switch to interval conic evaluation if its allocation does not pass. If those kernel and node totals are each certified below \(10^{-5}\), the total absolute enclosure error is below \(5.24\cdot10^{-4}\). The last two tolerances have not been achieved for a full period here, so this is a conditional certificate design, not a numerical enclosure of the complete signed value. No favorable sign of the signed contractions is assumed anywhere.

## Exact parameter replay

Standalone [exact replay](period_physical_six_loop_conditioned_engineering_theorem_replay.py).
