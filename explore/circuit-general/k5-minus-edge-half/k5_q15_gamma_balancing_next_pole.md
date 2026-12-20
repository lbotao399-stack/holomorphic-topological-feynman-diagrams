# Exact q15/2 test of the symmetric-tip Gamma-balancing family

The three canonical pairs for m=7 (doubled pole 15) are 1267667262→1267767252, 2266626537→2257635627, and 2266635447→2257644537. The test does not use the conjectured ratio: extremal direct-boundary sums and the individual-value solve are independent constructions.

## Scoped exact reduction and reproducible raw rows

The six target orbits have 156 distinct strict canonical q13 predecessors across all cotrees. Their full ordinary/marked shifted rows give 1,648 nonempty primitive rows and 1,697 positive q15 columns. For every surviving positive column, reverse all possible adjacent one-edge transfers to obtain candidate strict position sources, together with the columns themselves. The 12,786 candidate roots give a final scoped matrix of 7,018 distinct exact rows. Only position rows whose entire unresolved positive support is in those 1,697 columns are used. Matrix SHA256 including deterministic rooted provenance: 9aa1eef81efae0c1dbe6e484281667cd7ebb1a4d78b4f2a82105b50470816399.

Eliminate all nonfamily columns by sparse exact primitive integer row operations. There are 1,691 nonfamily pivots, then the restricted exact family rank is six. Therefore each target has an original-row singleton recipe with no other unknown positive upper period; recipe support sizes are 956, 960, 956, 962, 956 and 956 in lexicographic target order. The full signed original-row recipes have deterministic body SHA256 399a3c26f5c002739beee479ea385a5693312d061b70d55fc45efcbb4eddc5b0. Physical reconstruction after including all uncombined original upper terms leaves 85 lower q13 labels and 3,542 direct q15 labels in their union. The exact combined mapped RHS body has SHA256 548e10cf6b83aa70bc3c3d4b96254da2c2d15d8bb2f18250a58c5044539e3be8. Each lower label has an exact pair in the pinned 17,979-row q13 table, SHA256 ffc34add543436fc24d13a867d0da60cd75f91aaa2114b6208ac57943f9be450.

Independently enumerating all 1,022 nonempty proper subgraph tests by union–find verifies every one of the 9,502 uncombined tuples in these six witness combinations, including 85 lower q13 source tuples and 9,417 raw upper q15 tuples. The minimum doubled convergence margin is one at both poles. Arithmetic uses the established direct terminal-inversion calculation at n=15, with cached rational inner star/density kernels, not numeric quadrature or a prefixed Gamma relation.

## Separate direct-boundary sum controls

The uniform one-row direct boundary identity has independently been evaluated at q15 for all three canonical moves; it does not rely on a rank witness or ratio assumption:

| p | pi^5 coefficient of A+B | pi^7 coefficient of A+B |
|---|---:|---:|
| 1 | 8515811/1012137984000 | -1896741/2233382993920 |
| 2 | -77987599/4250979532800 | 7472731/4020089389056 |
| 3 | -6955693/54499737600 | 25992743/2010044694528 |

Every original term in these three controls independently passes all proper cuts with minimum doubled margin one. The direct RHS body SHA256 is a646f1deb31e4b6e474f22904bae438e3daef34ffc8ce88dfcf26ad012c2b206.

Replay files: `k5_q15_gamma_family_exact_rhs.py` reconstructs the rank, full physical RHS, and independent cuts; optional `--emit` emits compressed recipe/RHS bodies. `k5_q15_gamma_family_evaluate.py <pinned q13 TSV>` evaluates all six using the cached direct helper `k5_q15_gamma_cached_direct.py`, with zero-, first-, and second-order direct controls against the established general evaluator. A separate Laurent-polynomial implementation in `k5_q15_gamma_laurent_direct.py` was used as a control at nonzero tensor degree. `k5_q15_gamma_independent_sums.py` is the small independent direct sum calculation.

## Exact outcome

The explicit six-value run completed normally; all 3,542 distinct direct RHS contexts were evaluated. The output below is in the ordered (pi^5, pi^7) basis, sorted by family rather than by label:

| p | Endpoint | Lexicographic label | pi^5 | pi^7 |
|---|---|---|---:|---:|
| 1 | A | 1267667262 | 8515811/2226703564800 | -172431/446676598784 |
| 1 | B | 1267767252 | 8515811/1855586304000 | -517293/1116691496960 |
| 2 | A | 2266626537 | -77987599/9352154972160 | 37363655/44220983279616 |
| 2 | B | 2257635627 | -77987599/7793462476800 | 7472731/7370163879936 |
| 3 | A | 2266635447 | -6955693/119899422720 | 129963715/22110491639808 |
| 3 | B | 2257644537 | -6955693/99916185600 | 25992743/3685081939968 |

The sorted numeric manifest `k5-q15-gamma-family-values.tsv` has SHA256 9cbb8e9998fd4daf5c50f20897c48d2c25457898e0f03345c160e1ef745aaa52. In every pair the exact difference B−(6/5)A vanishes after linearly evaluating both endpoints from the pinned q13/direct q15 RHS. The three independently evaluated sums agree exactly with the sums of those numerical coefficient pairs, not just the observed ratio. No Γ ratio was used to recover an endpoint or in the elimination.

The cached direct evaluator was cold checked against the established general tensor evaluator at k=0,1,2 for direct labels 1167626727, 1157635737 and 1156636737 respectively. A separate Laurent-polynomial implementation checks nonzero-degree direct samples (k=1 and k=2) by exactly dividing the nonperimeter Gram factors after assembling a numerator and produces the same rational pairs. These are independent arithmetic controls on the large direct batch, not a second full numerical q15 table. This result completes the requested next-pole symmetric-tip validation only; no all-pole ratio or q17 numerical family result is inferred.

The preceding public [finite-family result](k5_gamma_balancing_family.md) defines the normalization. Use the archived [q13 coefficients](k5-q13.tsv) as the evaluator's positional input. A separate cold full replay repeated every original proper-cut and all 3,542 direct values, and a second small direct-sum run reproduces all three sums and the RHS digest.
