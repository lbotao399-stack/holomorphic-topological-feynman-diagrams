# At q=19/2 all nonpositive numerator depths reduce to at most three

Put the depth at `k=−min(d_i)` for a nonpositive-deficit label. [An all-pole analytic position rule](k5_deep_negative_monotone_position.md) gives strict single-row depth lowering at `k≥m−1`, where the odd doubled pole is `2m+1`. For this fixed pole it reaches every label from depth eight onwards, 4,714 labels. A cold [q19 replay](k5_q19_deep_negative_monotone_position.py) checked 20,490 original or uncombined shifted index tuples against all 1,022 proper cuts, minimum doubled margin one.

At depths seven, six, five and four, first use only strict rows with no higher-depth input. The remaining cap-edge blocks have sizes 12, 30, 59 and 90. In each block substitute already established higher-depth reductions to form exact rational projected rows on that block. The [layered replay](k5_q19_negative_layers_through4.py) computes full characteristic-zero ranks in all four blocks, not only a modular test:

| Depth | Projected rows | Rank |
|---:|---:|---:|
| 7 | 36 | 12 |
| 6 | 133 | 30 |
| 5 | 296 | 59 |
| 4 | 488 | 90 |

The independent cold replay reproduced the ranks and all row digests, and checked all 1,022 cuts for each of 15,866 original or uncombined local-subsystem vectors, minimum doubled slack one. Thus every strictly convergent q19 nonpositive period is determined by exact position recurrence from at most degree-three direct tensor seeds. This is a constructive reduction and a depth cutoff at one pole, **not** an already tabulated coefficient table for the 422,057 nonpositive labels or a claim that all seed integrations have the same cost.
