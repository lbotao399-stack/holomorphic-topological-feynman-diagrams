# Sparse level-five lift of the positive ζ(5) density

Use the fixed K3,3+e edge order (01,03,13,23,04,05,14,15,24,25). The q=4 positive triple's cotree shifts give a pool within which three particular q=5 graph periods isolate ζ(5):
  241 I_P + 59 I_Q + 527 I_R = (5/144) ζ(5).
P=(4,1,1,3,2,4,4,1,2,3),
Q=(4,1,2,2,3,3,3,3,2,2),
R=(4,1,2,2,3,4,2,3,2,2).
The pointwise numerator is the strictly positive polynomial 241 t^P+59 t^Q+527 t^R in a common q=5 chart. It is not the full multiplication of the previous numerator by U_G: only three of the actual cotree children remain, with new coefficients obtained by exact graph reductions. Their three respective parents and zero-based cotree index sets are B with {0,3,4,5,6}, C with {0,2,4,6,9}, and C with {0,2,4,5,9}, where A/B/C are the q4 labels in period_q4_positive_three_graph_zeta5.md.

All three selected children have trivalent vertex-3 star sum exactly 5. Star-to-triangle therefore has one term, followed by the shared beta and planar duality. Exact source values and intermediate rows:
- P: reduced (1,4,4,2,4,4,1,2,3), prism canonical (1,2,4,3,3,1,1,4,1), beta 1/3. Value 31/16128 − ζ3/672.
- Q: reduced (2,3,4,3,3,3,3,2,2), prism canonical (2,2,3,2,2,3,3,1,2), beta 1/2. Value 31/2688 + 103ζ3/2880 − 53ζ5/1008.
- R: reduced (2,3,4,3,4,2,3,2,2), prism canonical (1,2,3,2,3,3,3,2,1), beta 1/2. Value −5/2304 − 67ζ3/20160 + ζ5/168.
All nine convergence margin tests are exactly 1. Rebuilt 951/951 prism coefficients from exact repository relations in memory; no numerical fitting. Cancellation (0,0,5/144) checked directly.

The present certificate verifies the three-term identity and its convergence, not minimality over other positive representations.

## Tiny exact witness replay

Run with PYTHONPATH for repository explore/circuit-general/cores and code; first load verify.py definitions with its __main__ block omitted. Append below. The previous q4 note verifies the full cotree dual dictionary.

The standalone `scripts/period_q5_sparse_positive_zeta5_replay.py` rebuilds the q5 prism system; run from repository root with `PYTHONPATH=explore/circuit-general/cores:code python scripts/period_q5_sparse_positive_zeta5_replay.py`.
