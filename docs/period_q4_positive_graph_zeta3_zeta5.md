# A pointwise positive three-graph ζ(5) isolation at q=4

In K3,3+e edge order (01,03,13,23,04,05,14,15,24,25), let I_A,I_B,I_C be the actual convergent q=4 projective scalar periods with labels
A=(3,1,2,1,2,3,2,1,3,2),
B=(3,1,1,2,1,3,3,1,2,3),
C=(3,1,1,2,2,3,2,3,2,1).
Then
  2 I_A + 68 I_B + 5 I_C = (5/6) ζ(5).
The graph integrand is genuinely pointwise strictly positive: in the common positive chart the numerator is 2 t^A+68 t^B+5 t^C against U_G^(-4) d log t. Thus it differs from the older q=3 signed three-graph witness, and from positive identities constructed by changing integral variables across signed densities. It does not imply irrationality, an effective denominator bound, or any arithmetic independence.

Exact reduction. The star at vertex 3 has total index 4, so its multiplicative star-triangle transformation has no multinomial, and the transformed triangle exponents are 4 minus their opposite old arm exponents. Merge edge 01 with the new parallel edge. In reduced edge order (01,02,12,04,05,14,15,24,25), its indices are (a0−a3,4−a2,4−a1,a4,…,a9) with zero-based a_i. The exact beta factors for A,B,C are 1,1/2,1/2, respectively. For planar dual prism apply the explicit edge permutation (6,7,8,0,3,1,4,2,5), and exponent complement b→4−b. Canonical prism rows and coefficients before beta:
- A: (1,2,2,2,1,3,2,1,2), −7/120+ζ3/20;
- B: (1,1,3,2,3,1,1,1,3), 7/1440+ζ3/60;
- C: (1,1,3,2,2,2,3,1,1), −7/360−4ζ3/15+ζ5/3.
After the rational beta factors the constant and ζ3 columns cancel exactly in ratio 2:68:5, leaving 5ζ5/6. Every source graph, reduced and dual representative has strict proper-subgraph convergence margin exactly 1. The source degree is 20 for each label, as required at five loops.

Discovery used the published exact prism_q4 table, then rebuilt the whole 106-row prism system in memory (0.63s) via repository regulator-free exact relations and confirmed all three rows verbatim. It did not fit a numerical value.

## A positive two-graph ζ(3) identity on the same family

For D=(3,1,2,1,2,3,2,2,2,2), the same exact reduction goes to prism row (1,2,2,2,2,2,2,2,1), with proper-cut margin 1, and gives I_D=−7/360+ζ3/60. Combining with I_B above gives **8 I_B + I_D = ζ(3)/12**, also pointwise positive in the common chart. No claim about minimal support is needed.

For either identity, multiplying its positive numerator by U_G^(q−4) raises the level to any integer q≥4 without changing the integrand pointwise. Expansion yields a positive finite sum of separately convergent higher-level periods, not fixed two- or three-graph support.

Replay from the repository root: `PYTHONDONTWRITEBYTECODE=1 PYTHONPATH=explore/circuit-general/cores:code:explore/circuit-general/k33e-nonpositive-stars python scripts/period_q4_positive_graph_zeta3_zeta5_replay.py`. This rebuilds all 106 prism rows before checking both reductions.
