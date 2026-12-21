# Arithmetic of one positive scalar K3,3+e numerator period

Use the existing exactly replayed projective q=4 scalar reduction in docs/period_q4_positive_graph_zeta3_zeta5.md. In its original edge order (01,03,13,23,04,05,14,15,24,25), the three labels are
  A=(3,1,2,1,2,3,2,1,3,2),
  B=(3,1,1,2,1,3,3,1,2,3),
  C=(3,1,1,2,2,3,2,3,2,1).
The explicit single fixed positive numerator N=2t^A+68t^B+5t^C on that same graph defines
  J=∫ N U_G^(-4) dlog t = 2 I_A+68 I_B+5 I_C = 5ζ(5)/6.
All three terms are absolutely convergent separately with strict proper-cut margins, so this is one convergent scalar numerator-inserted graph, not a difference of incompatible regulators. Its exact reduction is the existing star-triangle/Beta/planar-dual prism calculation. This is in the HT scalar reduction catalogue; it is not identified here with an unweighted single monomial period or with the physically signed, sourced amplitude.

Fauzan's irrationality theorem was separately formalized, e.g. Hyman's Archive of Formal Proofs entry (https://isa-afp.org/entries/Zeta_5_Irrational.html). It directly makes J irrational, and implies the three actual monomial values cannot all be rational. This corollary does not use any odd-zeta algebraic-independence theorem. The arithmetic theorem is external, not a consequence of the graph reduction. Separately, the original prism table and the beta factors give I_A = -7/120 + ζ(3)/20 and I_B = 7/2880 + ζ(3)/120, so both are already irrational by Apéry's theorem for ζ(3). The new ζ(5) isolation alone does not resolve I_C = -7/720 - 2ζ(3)/15 + ζ(5)/6; knowing separate irrationality of the two odd zeta values is not enough for that combination.

There is a quantitative form from the separate formalized Theorem 1.1 of Litsey, An irrationality measure for ζ(5), https://hexagonmath.org/pdf/2611.00841v1#page=20, Lean declaration Zeta5IrrationalityMeasure.zeta5_irrationalityMeasure_87. Its statement is |ζ(5)−p/q|>q^(−87) for all integer p and sufficiently large positive integer q. The author's §10 states that the kernel-checked proof uses only the usual axioms and has not been run through the independent lakecomparator checker. Apply the stated result to 6p/(5q); then for all sufficiently large q,
  |J−p/q| > (5/6)(5q)^(-87).
Likewise let r_i=p_i/q_i be any simultaneous approximations to the three original monomial periods, and L=lcm(q_A,q_B,q_C). When L is sufficiently large their weighted rational sum has denominator dividing L, so
  max_i |I_i−r_i| > (1/90)(5L)^(-87).
The constant follows from 2+68+5=75; no effective value of the sufficiently-large threshold is imported or claimed. This bound is only for simultaneous approximation, not an irrationality measure of each component.

## Boundary of the arithmetic inference

The exact complementary W4 radial cuts add to 20ζ(5), so at least one is irrational, but this does not select a cut. Selecting one needs a numerical statement about its specific combination of Li_3(1/2), Li_4(1/2), Li_5(1/2), and log(2) products (or a proof for that exact period by another method). Nonzero coaction in their canonical motivic lifts is not that statement. Ordinary log linear forms theorems do not control those higher-polylogarithmic combinations.

Likewise the exact prime-ramified relative factor H/π in the positive-width sourced HT cut is not a decomposition of the underlying signed I into known zeta-only values. An arithmetic theorem for H/π alone cannot classify the individual product I·H/π without information on I relative to that factor. No numerical arithmetic independence is inferred here from ramification, and no broader conjectural theorem is invoked.
