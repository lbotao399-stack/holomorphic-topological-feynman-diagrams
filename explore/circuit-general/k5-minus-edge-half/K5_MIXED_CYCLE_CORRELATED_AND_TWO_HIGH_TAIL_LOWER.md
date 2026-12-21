# Two correlated tilted moments and two new disjoint tail families

This improves the full lower to \(19.60568\) without enlarging the old degree-ten cube. The useful contribution comes from a positive high-edge tail conditioned on a neighboring exponent of exactly two; an independently evaluated two-high sector demonstrates both validity and the present precision bottleneck.

Let \((z_0,z_1,z_2)\) be the three moving-edge spherical variables. The previous full lower included (A) all \(n_i\le10\), and (B) exactly one \(n_i\ge11\) with the other two exponents at most one, after Jensen resummation. The new sectors are:
* (C) exactly one \(n_i\ge11\), another edge \(j\ne i\) has \(n_j=2\), and the remaining exponent is at most one (six ordered families);
* (D) the two edges of doubled weight two (both meeting at moving site 1 in the physical labels) satisfy \(n_0,n_1\ge11\), and the third exponent is zero.

These monomial families are pairwise disjoint and disjoint from (A),(B). No sign-conditioned cylinder lower is added.

## One conditioned high edge, one moderate correlated neighbor

Set \(P_k=1+c_1^{(b_k)}z_k\). The positive base measure for an ordered family \((i,j,k)\) now tilts by \(z_i^{11}c_2^{(b_j)}z_j^2 P_k\). Compute two exact moments \(m_0,m_1\) of that tilt with and without an extra power of \(z_i\) (that is, \(m_1\) has the extra power). The remainder theorem bounds the complete family from below by \(c_{11}^{(b_i)}m_0^2/(m_0-q_i m_1)\) with \(q_i=1\) for a weight-two edge and \(q_i=23/24\) for the weight-one edge. This uses correlation with the neighbor through the directed tilt moment, not an independence approximation or a larger full cube.

At \(K=1536\), 63,882 directed contractions over the six families give additional spherical \(S\) at least \(0.0000114503483319287710481018924043808140\), i.e. physical gain at least \(0.0163223795686794805872458542346921945170\). The output certifies the exact same positive moment expansion used previously and takes less than three seconds in hosted V8.

## Two high edges with a genuine joint Jensen check

For (D) both inverse factors have exact geometric tails. Tilt by the product \(z_0^{11}z_1^{11}\), and let \(m,p,q\) be its moments with no extra power, with one extra \(z_0\), and with one extra \(z_1\), respectively. There is no factorization assumption. The function \((x,y)\mapsto[(1-x)(1-y)]^{-1}\) is jointly log-convex (its log is \(-\log(1-x)-\log(1-y)\)), hence Jensen directly gives
\[
 \mathbb E\frac{z_0^{11}z_1^{11}}{(1-z_0)(1-z_1)}
 \ \ge\ \frac{m^3}{(m-p)(m-q)} .
\]
The denominator differences are strictly positive in the original measure. For a rigorous lower, it is sufficient to take their positive directed upper endpoints even if the corresponding lower endpoints suffer cancellation.

Because the third edge exponent is zero, conditional angular directions of the two leaves relative to the shared vertex give a product of exact even angular moments. Contract each leaf into a short polynomial of the central site before doing the final shared-site contraction. This is a positive measure argument with signed expansions inside the exact finite moments, not independence of the full tilted edge variables. The check uses only \(m,p,q\) for this one selected edge pair. At \(K=1024\) and 143,521 directed central contractions it gives \(S\) gain \(0.0000000161937548349857190072346253755649\), i.e. physical gain \(0.0000230840674358988319613569194382439599\). This is real but small. The transferred high moments have wide intervals from expanding two correlated high powers, yielding upper denominator differences of roughly \(0.0005410\) despite negative lower interval endpoints; improving this precision or finding a better positive-basis contraction would be required to make that sector pay for its cost.

The plain Node BigInt checkers are k5_mixed_cycle_medium_neighbor_edge_tail_lower.cjs and k5_mixed_cycle_two_high_joint_jensen_check.cjs. The first takes the previously verified (A),(B) endpoints and the independently verified (D) endpoint as explicit constants; replay the second to verify (D). Adding each exactly once gives the directed full lower \(19.6056893852672601687544387083275533476427\), hence
\[
 \boxed{19.60568<P+Q<26.556.}
\]
No other double-high family or full period is claimed; the useful gain is overwhelmingly (C).
