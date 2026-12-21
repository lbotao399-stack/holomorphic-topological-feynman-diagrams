# Strict directed same-pole anchoring at every half-integer K5 pole

Let N=2q be odd and assume the original K5 scalar exponents α are balanced integers with all proper Schwinger cuts strict. The analytic direct charts cover every nonpositive-deficit input and every positive-deficit input with at least one nonnegative inverse gap. What follows reduces every remaining input to positive-deficit gap-zero direct anchors, uniformly in N. It does not materialize an all-pole numerical table.

## Original same-pole row

Write β=q−α and use the position realization J(β) with normalized measure \(d^Ny/\pi^q\) per moving vertex. The Schwinger normalization is \(J(\beta)=\Gamma(q)I_q(\alpha)/\prod_e\Gamma(\beta_e)\). For any two distinct old labels v,w, fix w as one of the two fixed vertices and integrate v. The divergence of \(y_v-y_w\) against the original density gives, after multiplying by two and converting to \(I_q\),
\[
0=C_{vw}(\alpha)I_q(\alpha)
+\sum_{x\notin\{v,w\}}
 \left[(N-2-2\alpha_{wx})I_q(\alpha-e_{vx}+e_{wx})
 -(N-2-2\alpha_{vw})I_q(\alpha-e_{vx}+e_{vw})\right],
\]
where \(e_{ij}\) denotes the corresponding coordinate vector and
\[
C_{vw}(\alpha)=-3N+4\alpha_{vw}+2\sum_{x\notin\{v,w\}}\alpha_{vx}
             =-N+2d_v+2\alpha_{vw}.
\]
Indeed, \(2(y_v-y_w)\cdot(y_v-y_x)=|y_v-y_w|^2+|y_v-y_x|^2-|y_w-y_x|^2\); the ratio of Gamma normalization for one shift turns the coefficient \(2\beta_{vx}\) into \(2(\beta_u-1)=N-2-2\alpha_u\) for the destination \(u\). All original shifted records, not just their orbit aggregates, are strict by the next section. Thus the derivative is absolutely integrable by finite linear combination. To justify the divergence directly, fix other positions and use polar rays about w for v. Almost every ray misses the finitely many other singular sites. Radially the derivative of the density times \(r^N\) is absolutely integrable by Fubini. Both endpoint limits exist and must equal zero, as the original nonnegative density is integrable with measure \(r^{N-1}dr\) on almost every ray. Therefore the radial boundary vanishes without discarding contact terms.

## Directed admissibility and termination

Put \(r_{ij}=d_i+d_j-\alpha_{ij}\). In the unresolved cone all r are positive integers, \(\sum r=N\), \(\deg_r(i)=2d_i\), and every \(r_{ij}<q\). Choose w once and keep it fixed. If there is an edge incident to w with \(r_{wv}=\lfloor q\rfloor\), choose v as its other endpoint; otherwise choose any v distinct from w. There can be at most one edge of this maximal weight anywhere at an unresolved node, since the other eight positive weights have sum at least eight and \(2\lfloor q\rfloor=N-1\).

For the shift \(\alpha-e_{vx}+e_{vw}\), the deficit gains/losses are \(d_w+1,d_x-1\); the r changes are +1 on the two edges from w to the remaining two vertices, and −1 on the two edges from x to those same vertices. For \(\alpha-e_{vx}+e_{wx}\), replace the loser x by v, with the remaining two vertices still those outside \(\{v,w,x\}\). In both shifts \(r_{vw}\) is fixed. Thus no undesired edge reaches q: only w-incident edges increase, and the potentially dangerous one was held fixed. At most two edges become zero. For each child all r are nonnegative, weighted degrees remain even, and all deficits are positive because at any unresolved parent every deficit is at least two and the loser drops by only one.

For completeness, each child α is still strictly admissible. The relation \(2\alpha_{ij}\) = the r-weight across the cut separating \(\{i,j\}\) from its complementary triple gives \(0<\alpha_{ij}<q\): the cut has six edges, its complement four, and at most two edges have weight zero. Each triangle has α sum \(N-r_\mathrm{opposite}>q\), and each K4 has α sum \(2N-d_\mathrm{omitted}>3N/2\), since some r weight is disjoint from any vertex (six such edges, at most two zero). These induced clique cuts and single-edge upper bounds imply all proper strict cuts: for connected components on three or four vertices, complete to the clique then remove edges, preserving strictness because each removed edge decreases cycle rank by one while its α is less than q; forest components have positive weights when nonempty. A connected spanning proper subset follows by taking the missing edges, each of weight less than q, from total weight \(3N\). Disconnected subsets add their component inequalities.

The center coefficient is odd, hence never zero: \(C_{vw}=-N+2d_v+2\alpha_{vw}\). Solve for the center. All children have \(d_w\) larger by exactly one. A child with a zero r edge is already a positive-deficit gap-zero direct anchor. Otherwise repeat, still with w fixed and v chosen afresh. Every strict child has \(d_w \le \lfloor q\rfloor\), and therefore the recurrence is a finite directed acyclic expression, of depth at most \(\lfloor q\rfloor-d_w\), in gap-zero anchors. Rational linear combinations preserve the arithmetic channel bound. No sort or canonicalization is needed in the proof; when caching, retain the choice of distinguished w or normalize it as part of the label.

## Consequence

The nonpositive and nonnegative-gap analytic charts proved in K5_Q21_UNIFORM_TWO_CHANNEL_SPAN.md use only odd N, strict cuts and the shown Γ parities, not the specific value 21. At most two nonpositive deficits follows from each \(d<q\) and sum N, for every odd N. Their common hard-regulator terminal argument and \(\pi^5\) normalization are likewise independent of odd N. Applying the directed recurrence above instead of importing a finite q=21/2 exception table proves
\[
    I_{N/2}(\alpha)\in\mathbb Q\pi^5+\mathbb Q\pi^7
\]
for every strict K5 scalar with balanced integer exponents and odd N. Sharpness for the union is already shown by the two archived q=21/2 rows; rank exactly two at each individual odd N is not asserted here. This does not cover numerator-decorated arbitrary tensor amplitudes, finite-cutoff amplitudes, mixed noninteger edge exponents, or arbitrary graphs.

## Bounded independent sanity checks

At N=23, edge order (01,02,03,04,12,13,14,23,24,34), keep w=0. The dangerous-edge sample r=(11,2,2,1,1,1,1,2,1,1) visits seven distinct labeled nodes, six direct anchors, six generated branches and maximum depth one. An interior sample r=(3,2,4,1,3,1,3,2,3,1) visits 35 distinct labeled nodes, 29 direct anchors, 36 generated branches including repeats and maximum depth four. An independent integer driver generated children in α coordinates and reconstructed r from their deficits, checked all 1,022 proper cuts at each visited node, and verified the unit increase in d_w and the odd center at every row. These were symbolic control checks only, with no period integrations or q23 census.

[Independent exact strict-cut and anchoring replay](k5_all_odd_anchor_check.py): the dangerous-edge and interior symbolic N=23 checks reproduce all four census quantities above. There are no fitted or integrated coefficients in these sanity checks.
