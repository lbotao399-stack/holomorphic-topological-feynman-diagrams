# A pure leading weight-18 primitive from two complete actual graphs

Let \(H_6\) be the actual strict q6 ten-star graph with only the anchor-edge position power two and every leaf triple \((1,1,5)\) in order \(0,1,z\). Let \(H_5\) be the actual strict q5 maximally bare ten-star graph with no hub edges and every leaf triple \((1,1,4)\). Both have the same homogeneous weight cutoff by star count, but differ in position dimension and hub structure. Their convergence follows from the corresponding strict induced-cut theorem, checked separately for \(H_5\) in the replay. Both W21 and W19 are zero. Their W20 components are, respectively,
\[
 \frac{36765312500}{38505132923878569324519}B(10,1),
 \qquad -\frac{2000000000}{28405674184610153277}B(10,1).
\]
Each independent numerical reduction of the coefficient can also be obtained from the fixed-edge Legendre formula, including the zero-edge endpoint.

The *complete* W18 components are, respectively,
\[
\frac{23065203834819839793423747680074466821}
 {220061847105929873619592523208792381067776000}B(8,I_2),
\quad
-\frac{11978347625285537504973323}
 {793047487520255795835635628000}B(8,I_2).
\]
The grade-17 exact plane replays retain the full upper band; exact harmonic reduction cancels all ordinary cells in both W19 and W18. Thus the rational combination of complete graph periods
\[
 H_6+\frac{2135749239281}{157490919955200}H_5
\]
has a leading homogeneous component at W18 equal to
\[
 -\frac{388160911200672489634881108481195953752781958844467}
 {3880945151441142936364507867671879487434456288149990400000}\ B(8,I_2).
\]
Its coefficient is nonzero and no W20 constant needs to be evaluated for this cancellation. The exact nonzero \([D_3,D_{15}]\) commutator on \(B(8,I_2)\), proved in [period_weight18_B31_indecop.md](period_weight18_B31_indecop.md), certifies that this is a pure leading primitive homogeneous actual component. Numerical quotient interpretation uses the externally verified numerical Hoffman theorem. The statement is not an equality of the complete graph combination with the leading period, and no ungraded independence is claimed.

Separate plane replays are [period_q6_ten_star_fixed_anchor_plane_replay.py](period_q6_ten_star_fixed_anchor_plane_replay.py) and [period_q5_bare_ten_star_top_four_replay.py](period_q5_bare_ten_star_top_four_replay.py). [period_q6_q5_weight18_isolation_harmonic_replay.py](period_q6_q5_weight18_isolation_harmonic_replay.py) checks ordinary cancellations, exact ratio and leading coefficient in rational arithmetic independently. The filtered output also prints an incomplete lower \(B(8,1)\) coefficient; it is below the audited band and not used.

Both exact centered-plane upper bands and the independent rational harmonic cancellation were cold-replayed. The full lower-weight components of either graph are not asserted here.
