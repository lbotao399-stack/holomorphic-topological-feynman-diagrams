# A pure actual weight-15 graph combination

Fix \(q=5\) and \(N=8\) independent leaves. Let \(G_0\) and \(G_z\) be the strict position graphs with only the anchor edge \(01\) of position power two, with all leaf triples respectively \((4,1,1)\) and \((1,1,4)\) in the order \(0,1,z\). The weight-two edge touches the heavy hub of \(G_0\) but not that of \(G_z\). Total position power is \(N(q+1)+2=50=q(N+2)\), and the induced cut loads with one, two, and three hubs are bounded by \(4j\), \(5j+2\), and \(6j+2\) for \(j\) included leaves. Each is strictly below \(5(v-1)\) for the relevant proper subsets of \(v\ge2\) sites; the replay assays all of them. Let \(G_7\) be the earlier actual strict q5 seven-star graph with all three unit hub edges and moving-heavy triples \((1,1,4)\), whose top W15 is \(M_7[1]/60480\).

The complete top three components are:
\[
\begin{array}{c|c|c|l}
 &W17&W16&W15\\\hline
G_z &0&-\dfrac{80000}{22250846541339}B(8,1)&0\\[3pt]
G_0 &0&-\dfrac{1}{26000}B(8,1)&
\dfrac{1564451}{1572105600}A_6[I_2]
-\dfrac{223493}{2358158400}M_7[1].
\end{array}
\]
Consequently
\[
G_0-\frac{1711603580103}{160000000}G_z+\frac{1564451}{272935}G_7
=\frac{1564451}{1572105600}A_6[I_2]+(\text{strictly lower homogeneous weights}).
\]
The cancellation is between complete graph values with explicit rational coefficients; the displayed scalar is only the leading homogeneous component of their combination, not the entire combination. The W16 diagonal coefficient of the moving-heavy graph also follows independently from the all-even fixed-anchor Legendre formula. The W15 coefficient is checked by exact harmonic reduction of three pinned ordinary cells from each graph.

The [offline coaction replay](period_weight15_two_ray_offline_coaction.py) verifies that the leading ordinary master adds a direction modulo lower products, the single ζ(15), and the actual \(G_7\) leading direction. In the column order \(M_7[1],A_6[I_2]\), its first two commutator rows have nonzero determinant 717970912 modulo 2147483647. The assertion is about the homogeneous motivic quotient; no assumption or conclusion of algebraic or numerical independence of the ungraded graph values is needed.

Run period_q5_fixed_anchor_weight15_isolation_plane_replay.py with either 'anchor' or 'moving'. It retains transcendental grade at least 14, sufficient for the full W15–W17 band. period_q5_fixed_anchor_weight15_isolation_harmonic_replay.py independently reduces the raw cells and verifies both cancellation ratios.