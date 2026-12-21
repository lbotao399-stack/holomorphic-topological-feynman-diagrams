# Strict position-space edge deletion for a mixed K5 scalar

Take \(q=5/2\), doubled Schwinger exponents \(2244343341\) in lexicographic order on old labels 0 through 4, an all-positive-deficit four-cycle mixed class. The normalized position period is denoted by \(J\); the complete graph gets old infinity label 5. Send old hub \(c=0\) to infinity. On finite labels 1 through 5 write \(J[B]\) for the normalized scalar with ten doubled position exponents \(B\) in order \(12,13,14,15,23,24,25,34,35,45\). In this gauge the original period is \(J[2122212422]\). The original Schwinger scalar satisfies \(I_{5/2}=(\pi^{5/2}/3)J[2122212422]\), using the Gamma factors of the original old finite graph, not those assigned to the new gauge.

Fix \(w=5\) as one normalized finite terminal, with any second fixed finite terminal distinct from \(v=1\). In the position integral, multiply the divergence identity for \(y_v-y_w\) by two. With \(b=2\beta\), its center coefficient is \(2N-2b_{vw}-\sum_{x\notin\{c,v,w\}}b_{vx}=1\). Each x contributes one shifted term with position coefficient \(-b_{vx}\), raising \(b_{vx}\) by two and lowering \(b_{vw}\) by two, and one with coefficient \(+b_{vx}\), raising \(b_{vx}\) by two and lowering \(b_{wx}\) by two. The direct identity is
\[
\begin{aligned}
 J[2122212422]={}&
 2J[4120212422]-2J[4122210422]+J[2320212422]-J[2322212402]\\
 &+2J[2140212422]-2J[2142212420].
\end{aligned}
\]
Each right-hand graph is a scalar K5−e: exactly one finite edge exponent is zero and the other nine are strictly positive. The first two graphs are conformally equal, so their contributions cancel. The permutation (1 2)(3 4) of the completed six vertices realizes this equality, leaving spectator 0 and old infinity 5 fixed; the positional normalization is independent of the choice of two finite fixed points. After cancellation there are four K5−e masters left. This is an exact reduction in a larger convergent position family, not a claim that those masters have been evaluated.

## Absolute convergence and compatible integration by parts

For each shifted finite graph, complete at \(c\) by weights \(b_{ci}=10-\sum_{j\ne i,c}b_{ij}\). All vertex totals are ten and the completed weights may have either sign at the spectator edge. For every set \(S\) of two, three or four vertices, the doubled strict cluster inequality is
\[
     \sum_{\{i,j\}\subset S}b_{ij}<5(|S|-1).
\]
The minimum margin for each of the six graphs is exactly one, by direct enumeration of the \(\binom62+\binom63+\binom64=50\) vertex subsets. The inequalities imply absolute convergence of each ordinary position integral: decompose configurations into the finite cluster-tree sectors of the three integrated labels relative to the two fixed anchors and infinity; distances in a cluster first joined at scale \(\rho\) are comparable to that scale. The relative volume of a cluster of \(|S|\) points scales as \(\rho^{5(|S|-1)}\), and internal factors contribute \(\rho^{-\sum_S b}\), giving a convergent geometric series for every scale ratio. Only subsets with at most one fixed anchor can collide; subsets containing the infinity anchor may equivalently be treated after inversion using the completed weights. All such scales therefore have the checked positive margin, including nested collisions. No positivity of spectator weights is needed for the power-counting check.

Each term in the pointwise divergence has an absolutely integrable majorant, which is the corresponding nonnegative scalar shifted density. For almost every choice of other coordinates and polar direction from w, no third site lies on the radial ray. Fubini then gives an absolutely integrable radial derivative of \(r^5\) times the density; both boundary limits vanish because the original radial scalar density is integrable with measure \(r^4dr\). Thus the sum integrates to zero without any contact remainder.

This move cannot be constructed by multiplying by a vanishing Gamma-converted coefficient: at the deleted edge \(\beta'=0\), the normalized position integral is finite and generally nonzero, even though its strict original Schwinger representation at the boundary is unavailable. The statement preserves positive absolute integrability, while the final linear combination necessarily has signed coefficients.

A separate rational implementation rechecked the stated shifted cut margins or cell sums, respectively.
