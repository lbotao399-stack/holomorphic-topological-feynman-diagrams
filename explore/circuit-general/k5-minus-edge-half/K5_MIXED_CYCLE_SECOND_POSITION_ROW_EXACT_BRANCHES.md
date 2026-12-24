# Second convergent row and three fully evaluated descendant branches

Use the same normalized dimension-five position scalar \(J\) and edge order \(12,13,14,15,23,24,25,34,35,45\) with spectator 0 as in K5_MIXED_CYCLE_STRICT_POSITION_EDGE_DELETION.md. All listed entries are doubled position powers. For its unresolved master \(J[2322212402]\), use the doubled divergence at \(v=2,w=3\). The center coefficient is \(+1\), and the six original shifted completed graphs all have strict cluster margin one (over every two-, three- or four-vertex subset). The result is
\[
\begin{split}
 J[2322212402]={}&2J[4322012402]+J[2322032402]+2J[2322014402]\\
 &-2J[4122212402]-J[2322232202]-2J[(2,3,2,2,2,1,4,4,-2,2)].
\end{split}
\]
The negative power in the final entry is an ordinary squared-distance numerator, so the pointwise density is still nonnegative and integrable; this label was not Gamma-converted. The other five finite graphs have nonnegative exponents throughout. The same absolutely integrable radial divergence argument applies.

## Exact branches

For the first three terms the 35 edge vanishes, so integrate vertices 3 and 5 independently, with terminals \(1,2,4\). Vertex 3 has powers \(3/2,0,2\). The normalized Riesz convolution of the two positive powers on terminals 1 and 4 is \(4/(\sqrt\pi\,d_{14}^2)\), using the standard convergent two-point Gaussian/Feynman-parameter integral. Vertex 5 has powers \(1,1,1\) in the first two labels and \(1,2,1\) in the third. The normalized three-point integrals are respectively \(\pi^{3/2}/P\) and \(\pi^{3/2}/(P d_{12}d_{24})\), immediately from the convergent half-odd Bessel formulas. After adding terminal edge powers, the three ordinary inverse-distance exponent sets are \((4,4,1),(2,4,3),(3,4,2)\), each with perimeter denominator \(P\). The final dimensional polar measure contributes \(8/\sqrt\pi\) in the triangle shape, so each net prefactor is \(32\sqrt\pi\).

The second and third shape moments are the same audited integral \(J_A=-1/8+3\zeta(2)/16\) from K5_ALL_ODD_POLES_SHARP_MINIMAL_WITNESSES.md. The first shape integral has powers \(u^{-3}v^{-3}w^0\), times \((1-u)(1-v)(1-w)\). Expand the polynomial as \(-1+2u+2v-u^2-v^2-3uv+u^2v+uv^2\), putting \(w=2-u-v\). With the common hard scalar regulator used in prior work, the two-side monomial constants for \((a,b)=(-3,-3),(-2,-3),(-1,-3),(-2,-2),(-1,-2)\) are respectively \(-3/4,0,-1/4,1,1\). For example, each follows by taking independent constant terms of the square-minus-beta expression; no ζ(2) terms arise because \(\Gamma(a+b+3+z+t)^{-1}\) vanishes at the unshifted integer. Combining with coefficients \((-1,4,-2,-3,2)\) gives exactly \(1/4\), matching direct two-dimensional quadrature convergence (not used to establish equality). Thus the first three descendants are, respectively, \(8\sqrt\pi,\sqrt\pi(\pi^2-4),\sqrt\pi(\pi^2-4)\).

The term \(J[2322212402]\) therefore contributes an explicit \(\sqrt\pi(4+3\pi^2)\) plus three signed open masters. This is a second compatible exact transformation for the original four-term expression, with an evaluated piece; it does not close that full expression and does not by itself reduce the number of open masters. No claim is made about the arithmetic of the unevaluated terms or a surviving elliptic channel.

A separate rational implementation rechecked the stated shifted cut margins or cell sums, respectively.
