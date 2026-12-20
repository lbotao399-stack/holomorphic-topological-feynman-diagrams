# Convergent logarithmically decorated graph for the missing W17 direction

Use the bare q2 \(K_{3,4}\) graph, with the three hubs at \(0,1,z\) and four independent leaves of position powers \((1,1,1)\). Its positive position scalar is exactly \(B(4,1)\) in the plane convention of period_universal_branch_jump_ordinary_theorem.md: each normalized \(d^4x/\pi^2\) leaf integral is \(F/(z-\bar z)\), and the outer angular projection contributes exactly \(-\tfrac12(z-\bar z)^2\) against \(d^2z/\pi\).

For complex \(\alpha,\beta\) near zero, include moving hub factors \(A^{-\alpha} B^{-\beta}\) and a fixed edge \(01\) of exponent \(-\alpha-\beta\). This fixed-edge factor is numerically one at unit distance, but keeps the total projective scaling unchanged. Define \(\mathcal G(\alpha,\beta)\) as the position integral itself, with no auxiliary \(\Gamma\) multipliers attached to the three analytic deformation parameters. Its exact plane expression is
\[
 \mathcal G(\alpha,\beta)
 =-\frac12\int_{\mathbb C}
      \frac{F(z,\bar z)^4}{(z-\bar z)^2}A^{-\alpha}B^{-\beta}
      \frac{d^2z}{\pi}.
\]
Absolute local domination holds throughout a small polydisk. Away from \(0,1,\infty\), \(F=O(|z-\bar z|)\) at the diagonal. Close to zero, \(F/(z-\bar z)=O(1+|\log |z||)\), uniformly: when the angle is away from the real axis use the usual endpoint bound and \(|z-\bar z|\asymp |z|\), while near either real ray use the vertical derivative bound \(\partial_z F=X/(z-1)-Y/z=O(1+|\log |z||)\). The same applies near one. The integral is dominated there by \(|z|^{2-2\Re\alpha}\) or \(|z-1|^{2-2\Re\beta}\) times finite powers of logarithms in planar area measure. Inversion sends the infinite endpoint to zero, keeps \(d^2z/(z-\bar z)^2\) and \(F^4\) invariant, and replaces the power factor by \(A^{\alpha+\beta}B^{-\beta}\). For instance \(|\Re\alpha|,|\Re\beta|<1/2\) suffices. The same bounds hold after all the listed logarithmic derivatives, so differentiation under the integral is justified.

Therefore
\[
 -\,\partial_\alpha^8\partial_\beta\,
       \mathcal G(0,0)=B(4,X^8Y).
\]
This gives a single convergent position graph with explicit eight logarithm insertions on the \(0z\) separation and one on the \(1z\) separation. It is exactly the diagonal universal just proved to fill the missing W17 primitive direction. It is an analytically/log-decorated actual graph, not a claim of realization by an undeformed graph with only positive integer propagator powers. Use the prior W17 coaction and external Hoffman result for the homogeneous quotient interpretation.