# Sharp large-star asymptotic of the exact bare diagonal graph sums

Write \(D_*=D(e^{i\pi/3})\), where \(D\) is the real Bloch–Wigner dilogarithm and \(F=4iD\). In the normalization \(B(N,1)=-\frac12\int_{\mathbf C}F^N/(z-\bar z)^2\,d^2z/\pi\), for even \(N\to\infty\),
\[
 |B(N,1)|\sim \frac{4D_*}{3\sqrt3}\frac{(4D_*)^N}{N}.
\]
This applies to the exact positive undeformed graph sum in [the degree-lift theorem](period_positive_degree_lift_bare_master_realizations.md), not to an individual term at each \(N\). More precisely, \((N-2)!\mathscr G_{N/2,N}/2=|B(N,1)|\). No assumption about zeta arithmetic enters.

## Proof
Conjugation reduces the normalized modulus to
\[
 |B(N,1)|=\frac1{4\pi}\int_{\operatorname{Im}z>0}(4D(z))^N\frac{dx\,dy}{y^2}.
\]
Use the triangle angles \(\alpha=\arg z, \beta=-\arg(1-z), \gamma=\pi-\alpha-\beta\). The map \(z=(\sin\beta/\sin\gamma)e^{i\alpha}\) is a smooth bijection onto the upper half-plane; differentiation at fixed \(\alpha\) gives
\[
 \frac{dx\,dy}{y^2}=\frac{d\alpha\,d\beta}{\sin\alpha\sin\beta\sin\gamma}.
\]
With \(\Lambda(t)=-\int_0^t\log(2\sin u)du\), the Bloch–Wigner triangle formula ([Garoufalidis–Zagier, p. 4](https://people.mpim-bonn.mpg.de/zagier/files/preprints/HyperbolicAndNeumann.pdf#page=4)) is \(D=\Lambda(\alpha)+\Lambda(\beta)+\Lambda(\gamma)\). It vanishes on the closed triangle boundary by \(\Lambda(\pi-t)=-\Lambda(t)\). At a stationary point all three sines agree. Equal or supplementary angles are then the only possibilities; supplementary positive pairs would leave the third angle zero. Thus the unique stationary point is the equal-angle point. There \(D_*>0\) (for example the dilogarithm sine series at \(\pi/3\), grouping terms by multiples of six), so this is the unique global maximum. In fact \(D>0\) in the interior, either by the ideal tetrahedron volume interpretation or because a negative or interior zero minimum would yield a different stationary point.

Here is a direct integrability estimate to justify localization despite the singular volume. By symmetry partition into \(t=\alpha\le\beta=u\le\gamma\). For small \(t\), since \(u\ge t\), \(t+u\le(\pi+t)/2\), the derivative representation \(D=\Lambda(t)+\Lambda(u)-\Lambda(u+t)\) gives \(|D|\le C t(1+|\log t|)\). The density is \(\le C/[tu(t+u)]\). Integrating over \(u\ge t\) bounds the denominator's \(u\)-integral by \(C/t^2\). Thus \(D^2\) is integrable against the density. Outside a fixed neighborhood of the maximizer, compactness of the closed triangle gives \(D\le(1-\epsilon)D_*\); hence the integral outside is exponentially small after factoring out this finite weighted \(D^2\) integral.

At the equal-angle point the density is \(8/(3\sqrt3)\) and
\[
 -\operatorname{Hess}_{(\alpha,\beta)} \log D
 =\frac1{D_*\sqrt3}\begin{pmatrix}2&1\\1&2\end{pmatrix},
 \qquad \det= D_*^{-2}.
\]
This follows directly from \(\Lambda''(t)=-\cot t\). The Taylor expansion in a fixed small neighborhood, followed by Gaussian rescaling by \(\sqrt N\), gives a two-dimensional integral factor \(2\pi D_*/N\); local dominated convergence uses the negative definite Hessian. Multiplication by the smooth density at the saddle and \(1/(4\pi)\) gives the stated constant.

## First correction
The same calculation gives the relative \(1/N\) term, \(32\sqrt3 D_*/27-1\). To see this put \(u=(\alpha-\pi/3,\beta-\pi/3,\gamma-\pi/3)\) and \(p_j=\sum_i u_i^j\). Let \(\tau=\sqrt3D_*\). The expansions are
\[
 \log(D/D_*)=-p_2/(2\tau)+2p_3/(9D_*)-p_4/(9\sqrt3D_*)-p_2^2/(24D_*^2)+O(|u|^5),
 \quad
 \log(\rho/\rho_*)=2p_2/3+O(|u|^3).
\]
The triangular coordinates differ from Euclidean coordinates intrinsic to \(\sum u_i=0\) by a constant Jacobian, already included in the leading prefactor. In the intrinsic Gaussian of covariance \(\tau(I-\mathbf1\mathbf1^\top/3)\), Wick gives \(E p_2=2\tau, E p_2^2=8\tau^2, E p_4=4\tau^2,E p_3^2=4\tau^3\). Thus the coefficient is
\[
 \frac{4\tau}{3}-\frac{4\tau^2}{9\sqrt3D_*}-\frac{8\tau^2}{24D_*^2}
 +\frac{8\tau^3}{81D_*^2}=\frac{32\tau}{27}-1.
\]
On the symmetric neighborhood restrict first to \(|u|\le N^{-2/5}\); the dropped tails are exponentially small, and scaling \(u\mapsto u/\sqrt N\) permits termwise Gaussian integration. Odd Taylor terms integrate to zero, and the smooth analytic expansions through sixth order with Gaussian polynomial bounds give \(O(N^{-2})\) after this relative term. The [numerical check](period_bare_diagonal_large_star_asymptotic_numeric.py) gives \(N=400\) an estimated relative coefficient \(1.0857\), against \(32\tau/27-1\approx1.0834731\).
