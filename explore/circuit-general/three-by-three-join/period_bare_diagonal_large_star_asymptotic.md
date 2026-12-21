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


## Strict moment inequalities across star counts

Set \(R=(4D_*)^2\), \(x=(D/D_*)^2\), and \(a_q=|B(2q,1)|\). The finite positive measure \(\nu\) is the pushforward under \(x\) of \(x^2\,dx_{\rm Re}\,dy/(4\pi y^2)\) on the upper half-plane; the variable \(x_{\rm Re}\) is the real part of \(z\), distinct from the normalized squared dilogarithm \(x\). Its support is all of \([0,1]\) by continuity, connectedness, and the positive smooth planar density away from the boundary. Thus \(b_n=a_{n+2}/R^{n+2}=\int x^n\,d\nu\) and for every \(j,n\ge0\), \((-1)^j\Delta^j b_n=\int x^n(1-x)^j\,d\nu>0\). The unnormalized adjacent quotient \(a_{q+1}/a_q\) strictly increases to \(R\): strict Cauchy–Schwarz proves increase, and the asymptotic proves the limit. Every Hankel minor with strictly increasing nonnegative row and column indices is positive by the determinant integration identity and strict positivity of generalized Vandermonde determinants on ordered distinct positive \(x\)'s. The latter sign follows from the monomials with increasing integer exponent forming a Chebyshev system on \((0,1)\) (Descartes' rule of signs gives nonvanishing, and coalescing nodes gives a positive Wronskian sign). These strict constraints are also exact tests on the factorial-rescaled graph-sum sequence. They neither assert arithmetic independence nor constrain arbitrary combinations with signs.


## The two ordinary pure graph-sum families

The same Laplace proof applies to the degree-lift families with two or three unit hub edges. Write \(f_q=(2q-2)!\), and suppress the hub configuration in \(\mathscr G_{q,N}\). As \(N\to\infty\) along the corresponding parity,
\[
 f_q\mathscr G_{q,N}=\frac{(4D_*)^N}{N}
 \begin{cases}
 8D_*/(3\sqrt3)\,[1+(32\tau/27-1)/N+O(N^{-2})],&N=2q,\ \text{no hub edges},\\
 8D_*/\sqrt3\,[1+(20\tau/27-1)/N+O(N^{-2})],&N=2q-2,\ \text{two unit hub edges},\\
 8D_*\,[1+(-4\tau/27-1)/N+O(N^{-2})],&N=2q-3,\ \text{three unit hub edges}.
 \end{cases}
\]
Indeed in the same upper-half-plane convention the angularly projected kernels for \(f_q\mathscr G\) are respectively \(1/(2y^2)\), \(2/A\), and \(4y/(AB)\) against \((4D)^N dx\,dy/\pi\), where \(A=|z|^2,B=|1-z|^2\). This follows directly from the final factors \(s^{-2},A^{-1},s/(AB)\) in the degree-lift proof, with reflection doubling every positive upper-half-plane integral. In triangular coordinates their densities relative to the bare hyperbolic density before scalar prefactors are \(1,\sin^2\alpha,\sin\alpha\sin\beta\sin\gamma\). In particular the third family is an integral with exactly *uniform* density on the angle simplex. Integrability and exponential localization follow from the bare bound because these multipliers are bounded.

For the second family's correction the extra amplitude factor normalized at the saddle is \(1+(2/\sqrt3)u_1-(2/3)u_1^2+O(|u_1|^3)\). Its quadratic Wick expectation contributes \(-4\tau/9\); its linear term paired with the cubic exponent contributes zero since \(E[u_i p_3]\) is independent of \(i\) and \(\sum_i u_i=0\). For the third family the density is constant, removing the bare contribution \(4\tau/3\). Evaluating the smooth multiplier and the Gaussian factor at the saddle gives the three prefactors displayed above.


For any real \(N>1\), define \(H_N,A_N^{+},M_N^{+}\) by the three displayed **positive upper-plane kernels**, including the factors \(1/2,2,4\), irrespective of whether that \(N\) is in the corresponding graph family. Then the universal strict inequalities
\[
 0<A_N^{+}<3H_N,\qquad 0<M_N^{+}<3\sqrt3\,H_N
\]
hold, and both upper constants are sharp as \(N\to\infty\). For the first, angular symmetry averages the multiplier \(4\sin^2\alpha\) to \(4(\sin^2\alpha+\sin^2\beta+\sin^2\gamma)/3\); this is at most 3. Indeed the sum of squared sines equals \(2+2\cos\alpha\cos\beta\cos\gamma\), and on acute triangles strict concavity of \(\log\cos\) bounds the latter product by \(1/8\), while obtuse and right triangles give nonpositive product. For the second, the relative multiplier \(8\sin\alpha\sin\beta\sin\gamma\) is bounded by \(3\sqrt3\) by strict concavity of \(\log\sin\). Equality could occur only at the equilateral point, a set of zero measure. The two-unit inequality compares genuine graph sums for every even \(N\ge4\), after multiplying by their different factorials. For the three-unit and no-edge families the physical graph counts have opposite parities; their same-\(N\) inequality is stated solely for the positive analytic continuation of the moments.

## The fourth pure family: one fixed unit edge

The pure one-fixed-edge family (\(N=2q-1\)) uses the exact [radial Stokes reduction](period_one_fixed_edge_single_valued.md). Its positive upper-half-plane density for \(f_q\mathscr G_{q,N}\) is \(1/y\) rather than \(1/(2y^2)\), in the same measure. Its ratio to the bare integrand is \(2y=2\sin\alpha\sin\beta/\sin\gamma\), with saddle value \(\sqrt3\). The dominant asymptotic is
\[
 f_q\mathscr G_{q,N}=\frac{8D_*}{3}\frac{(4D_*)^N}{N}
 \left[1+\frac{32\tau/27-1}{N}+O(N^{-2})\right].
\]
The normalized extra multiplier has a linear part \(-2u_\gamma/\sqrt3\) and quadratic part \(-2p_2/3+2u_\gamma^2\). The quadratic Gaussian expectation is zero, and the linear-cubic contraction vanishes by permutation symmetry, leaving the bare first relative correction. Away from the saddle the positive multiplier itself need not be bounded: exponential localization follows instead by extracting one finite \(D^3/y\) integral. Its finiteness follows from \(D=O(y(1+|\log r|))\) near the finite punctures and \(D=O(y(1+\log|z|)/|z|^2)\) at infinity, and by smoothness across the other real points. This result concerns exact weighted sums, not individual allocations.
