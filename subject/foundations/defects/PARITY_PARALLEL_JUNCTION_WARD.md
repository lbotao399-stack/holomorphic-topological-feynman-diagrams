# A parity-labelled Fourier kernel for coupled parallel-junction graphs

This extends the two-loop [Neumann](NEUMANN_TWO_LOOP_FOURIER_WARD.md) and [Dirichlet](DIRICHLET_TWO_LOOP_FOURIER_WARD.md) Ward notes to a simple, genuinely coupled graph of every cycle rank \(m\ge2\), in particular to a new exact rank-three example. There is one holomorphic direction and one real half-line direction. All statements concern the normalized Schwinger chain with zero fixed-vertex differentials, not a boundary counterterm.

Let a root and a free junction be joined by one central edge and by \(m\) paths of length two, each with its own interior vertex. There are \(N=2m+1\) edges and \(m+1\) integrated vertices in each direction; the real and holomorphic relative ranks are both m. In particular the total degree is \(2m=N-1\). Removing the root leaves the integrated vertices connected through the junction, so this is not a product of graphs joined only at the anchor. Use edge order (central, first and second edges of path 1, ..., first and second edges of path m), and integrated vertex order (junction, interior 1, ..., interior m), with holomorphic direction before real. Orient all long paths forward from root to junction, and the central edge backward. The fixed root has holomorphic position zero and real height \(A>0\). Give the holomorphic integrated sources the divergence list \((\lambda_0,\lambda_1,\ldots,\lambda_m)\), with no antiholomorphic source and no current word. Put real Fourier momentum p only at the junction.

Let \(\theta=+1\) for uniform Neumann, \(\theta=-1\) for uniform Dirichlet, and let \(c_{\theta,m}(p,u)\) be the parity-projected source:
\[
c_{+,m}=\cos(pu),\qquad
c_{-,m}=\begin{cases}\cos(pu)&m\ \mathrm{odd},\\i\sin(pu)&m\ \mathrm{even}.\end{cases}
\]
The indegree at the junction is m and its outdegree is one; every other free vertex has indegree and outdegree one. This gives the stated parity and permits unsourced interior vertices.

For \(d_\pm=A\mp u\), define
\[
B_\theta(s,u)=\frac{d_+}{\sqrt{d_+^2+s}}+
\theta\frac{d_-}{\sqrt{d_-^2+s}},\qquad
C_\theta(s,u)=\frac12\left[\frac{d_+}{(d_+^2+s)^{3/2}}-
\theta\frac{d_-}{(d_-^2+s)^{3/2}}\right],
\qquad
k_{\theta,m}(A;u)=\int_0^\infty B_\theta(s,u)^m C_\theta(s,u)\,ds .
\]
At fixed \(A,p\ne0\) the complete UV-then-IR lower-chain value is
\[
\boxed{\quad
\mathcal K_{\theta,m}
=(-1)^{m(m+1)/2}\frac{\pi^{m/2}}4
\left(\prod_{i=1}^m\lambda_i\right)
\int_\mathbb R \partial_u c_{\theta,m}(p,u)\, k_{\theta,m}(A;u)\,du .
\quad}
\]
The Dirichlet integral is interpreted as a conditional improper integral; the Neumann scalar kernel is integrable for \(m\ge2\). These cutoff limits also hold along simultaneous removal at fixed nonzero A,p. The \(m=2\) formulas agree with both previous Ward kernels, and the same scalar finite parts. In particular this family does not predict uniformity as p→0.

## Folding and Ward signs

Switch at all \(m+1\) integrated real vertices to make the signs of the central edge and the first edge of every long path all direct. Every orbit has \(2^{m+1}\) signed images. The transformation of the scalar coefficient is even for Neumann; for Dirichlet the product of switches contributes only the junction sign to power \(m+1\), which is canceled by the projected source. Thus the folding factor is canceled by the orbit size and the representative long-path signs \(\sigma_i\) have weights \(1\) or \(\prod_i\sigma_i\) for Neumann or Dirichlet, respectively. For calculation orient the central edge forward as well: it is direct in each representative, so the reversal gives one minus in each direction and no total sign.

Put \(b=t_{\mathrm{central}}\), \(X_i\) the total time on path i, and \(r_i=t_{\mathrm{first},i}/X_i\). In the holomorphic sector use \(C_i=e_{\mathrm{first},i}+e_{\mathrm{second},i}-e_{\mathrm{central}}\). Its Gram matrix is \(M=\operatorname{diag}(X_i)+b\mathbf1\mathbf1^T\). The fixed current solution can be supported on the central and first edges, giving \(M\ell=(\lambda_i X_i r_i-\lambda_0b)_i\). Consequently the coefficient filling all m split slots in \(d\ell_1\wedge\cdots\wedge d\ell_m\) is
\[
\left(\prod_i\lambda_i\right)\frac{\prod_i X_i}{\det M}
=\left(\prod_i\lambda_i\right)\frac{g_b}{g_b+\sum_i g_i},\qquad
g_b=1/b,\quad g_i=1/X_i .
\]
The holomorphic complementary incidence sign is \((-1)^{m(m-1)/2+m+1}\): put the central and first rows above the second rows and use the integrated incidence minor \(-I_{m+1}\). Reordering the original edge-major product by directions and then collecting integrated differential blocks contributes \((-1)^m\).

For the real spatial derivative use the closed surrogate \(P_T(d)=e^{-d^2/T}\,d(d/\sqrt T)\). This has one half the real dt coefficient of the repository heat form; after pushforward and zero fixed differentials exactly m such slots remain, giving the conversion factor \(2^m\). For each unsourced long path the real convolution gives \(-\sqrt\pi P_{X_i}(A-\sigma_i u)\) with the interior spatial differential extracted first. The resulting integrated real representative in the chosen spatial order is
\[
\frac{2^m(-1)^{m(m+1)/2}}{\sqrt\pi}
\int_\mathbb R c_{\theta,m}(p,u)\,
\iota_{\partial_u}\alpha\,du,\qquad
\alpha=P_b(A-u)\wedge\bigwedge_{i=1}^m P_{X_i}(A-\sigma_i u).
\]
The sign follows by moving each interior differential ahead of the central factor and preceding path factors and then moving the junction differential to the beginning; the latter m swaps cancel the m branch convolution signs. Write \(\alpha=du\wedge\beta+\gamma\); closedness gives \(d_t\beta=\partial_u\gamma\). Move the u derivative onto \(c_{\theta,m}\) by integration by parts. In base order \((b,X_1,\ldots,X_m)\), \(\gamma\) contributes \((-1)^{m+1}2^{-m-1}F_b(A-u)\prod_i F_{X_i}(A-\sigma_i u)\), with \(F_T(d)=dT^{-3/2}e^{-d^2/T}\). The nominal base-first time chart \((b,X_1,\ldots,X_m,r_1,\ldots,r_m)\) has Schwinger orientation \((-1)^{m(m+1)/2}\), because each path pair contributes \(-X_i\) and the branch-slot regrouping contributes \((-1)^{m(m-1)/2}\). Combine these signs with the holomorphic/combinatorial signs above and the negative of the bulk in the inward-lower Stokes formula. The final bulk-to-chain sign is \((-1)^{m(m+1)/2}\).

The unsigned branch sum replaces each \(F_{X_i}\) by the sum of its two images; the Dirichlet sum replaces it by their difference. The parity of \(\partial_u c_{\theta,m}\) times this product selects the central odd part for Neumann and the central even part for Dirichlet. Invert all times and represent \(g_b/(g_b+\sum g_i)\) by its one-variable Laplace integral. Each branch yields \(\sqrt\pi B_\theta\), and the central factor yields \(\Gamma(3/2)C_\theta\). Together with \(1/(2\sqrt\pi)\) from the real derivative this gives the boxed coefficient. This computation is first at fixed u; the conditional Dirichlet exchange uses the bounds below, not absolute rearrangement of the joint u/time integral.

## Verifiable cutoff and scalar bounds

On the bulk positive times every split width and the factor \(g_b/(g_b+\sum g_i)\) are ≤1. The time integral of \(|F_T(d)|\) over all positive T is ≤\(\sqrt\pi\). For \(|u|>2A\), the time-integrated absolute sum \(F_T(A-u)+F_T(A+u)\) is bounded by \(C A/|u|\), and its u derivative by \(C A/u^2\); the difference instead is bounded by C and its derivative by \(C/|u|\). These follow by the mean-value theorem with the time-integrable bounds for the first and second d derivatives of \(F_T\). Thus Neumann has absolutely integrable tails \(C_m(A/|u|)^m\). In Dirichlet use the central even sum so the time-integrated kernel and its u derivative are bounded by \(C_m A/|u|\) and \(C_m A/u^2\), uniformly in the cutoffs. Integration by parts on the sine or cosine tail gives a uniform tail error \(C_m A/(|p|M)\) beyond \(|u|=M>2A\). On compact u intervals the individual time integral bounds allow cutoff removal by domination. The estimates apply with the split widths from the box and also when the full widths are set to one.

To remove upper fluxes, scale the upper time to one. On a central upper face the holomorphic split coefficient is bounded by \(\prod|\lambda_i|\). On an upper face of branch j, \(X_j\ge1\), and \(r_j\) is prescribed by the fixed upper edge time. A surviving holomorphic coefficient fills the \(m-1\) other split slots and one base slot. Its absolute value is bounded by
\[
\frac{\prod_{i\ne j}|\lambda_i|X_i}{\det M}\,
\left|(\partial\, {\rm rhs}-\partial M\,\ell)_j\right|
\le C_m\left(\sum_i|\lambda_i|\right)^m .
\]
Indeed \(\det M\ge\prod_i X_i\), the indicated derivatives are bounded on the upper face, and holomorphic currents obey the finite unit-current decomposition bound. In the real contracted product exactly one base factor supplies du and gives \(T^{-1/2}e^{-d^2/T}\); every other factor supplies a time slot \(F_T(d)\). Their absolute time integrals are uniformly bounded over the unit box, while at least one total time is ≥1 and ≤2 and supplies a Gaussian tail in u, with only a polynomial factor. Thus each upper flux equals \(\int c_{\theta,m}(p\sqrt L,u)U_{A/\sqrt L,\varepsilon/L}(u)\,du\), with the unweighted integrands converging in \(L^1(du)\) as \(A/\sqrt L,\varepsilon/L\to0\). To justify this, for fixed \(u\ne0\) all distances stay bounded away from zero near the limit, so time-domain DCT applies, and the just-established Gaussian-in-u bound then supplies the outer domination. Riemann–Lebesgue removes the upper flux. This also handles the iterated limit (the same upper \(L^1\) controls hold when the lower cutoff has already been removed). No position-dependent estimates of a complex saddle are needed. For fixed finite L, the bulk comparison gives continuity at \(A=0\) (in Dirichlet reserve a finite-L Gaussian in the central even factor; its absolute u bound is \(O(A[1+\log_+(\sqrt L/A)])\)). All corresponding upper fluxes are continuous there by the same time/u argument. At \(A=0\) the projected image sum vanishes exactly: Neumann branch sums vanish, and Dirichlet spatial parity is opposite to the projected junction source for the effective real coefficient.

For the exact tails set \(a=A/u\) for \(u>2A\) and scale \(s=u^2 y\); Taylor expand at \(a=0\) with \(|a|\le1/2\). It gives
\[
k_{+,m}(A;u)=-2^m B\bigl(m+1,(m+1)/2\bigr)(A/u)^m+O((A/u)^{m+2}),
\qquad
k_{-,m}(A;u)=(-2)^m\frac{-4m}{(m+1)(m+3)}\,A/u+O((A/u)^3).
\]
For the first, \(B_+\) starts with \(2ay/(1+y)^{3/2}\) and \(u^2 C_+\) with \(-1/(1+y)^{3/2}\). For the second, \(B_-\) starts with \(-2/\sqrt{1+y}\) and \(u^2 C_-\) with \(a(y-2)/(1+y)^{5/2}\). The even/odd Taylor remainders have integrable y majorants. The scalar parities are odd for Neumann and \((-1)^m\) for Dirichlet. These formulas reproduce the \(m=2\) logarithms and their finite-part subtraction coefficients.

## Exact high-momentum nonvanishing criteria at every rank

Put \(v=|p|A\) and \(H_m=(-1)^{m(m+1)/2}2^m\pi^{m/2}(\prod_i\lambda_i)/(m+1)\). At positive \(u=A\), the jump of \(k_{\theta,m}\) is
\[
J_{\theta,m}=\frac{(-1+\theta)^{m+1}-(1+\theta)^{m+1}}{m+1}.
\]
Indeed set \(f=d_+/\sqrt{d_+^2+s}\), \(g=d_-/\sqrt{d_-^2+s}\); the radial integrand is \(-(f+\theta g)^m(f'-\theta g')\). As \(u\to A\) from either side, f transitions from \(\alpha=\mathrm{sgn}(A-u)\) to zero on the shrinking radial scale, where g→1. Its integrated term tends to \(((\alpha+\theta)^{m+1}-\theta^{m+1})/(m+1)\); the remaining term tends to \(-\theta^{m+1}/(m+1)\). The limits can be justified term by term by the binomial expansion. In the f' terms scale \(s=r^2 z\) with \(r=|A-u|/(A+u)\): up to constant signs the resulting scalar integrals are bounded monotone functions of r, with integrands \((1+z)^{-(a+3)/2}(1+r^2 z)^{-q}\), \(0\le a\le m,\ q\ge0\). The g' terms use the bounded monotone factor \((r/\sqrt{s+r^2})^a\) after scaling s by \((A+u)^2\). This also proves that the ordinary derivative of the scalar kernel away from its jumps is integrable, by bounded monotonicity of each term on either side of A and by parity. The boundary term at infinity vanishes by the tail estimates above. The jump at negative \(-A\) is the same for odd scalar parity and opposite for even scalar parity.

Use integration by parts in the improper sine or cosine transform and the Riemann–Lebesgue lemma for the ordinary derivative. The jump pair then gives the exact leading amplitudes
\[
\mathcal K_{+,m}=H_m\cos v+o(1),\qquad
\mathcal K_{-,m}=
\begin{cases}
-H_m\cos v+o(1),&m\ \mathrm{odd},\\
iH_m\sin(pA)+o(1),&m\ \mathrm{even}.
\end{cases}
\]
For a nonzero product of the internal holomorphic sources, choose v along the extrema of the displayed sinusoid to get a nonzero sequence at every rank. These jumps concern an auxiliary scalar Fourier kernel, not a real-space contact prescription.

## New exact rank-three example

It is genuinely a three-loop connected graph, K_{2,3} with the direct central edge added. Write \(v=|pA|\) and \(\lambda=\lambda_1\lambda_2\lambda_3\). Both projections are cosine, so the sign \((-1)^{m(m+1)/2}\) at m=3 is + and the derivative is \(-p\sin(pu)\). The Dirichlet unit-height scalar has odd tail \(4/u+O(u^{-3})\). Subtract this tail beyond a fixed positive u and use \(\int_0^\infty \sin(vu)\,du/u=\pi/2\) for v>0; the integrable remainder tends to zero in the sine transform. Thus
\[
\mathcal K_{-,3}=-\pi^{5/2}\lambda\,v+o(v).
\]
The Neumann scalar has odd tail \(-2/(5u^3)+O(u^{-5})\). Its first moment is finite, and subtracting the linear sine moment and then the leading tail gives the next term via \(\int_0^\infty(\sin q-q)\,dq/q^3=-\pi/4\). In fact the moment is
\[
M_1=\int_\mathbb R u k_{+,3}(1;u)du=\frac{16}{3}-\frac{3\pi^2}{8},
\qquad
\mathcal K_{+,3}=-\frac{\pi^{3/2}}4\lambda\left[M_1v^2+\frac{\pi}{5}v^3+o(v^3)\right].
\]
For the moment calculation put \(r=|1-u|/(1+u)\). The Neumann radial integral at positive u on the two sides of u=1 is respectively
\[
-\frac{7r^4-8r^3-12r^2\log r+8r-7}{2(1-r^2)^2},\qquad
\frac{r^4-8r^3+12r^2\log r+8r-1}{2(1-r^2)^2}.
\]
One derivation expands the cubic and integrates \(\int_0^\infty(s+r^2)^{-P}(s+1)^{-Q}ds\) with \(P+Q=3\); the substitution \(s=r^2 t/(1-t)\) reduces it to a two-term elementary integral. Transform the two u ranges to \(0<r<1\), using Jacobian-weighted u factors \(2(1-r)/(1+r)^3\) and \(2(1+r)/(1-r)^3\). Integration by parts of the combined log terms leaves the simple poles \(\tfrac34[\log r/(1+r)+\log r/(1-r)]\), with integral \(-3\pi^2/16\), and the rational endpoint difference \(8/3\). Doubling gives the stated positive moment. This nonanalytic \(|pA|^3\) term and the Dirichlet \(|pA|\) term are new rank-three source signatures, not extrapolated two-loop logarithms.

The companion checks exact dense Gaussian base-slot coefficients (all signs at ranks two and three), signs of the time chart and incidence minors, the rank-three moment reduction, and independent scalar numerical cusp trends. No multi-site real momentum result is implied: the unsourced branch convolution is essential.

## All-rank classification of the first small-momentum nonanalytic term

Let \(s_m=(-1)^{m(m+1)/2}\), \(\lambda=\prod_i\lambda_i\), \(v=|pA|\), and
\[
c_{+,m}=-2^m B(m+1,(m+1)/2),\qquad
c_{-,m}=(-2)^m\frac{-4m}{(m+1)(m+3)}.
\]
For Neumann the lower even powers arise from the finite odd moments
\(M_j=\int_\mathbb R x^{2j+1}k_{+,m}(1;x)\,dx\) for \(2j+1<m-1\), with coefficient
\(-s_m\pi^{m/2}\lambda\,(-1)^jM_j/[4(2j+1)!]\) multiplying \(v^{2j+2}\).
Their first nonanalytic successor is exactly
\[
\begin{cases}
\dfrac{\pi^{m/2}c_{+,m}}{2(m-1)!}\lambda\,v^m\log(1/v),&m\text{ even},\\[4pt]
\dfrac{\pi^{m/2+1}c_{+,m}}{4(m-1)!}\lambda\,v^m,&m\text{ odd}.
\end{cases}
\]
In the even case the remaining error is \(O(v^m)\), and in the odd case it is \(o(v^m)\). For even m, after subtracting the finite lower Taylor moments, the first unintegrable sine Taylor term has degree \(m-1\); its integral against the tail over \(1<x<1/v\) produces the stated logarithm. For odd \(m=2q+1\), subtract the lower sine polynomial and use
\[
\int_0^\infty \frac{\sin z-\sum_{j=0}^{q-1}(-1)^j z^{2j+1}/(2j+1)!}{z^{2q+1}}\,dz
=\frac{(-1)^q\pi}{2(2q)!}
\]
by repeated integration by parts. The \(O(x^{-m-2})\) scalar tail error is harmless at these orders by the same subtraction and dominated convergence. The factor from differentiating the projected source then gives the coefficients above.

For Dirichlet the first small-momentum term itself is nonanalytic:
\[
\begin{cases}
s_m i\,\dfrac{\pi^{m/2}c_{-,m}}2\,\lambda\,(pA)\log(1/v)+O(v),&m\text{ even},\\[4pt]
-s_m\,\dfrac{\pi^{m/2+1}c_{-,m}}4\,\lambda\,v+o(v),&m\text{ odd}.
\end{cases}
\]
Indeed the \(1/|x|\) scalar tail gives a two-sided cosine logarithm for even m and the odd \(1/x\) tail gives the two-sided sine integral \(\pi c_{-,m}\) for positive v when m is odd. These are different parity sectors of the same image-kernel formula. The [exact m=2 finite parts](TWO_LOOP_FOURIER_FINITE_PARTS.md) and m=3 first moment above provide controlled examples of the lower-order coefficients, not a general claim about their arithmetic.
