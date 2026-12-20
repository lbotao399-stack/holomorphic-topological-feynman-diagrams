# Dirichlet instead of Neumann: a different two-loop Fourier Ward kernel

Use the K4-minus-edge graph, holomorphic source data, half-space anchor \(A>0\), orientation, and complete inward lower Schwinger chain of NEUMANN_TWO_LOOP_FOURIER_WARD.md. Change all real image conditions to Dirichlet. The source at the junction vertex 2 is now the repository-parity projection **\(i\sin(pu)\)**, not \(\cos(pu)\). Vertices 1 and 3 still have zero real momentum, and the integrated antiholomorphic source is zero. Here p denotes the coefficient in the exponential \(e^{ipu}\). Results refer only to this normalized Schwinger chain, not to a renormalization or contact prescription. In the same overall orientation as the Neumann note the full UV-then-IR result is
\[
\mathcal K^{\mathrm{Dir}}_{0,\infty}(A,p)
= i\frac{16\pi}{15}\lambda_1\lambda_3\,pA\log\!\frac1{|pA|}
+O\bigl(|\lambda_1\lambda_3|\,|pA|\bigr)
\quad\text{as } |pA|\downarrow0 .
\]
In particular this projected odd coefficient is nonzero for sufficiently small nonzero \(|pA|\) if \(\lambda_1\lambda_3\ne0\), and differs in parity and power from the Neumann quadratic logarithm.

## Fold and derivative

In the chosen orientation \((0\to1,2\to0,0\to3,1\to2,3\to2)\), the three integrated indegrees are \(1,2,1\). The repository's Dirichlet \(\chi=(-1)^{\mathrm{indegree}}\) therefore permits constant sources at vertices 1,3 and requires an odd source at vertex 2. This is the same momentum placement as before, not use of an unprojected cosine in a Dirichlet odd channel. The three image signs adjacent to the anchor can again be set to +1 by switching. In this gauge the two leftover signs are \(\sigma,\tau\), and the Dirichlet image weight is \(\sigma\tau\). The switch coefficient and the odd source at vertex 2 transform with the same sign, so the eight members of each orbit still give equal folded integrals. Reversing the central and fifth edges to use the old row formulas supplies \(\tau\), leaving representative weight \(\sigma\) on those formulas.

Use the closed-surrogate real heat form \(e^{-v^2}dv\), \(v=d/\sqrt T\), for the spatial/time derivative argument. With fixed differentials zero, the two real dt slots give an overall factor four relative to its normalized pushforward, as in the Neumann Ward derivation. In that derivation \(R_{\sigma,\tau,p}=-4\tau/\sqrt\pi\int e^{ipu}\iota_{\partial_u}\alpha\,du\) with \(\alpha=P_X(A-\sigma u)\wedge P_b(A-u)\wedge P_Y(A-\tau u)\), \(P_T(d)=e^{-d^2/T}d(d/\sqrt T)\), and derivative \(4\tau ip/\sqrt\pi\int e^{ipu}\gamma\,du\) for its pure time part \(\gamma\). The odd average replaces \(ip e^{ipu}\) by \(ip\cos(pu)\). The additional orbit weight \(\sigma\) multiplies this derivative by \(\sigma\tau\) relative to the unoriented three scalar time slots. Consequently in ordered \(dX\wedge dY\wedge db\) the Dirichlet Ward coefficient is
\[
\frac{ip}{2\sqrt\pi}\int_{\mathbf R}\cos(pu)\,
[F_X(A-u)-F_X(A+u)]\,F_b(A-u)\,[F_Y(A-u)-F_Y(A+u)]\,du,\qquad
F_T(d)=d\,T^{-3/2}e^{-d^2/T}.
\]
The holomorphic split factor plus time orientation gives \(+\lambda_1\lambda_3XY/D\) times this coefficient, \(D=XY+b(X+Y)\). Full inward lower chain = full outward upper chain minus the bulk Ward integral, by Stokes at finite cutoffs.

## Conditional convergence and scalar formula

In the bulk expression the two difference brackets are odd in u, so their product is even. Replace the central time factor by its even part \(\tfrac12[F_b(A-u)+F_b(A+u)]\). At finite L all is absolutely integrable. At L→∞, a **conditional** estimate is needed, rather than the absolute bulk argument used for Neumann.

For \(|u|>2A\), time-integrating the absolute branch differences is bounded by \(2\sqrt\pi\); time-integrating their u derivatives is bounded by \(C/|u|\). For the central even part the analogous bounds are \(CA/|u|\) and \(CA/u^2\). Indeed, on \([|u|-A,|u|+A]\) the derivative \(\partial_d F_T(d)\) is bounded by \(CT^{-3/2}e^{-u^2/(8T)}\), and its second derivative by \(CT^{-2}e^{-u^2/(8T)}\); then integrate over positive T. Use the mean-value theorem for the central even part and its derivative. The holomorphic factor \(XY/D\) and split widths are independent of u and bounded by one. Thus the jointly time-integrated bulk kernel and its derivative outside \(|u|\le2A\) have bounds \(CA/|u|\) and \(CA/u^2\), uniformly in both cutoffs. One integration by parts against \(\cos(pu)\) bounds each tail beyond M by \(CA/(|p|M)\), for \(M>2A\), uniformly before taking either limit. On compact u intervals each separate time factor has absolute time integral ≤\(\sqrt\pi\), so dominated convergence removes the cutoffs there. This identifies the same Fourier integral with the conditional tail after removing the cutoffs. No rearrangement of a non-absolutely-convergent joint time and u integral is required: the Laplace factorization below is first performed for each fixed u.

The individual upper-face estimates for the Fourier source in NEUMANN_TWO_LOOP_FOURIER_WARD.md are insensitive to a constant image weight or to taking the odd instead of the even projection. They therefore still remove the upper flux as L→∞ for fixed \(A,p\ne0\). At fixed L and A→0 those upper comparisons are continuous uniformly in ε, and the bulk tends to zero: reserve half the finite-L time Gaussian in the central estimate, giving a tail bound \(CA e^{-u^2/(cL)}/|u|\), with \(|u|\le2A\) handled by the time integral bound. At A=0 every representative's Gaussian coefficient before projection is even in p (the fixed-data phase vanishes, mean is purely imaginary with quadratic Wick mean), so the odd projection is zero even at positive cutoffs. Thus here too the full chain is continuous at the endpoint collision after the finite-L UV limit.

Invert the three times and represent \(XY/D=g_b/(g_X+g_b+g_Y)\) with a Laplace parameter s, as in the Neumann note. For \(d_\pm=A\mp u\) define
\[
n_s=\frac{d_+}{\sqrt{d_+^2+s}}-\frac{d_-}{\sqrt{d_-^2+s}},\qquad
C^+_s=\tfrac12\left[\frac{d_+}{(d_+^2+s)^{3/2}}+\frac{d_-}{(d_-^2+s)^{3/2}}\right],\qquad
k_D(A;u)=\int_0^\infty n_s^2 C_s^+\,ds.
\]
The branch integrals are each \(\sqrt\pi n_s\), and the central even part supplies \(\Gamma(3/2)C_s^+\). With the negative bulk sign in the complete lower-chain formula,
\[
\mathcal K^{\mathrm{Dir}}_{0,\infty}(A,p)
=-i\lambda_1\lambda_3\,\frac{\pi p}{4}
\int_\mathbb R \cos(pu)\,k_D(A;u)\,du .
\]
Here \(k_D\) is even and scales as \(k_D(A;u)=k_D(1;u/A)\). Its Fourier integral at nonzero p is understood in the ordinary improper sense proved above.

## Small and large momentum

For \(u>2A\) set \(a=A/u\), \(s=u^2y\). Taylor expansion in a gives uniformly
\[
n_s=-\frac2{\sqrt{1+y}}+O\!\left(\frac{a^2}{\sqrt{1+y}}\right),\qquad
u^2C_s^+=a\frac{y-2}{(1+y)^{5/2}}
+O\!\left(\frac{a^3}{(1+y)^{3/2}}\right).
\]
These estimates follow by differentiating with the two scaled distances in absolute-value range [1/2,3/2], using the even or odd symmetry in a. Products are integrable in y. The leading term is
\[
k_D(A;u)=\frac{4A}{u}\int_0^\infty\frac{y-2}{(1+y)^{7/2}}dy+O(A^3/u^3)
=-\frac{32}{15}\frac A u+O(A^3/u^3).
\]
Since \(\int_2^\infty\cos(vx)\,dx/x=\log(1/v)+O(1)\) for \(v>0\) small, the even tail produces \(-64 A\log(1/|pA|)/15+O(A)\) in the scalar Fourier integral; this proves the claimed positive imaginary leading coefficient.

For an independent closed radial evaluation at \(u>0,\ u\ne A\), let \(r=|A-u|,\ t=A+u,\ \alpha=\mathrm{sgn}(A-u),\ d=4Au\). Integration by parts in s gives
\[
k_D(A;u)=-\frac23(1+\alpha)+\frac2d\left[
\alpha t^2\left(1-\frac r{\sqrt d}\arctan\frac{\sqrt d}{r}\right)
+r^2\left(\frac t{\sqrt d}\operatorname{artanh}\frac{\sqrt d}{t}-1\right)
\right].
\]
To obtain it use the Neumann radial calculation with the second variable \(g=-t/\sqrt{t^2+s}\), and integrate the two elementary rational square-root terms with the same partial fractions. The one-sided values at A are \(2/3\) and \(-2\); at the isolated point A the defining integral gives \(1/3\). The jump at A is therefore \(-8/3\) and at \(-A\) is \(+8/3\). The regular derivative is integrable: near A and \(-A\) the formula separates into a jump, a bounded-slope term and terms \(O(r^2\log r)\) with bounded derivative; near zero the defining integrals are smooth, and at infinity one can differentiate the uniform Taylor expansion to give a \(u^{-2}\) derivative. Integrating by parts against the cosine and using the Riemann–Lebesgue lemma for this regular derivative also gives
\[
\mathcal K^{\mathrm{Dir}}_{0,\infty}(A,p)
=-i\frac{4\pi}{3}\lambda_1\lambda_3\sin(pA)+o(1)
\quad (|pA|\to\infty).
\]
The jumps used here are in the auxiliary scalar kernel, not a physical counterterm.

## Replay

The Dirichlet replay checks the signed switching factor for all four representatives and all eight switches, the signed finite-box lower/upper/bulk Ward comparison at four cutoffs and momenta, and nine scalar radial quadratures. The scalar numerical Fourier values use the controlled asymptotic tail in place of the exact formula beyond the displayed integration window and are consistency checks, not interval-certified values.
