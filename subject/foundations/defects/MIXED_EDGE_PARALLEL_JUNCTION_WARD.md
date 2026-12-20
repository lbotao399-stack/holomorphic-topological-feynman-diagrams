# Exactly solvable mixed boundary conditions on parallel-junction graphs

Use the simple \(m\)-loop parallel-junction graph, orientations, integrated ordering, and holomorphic divergence data in [the uniform-boundary Ward note](PARITY_PARALLEL_JUNCTION_WARD.md), with \(m\ge2\), one holomorphic direction, one real half-line direction, and a real Fourier source only at the junction. All claims are for the normalized Schwinger chain. There is no current word, antiholomorphic source, or source on the long-branch interiors.

Assign a real BC \(\eta_b=\pm1\) to the central edge, and give the two edges of each long branch i a common BC \(\theta_i=\pm1\). This exact equality of the two BCs is required by the parity projection for an unsourced long-branch interior: its parity is \(-\eta_{\mathrm{first}}\eta_{\mathrm{second}}\), so unlike signs would require an odd insertion there and the zero-momentum projected factor would vanish. The junction coefficient is the source \(c(p,u)=\cos(pu)\) if \(\eta_b\prod_i\theta_i=+1\), and \(i\sin(pu)\) otherwise. Denote \(n=\#\{i:\theta_i=+1\}\), \(d=m-n\), \(\lambda=\prod_{i=1}^m\lambda_i\), and
\[
B_m=(-1)^{m(m+1)/2}\frac{2^m\pi^{m/2}}{m+1}\lambda .
\]

The central-Dirichlet/all-long-Neumann choice has the exact full UV/IR amplitude
\[
\mathcal K=i B_m\sin(pA).
\]
For the opposite central-Neumann/all-long-Dirichlet choice it is exactly
\[
\mathcal K=\begin{cases}
B_m\cos(pA),&m\ \mathrm{even},\\
-iB_m\sin(pA),&m\ \mathrm{odd}.
\end{cases}
\]
These identities include the correctly projected p=0 case. In particular at m=2 they give \(-4\pi i\lambda_1\lambda_2\sin(pA)/3\) and \(-4\pi\lambda_1\lambda_2\cos(pA)/3\). Unlike the uniform BC examples there is no small-p logarithm in these two mixed choices. The second identity is derived by a cutoff-level homogeneous subtraction, not by giving an arbitrary oscillatory value to a non-decaying Fourier kernel.

## General mixed kernel and parity

Switch at the integrated vertices to make the central and first-on-branch image signs all direct. The representative signs on the remaining edges are \(\sigma_i\), with weight \(\prod_{\sigma_i=-1}\theta_i\). The possible extra switch sign at the junction is exactly canceled by the parity of c. Thus the same Ward signs, holomorphic split determinant, and branch convolution as in [the uniform-boundary Ward note](PARITY_PARALLEL_JUNCTION_WARD.md) apply. In particular every branch is unsourced and the closed real surrogate is converted to the repository time coefficient by \(2^m\) after its \(m\)-slot pushforward. In the mixed Ward derivative the branch factors are \(F_{X_i}(A-u)+\theta_i F_{X_i}(A+u)\). The central term is its odd part if the central BC is Neumann, and its even part if it is Dirichlet: this follows from the parity of \(\partial_u c\) and that of the product of the branch factors.

With \(B_\theta,C_\theta\) as in the previous parity note, the scalar kernel is therefore
\[
k_{n,d;\eta_b}(A;u)=\int_0^\infty B_+(s,u)^n B_-(s,u)^d C_{\eta_b}(s,u)\,ds .
\]
Whenever \(n+[\eta_b=-1]\ge1\), the complete UV/IR amplitude at fixed \(A>0,p\ne0\) is
\[
(-1)^{m(m+1)/2}\frac{\pi^{m/2}}4\lambda\int_\mathbb R \partial_u c(p,u)\,k_{n,d;\eta_b}(A;u)\,du .
\tag{1}
\]
The prefactor and sign are unchanged by the BC choices. To implement (1) the integral is absolute if the scalar tail exponent is >1 and ordinary conditional otherwise. The broad quantitative cutoff bounds below make this distinction explicit.

For example at \(m=2,n=d=1\), if the central edge is Neumann the source is odd and the scalar tail is \(+(16/15)A/|u|\); the leading amplitude is \(-i(8\pi/15)\lambda_1\lambda_2\,pA\log(1/|pA|)\). With a Dirichlet central edge the source is even and the scalar is odd with positive-u tail \(+(32/105)A^2/u^2\); the leading amplitude is \(+(16\pi/105)\lambda_1\lambda_2(pA)^2\log(1/|pA|)\). These signs and constants follow by expanding \(B_+\sim2(A/u)y/(1+y)^{3/2}\), \(B_-\sim-2/(1+y)^{1/2}\) after \(s=u^2y\), and using the central factors from the uniform parity note. In general the positive-u coefficients at powers \((A/u)^n\) for a Neumann central edge and \((A/u)^{n+1}\) for a Dirichlet central edge are respectively
\[
-(-1)^d2^m\mathrm B\bigl(n+1,(m+1)/2\bigr),\qquad
-(-1)^d\frac{2^{m+1}d}{m+1}\mathrm B\bigl(n+1,(m+3)/2\bigr).
\]
For \(d=0\) the second coefficient cancels; the scalar then has an exact compact form, not merely an improved inverse-power tail.

## The two step kernels and the homogeneous subtraction

For \(\eta_b=-1,d=0\), \(C_-=-\partial_s B_+\); therefore the scalar is the endpoint term
\[
k=\frac{2^{m+1}}{m+1}\,\boldsymbol 1_{\{|u|<A\}} .
\]
The source \(i\sin(pu)\) in (1) gives the first stated exact answer.

For \(\eta_b=+1,n=0\), \(C_+=-\partial_s B_-\), so the positive-cutoff bulk has formal limiting scalar
\[
k_A(u)=\frac{(-2\,\mathrm{sgn}(u))^{m+1}}{m+1}\,\boldsymbol 1_{\{|u|>A\}} .
\]
This scalar does **not** tend to zero at infinity, and one must not substitute it into an ordinary improper Fourier integral in (1). Instead subtract the \(A=0\) diagram before taking any cutoffs away. At the level of each antisymmetric time factor \(D_T(A,u)=F_T(A-u)-F_T(A+u)\) (the central odd factor is half this), the difference from \(A=0\) is a second spatial increment of \(F_T(u)\). For \(|u|>2A\) its time-integrated absolute value is \(\le CA^2/u^2\), using the bound on the second d derivative of \(F_T\); all other factors are uniformly bounded after time integration. Telescope the product to see that the subtracted bulk is absolutely integrable on all positive times and all u, uniformly in cutoffs. The cutoff removal then applies to the compact kernel
\[
k_A-k_0=-\frac{(-2\,\mathrm{sgn}(u))^{m+1}}{m+1}\,\boldsymbol 1_{\{|u|<A\}} .
\]
The upper flux difference vanishes for p≠0 by the upper estimates below; for p=0 it vanishes by the same upper \(L^1\) comparison as the rescaled heights tend to zero.

The baseline \(A=0\) can be computed directly. For odd m the source is projected odd and the baseline UV value vanishes by the zero-fixed-position source-independence theorem. For even m it is independent of p by that theorem, so set p=0. On the projective slice b=1, the image-summed real scalar integral is proportional to \(\prod_i X_i^{-3/2}(1+\sum_i 1/X_i)^{-(m+1)/2}\), from the exact Gaussian \(u^m\) moment. The holomorphic split contributes \(1/(1+\sum_i 1/X_i)\), and all split intervals fill (0,1) as \(\varepsilon/L\to0\). The time-orientation and complementary signs of the parity note give the overall sign \((-1)^{m(m+1)/2}\) for even m. The radial/angle integral after \(g_i=1/X_i\) is
\[
\int_{(0,\infty)^m}\frac{\prod_i g_i^{-1/2}}{(1+\sum_i g_i)^{(m+3)/2}}\,d^mg
=\frac{\pi^{m/2}\Gamma(3/2)}{\Gamma((m+3)/2)} .
\]
Multiplying by \(2^m\Gamma((m+1)/2)/\sqrt\pi\) from the normalized real Gaussian gives the claimed \(B_m\). Thus for even m the compact kernel correction is \(B_m(\cos(pA)-1)\) on top of the baseline \(B_m\); for odd m the compact kernel already gives \(-iB_m\sin(pA)\). No Abel extension or distribution at p=0 has been inserted.

## Quantitative cutoff controls

Let \(\Lambda=\sum_{i=0}^m|\lambda_i|\); constants here depend only on m and the normalization. At finite L the full chain differs from its UV limit by
\[
O_m\!\left(\Lambda^m\sqrt{\varepsilon/L}+|\lambda||p|\sqrt\varepsilon\right)
\]
uniformly in A. For the bulk term the removed time intervals and changes in split widths can be bounded by \(\min(1,2\varepsilon/T)\) in one factor at a time. Every remaining factor is bounded after time integration. The identity \(\int_\mathbb R|F_T(d)|\,dd=T^{-1/2}\) makes the exceptional integral \(O(\sqrt\varepsilon)\). The upper comparison is the same after scaling L to one: in a real time slot use \(F_T\), in the one real spatial slot integrate \(T^{-1/2}e^{-d^2/T}\) in u to get \(\sqrt\pi\), whose width error is at most \(O((\varepsilon/L)[1+\log(L/\varepsilon)])=O(\sqrt{\varepsilon/L})\). Upper-edge-constrained splits omit only an \(O(\varepsilon/L)\) interval in their large branch total. The holomorphic coefficient bounds in the preceding parity note apply uniformly to each chart.

For p≠0 the rescaled upper flux is bounded by
\[
O_m\!\left(\Lambda^m\left[\frac A{\sqrt L}
+\frac{1+\log_+(|p|\sqrt L)}{|p|\sqrt L}\right]\right)
\]
once \(A/\sqrt L\) is small and \(|p|\sqrt L\ge1\), uniformly in the lower cutoff. In any upper chart one branch or central total time is between 1 and 2, supplying a Gaussian in u. Away from \(|u|\le2A/\sqrt L\), the u derivative of the scalar upper integrand is bounded after the time integrations by \(C(1+1/|u|)e^{-c u^2}\): a derivative on a time slot uses \(\int|\partial_d F_T(d)|dT\le C/|d|\), and the differentiated spatial slot has bounded time integral. Delete a collar of width \(\max(2A/\sqrt L,1/(|p|\sqrt L))\), and integrate by parts outside. At p=0, comparing A to zero instead of oscillating gives an upper difference \(O_m(\Lambda^m(A/\sqrt L)[1+\log_+(\sqrt L/A)])\) by the same local derivative bound in A and an \(O(A/\sqrt L)\) collar. This is sufficient for the compensated identity.

For a transparent bulk IR bound put \(R=L/A^2\), assumed large. An individual missed large-T time-integrated factor has bound \(C\min(1,(A+|u|)/\sqrt L)\); for a symmetric image sum combine the time-integrated \(CA/|u|\) bound with \(CA/\sqrt L\). In units \(x=|u|/A\), the bulk tail integrand is therefore bounded by \(C(1+x)^{-r}\min(1,(1+x)/\sqrt R)\) with \(r=n+[\eta_b=-1]\), after changing one large-T bound or width at a time. For \(r>2\) this gives amplitude error \(O_m(|\lambda||p|A^2/\sqrt L)\); for \(r=2\) insert \(1+\log R\). In the compensating exterior-step case the second-increment factor supplies \(r=2\); if the missed large-T bound lands on this same factor it obeys the stronger \(\min(C/x^2,C/R)\), so the same bulk estimate holds for the difference. At \(r=1\), compare on \(x\le M\) with error \(O_m(|\lambda||p|AM/\sqrt R)\) and bound the truncated cosine/sine tail beyond M by \(O_m(|\lambda|/M)\) using one u integration by parts, uniformly in all cutoffs. This gives, for example, \(O_m(|\lambda|\sqrt{|pA|}\,R^{-1/4})\) at fixed pA≠0 for large R. The bounds demonstrate cutoff removal rather than assigning values to a constant Fourier tail at fixed cutoffs.

## Replay

The replay checks 24 independent radial quadratures of the two step kernels, and four finite-box mixed Ward identities by independent upper, lower and bulk quadratures. A separate homogeneous UV quadrature checks the exact baseline and finite-L scans approach the two exact IR formulas. Numerical comparisons are deterministic controls, not used as proof of convergence or as interval-certified periods.


## Source-profile corollary

The same fixed-graph calculation works with a Schwartz junction profile \(c(u)\) of the exact prescribed parity, in place of a single Fourier mode. The Ward derivative is literally \(c'(u)\), as follows by spatial integration by parts. The rescaled upper integrands have the same \(L^1\) domination, and \(c(\sqrt L\,u)\to0\) at almost every u, so the upper chain vanishes without a Fourier argument. In the bulk the time-integrated three types of factors are uniformly bounded and \(|c'|\) is integrable. Thus the parity scalar formula holds as an absolutely convergent integral for every mixed choice, **including** the exterior-step choice without subtraction. For the two exact step kernels it reduces to
\[
\mathcal K[c]=\begin{cases}
 B_m c(A),&\text{central Dirichlet and all long branches Neumann},\\
 (-1)^m B_m c(A),&\text{central Neumann and all long branches Dirichlet}.
\end{cases}
\]
The result uses \(c(-A)=\pm c(A)\) and decay of c at infinity. It is evaluation of the source profile by this particular normalized graph functional, not a claim identifying any renormalized physical contact term. For the nondecaying Fourier profiles in the second case, the cutoff-controlled homogeneous subtraction above is still necessary.
