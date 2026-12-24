# Exact positive strong face coefficient for every surviving outer shape

For the physical signed wheel, at each fixed positive \(b\), the \(x\downarrow0\) marginal has a naive face and a negative corner atom. The two leading outer strong coefficients obey
\[
 I_\mathrm{face}(a,b)=a^{5/2}(A(b)+O(a^{-1})),\qquad
 I_\mathrm{layer}(a,b)=-a^{7/2}(B(b)+O(a^{-1})),
\]
with \(A(b),B(b)>0\) for **every \(b>0\)**. The asymptotic errors are locally uniform for \(b\) in compact positive intervals. These are statements about the post-reduction transverse split trace and its cutoff dependence, not about the sign of the complete third split integral or the full wheel graph.

Put \(u=\sqrt b/(1+\sqrt{1+b})\in(0,1)\). Then
\[
 A(b)=\frac{2048\pi}{5462832375}\frac{P(u)}{(1+u)^9},
\]
where the coefficients of \(P\) in ascending power order are
\[
 (13440,78365,113925,561561,224049,1326543,1559847,2162619,1524067,691968,177984,19776).
\]
Every coefficient is strictly positive, so this is an exact all-shape sign theorem. At \(b=1\) it recovers the independently corrected source-cold value \(1024\pi(5598751-3950032\sqrt2)/5462832375\).

## Exact proof and replay

Use compact star-reduced physical rows and their angular source pair. The leading angular coefficient at fixed \(b\) obeys \(\ell_{kl}(b)=\ell_{kl}(1)[(1+b)/2]^l>0\) after extracting \(a^k\); the replay verifies this by exact polynomial expansion of the two angular channels and the finite contributing terms of \(\Phi(T)\). Only face rows with \(v_1+p_V+k=8\) and only degree-nine layer rows with \(v_1+k=9\) survive in these leading coefficients. Let \(r^2=by,w^2=z\), \(C=1+b\). The leading face integrand is \(4/b\) times the corresponding face polynomial divided by \((C-r^2-w^2)^{11/2}\). The polynomial has an exact factor \((C-r^2-w^2)^3\). Positivity of the remaining integrated function does not follow pointwise from its numerator: the calculation below performs the complete two-dimensional face integral.

Split the rectangle into the two slope cones and integrate radially as in the adjacent elementary-class theorem. At the lower radial endpoint the angular integrals are \(\frac12 B(j+\frac12,i+\frac12)\) for the squared-coordinate monomial \(r^{2i}w^{2j}\). At the upper radial endpoint set the slope equal to its maximal value times \(\sin\psi\) and put \(X=1+\lambda^2\sin^2\psi\). After cancellation of the would-be pole at the end \(\psi=\pi/2\), the integrand is a finite Laurent polynomial in \(X\) times an algebraic prefactor. For the negative powers use
\[
 J_n(s)=\int_0^{\pi/2}(1+s\sin^2\psi)^{-n}\,d\psi,\quad
 J_1(s)={\pi\over2\sqrt{1+s}},\quad
 J_{n+1}=J_n+(s/n)J_n'.
\]
Positive powers reduce by the binomial theorem and even sine moments. These identities are direct Taylor-polynomial or rational changes of variable; no multivariate numerical quadrature is used. The exact expression simplifies by \(b=4u^2/(1-u^2)^2,\sqrt{1+b}=(1+u^2)/(1-u^2)\) to the displayed polynomial. The source replay recomputes the compact rows, all angular leading coefficients, each radial endpoint and each Laurent coefficient, and hard-asserts the final numerator.

For \(B(b)\), the leading compact support has exactly the same three critical triples \((2,3,4),(2,4,3),(3,2,4)\) as at \(b=1\), with negated coefficients \(W_e(b)>0\) that are polynomials in \(b\); each is a sum of positive compact source terms weighted by the explicit positive \(\ell_{kl}(b)\). Explicitly
\[
 B(b)=\frac{\sum_e W_e(b)B(k+1,9/2-k)B(j+k-7/2,9/2-j)}{b(1+b)^{11/2}},\quad e=(i,j,k).
\]
The beta product is a positive rational multiple of \(\pi\). In particular no degeneracy or cancellation occurs anywhere at finite positive \(b\).

## Consequence for every surviving \(b\)

The two iterated post-reduction cutoff limits therefore have opposite signs for sufficiently large \(a\) at *every* fixed \(b>0\), uniformly for \(b\) in compact positive intervals. Their unique diagonal ratio zero again has cubic scaling. With the same smooth profile moments \(D_\rho,D_\chi\), set
\[
 E(b)=\frac{\sum_e W_e(b)\left[
 1_{\{k=4\}}B(j+1,9/2-j)+b^{-1/2}1_{\{j=4\}}B(k+1,9/2-k)
 \right]}{b(1+b)^{11/2}}>0 .
\]
Then \(\tau_*(a,b)/a^3\to (E(b)D_\rho D_\chi/A(b))^2\), locally uniformly in \(b\). The large ratio tail calculation is exactly the two wedges of the previous proof, but the excluded scale uses \(Y/b+Z\) rather than \(Y+Z\). In the large-\(Z\) wedge the leading angular coefficient is unchanged, while in the large-\(Y\) wedge the dilation \(Y=bRt\) contributes the extra factor \(b^{-1/2}\) precisely for \(j=4\). All other critical terms decay faster, by the same dominated wedge calculation with \(b\) bounded above and below. The trap by strict monotonicity and the positive uniform margins of \(A,E\) on compact intervals yields the uniform threshold convergence.

## Unique global minimum and an absolute lower constant

The numerator of \(A'(u)\) is \(D(u)=(1+u)P'(u)-9P(u)\). With \(u=t/(1+t)\), the polynomial \((1+t)^{11}D(t/(1+t))\) has exactly one coefficient sign change (six positive then six negative in descending order). Its values at \(u=387/1000,388/1000\) have opposite signs. Descartes therefore proves exactly one simple critical point; it is the unique global minimum, at \(0.8287<b<0.8346\). At the minimum its value exceeds \(0.0073\): substitute \(u=387/1000\) in the positive numerator, \(u=388/1000\) in the positive denominator, and use \(\pi>3.14\). Thus the absolute lower bound holds uniformly for all \(b>0\) for the **leading coefficient**. The supremum equals the \(b\to\infty\) endpoint, since \(P(1)/2^9=16512>P(0)=13440\) and there is only the single minimum. This does not make the error \(O(a^{-1})\) uniform up to \(b=0,\infty\); those joint limits need separate estimates.

## Closed profiles for the negative atom and its tail

The three explicitly reconstructed \(W_e\), in the order \((2,3,4),(2,4,3),(3,2,4)\), are
\[
128b(1+b)^7(7b+12)/11025,\quad
128b(1+b)^7/2205,\quad
128(1+b)^9/1575 .
\]
Consequently
\[
 B(b)=\frac{256\pi(1+b)^{3/2}(56b^2+127b+21)}{3472875b},
 \qquad
 E(b)=\frac{2048(1+b)^{3/2}(21b^2+38b+10\sqrt b+7)}{3472875b}.
\]
These agree exactly with the separately replayed \(b=1\) atom and tail coefficients. In the iterated limits (strong \(a\) first), the cubic-ratio prefactor \((E(b)D_\rho D_\chi/A(b))^2\) grows as positive constants times \(b^{-2}\) at the weak surviving endpoint and as \(b^5\) at the strong surviving endpoint. This follows from the exact limits \(bE(b)\to2048/496125\) and \(E(b)/b^{5/2}\to2048/165375\), while \(A(b)\) tends to finite positive limits. These are **iterated** asymptotics, not a uniform joint statement.

An independent cold replay from the source (or exact reduced beta moments for the elementary profile) reproduced all the exact assertions.

The [two-cutoff trace profile](ht-contact-H2-wheel-two-parameter-post-reduction-noncommuting-cutoffs-2026-12-21.md), [general elementary evaluation class](ht-contact-H2-wheel-strong-outer-face-all-surviving-rates-elementary-class-2026-12-21.md), and [strong-trace tail at b=1](ht-contact-H2-wheel-strong-outer-trace-sign-and-cubic-cutoff-transition-2026-12-21.md) give the analytic frame for the exact coefficients. The face coefficient used here includes the full half-angle endpoint; no truncated endpoint formula is used.
