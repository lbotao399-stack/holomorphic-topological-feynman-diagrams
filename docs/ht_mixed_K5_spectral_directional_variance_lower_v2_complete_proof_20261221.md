# Directional covariance and beta-integrated variance in the actual K5 lower

This independent replay retains the exact elliptic beta moments and the established positive conditional planar partition, but credits a rigorously quantified portion of the omitted Jensen variation. It does not alter the positive cube truncation, any old replay, or the complete radial-rim upper.

## Ordinary edges: keep the exact Lorentz Hessian direction

For \(L=-\log H(q,c)\), put \(u=c/q\), \(d=\sqrt{1-u^2}\). The exact Hessian form derived in the variance note is
\[
 D^2L[(X,Y)]^2=\frac{(X-uY)^2}{q^2d^3}+\frac{Y^2}{q^2(1+d)} .
\]
On the whole product of two site cells enclose \(q\le q_+\) and \(u_-\le u\le u_+\), so \(d\le d_+=\sqrt{1-u_-^2}\). Use directed positive fixed lower coefficients \(k_1\le(q_+^2 d_+^3)^{-1}, k_2\le(q_+^2(1+d_+))^{-1}\). For any fixed center \(u_0\) and \(|u-u_0|\le R\), for \(0<\tau<1\),
\[
 (X-uY)^2\ge(1-\tau)(X-u_0Y)^2-(\tau^{-1}-1)R^2Y^2 .
\]
Then the constant lower Hessian matrix yields a Jensen credit \((n+1)/2\) times a lower bound on
\[
 k_1(1-\tau)\mathrm{Var}(q-u_0c)
   +[k_2-k_1(\tau^{-1}-1)R^2]\mathrm{Var}(c).
\]
Even if the bracket coefficient is negative, full interval products keep its correct direction. The checker takes the maximum over three rational \(\tau\) choices and the previous safe isotropic matrix \(I/(4q_+^2)\). Expectations use ten site moments: mass, both p components, R, the four ordinary squares/cross of p and R, and \(p_x R,p_y R\). Independence of the two conditional site draws gives
\[
 \mathrm{Cov}(q,c)=\tfrac14[(\bar p_i\cdot\bar p_j)\bar R_i\bar R_j
                   -\mathbb E(p_iR_i)\cdot\mathbb E(p_jR_j)] .
\]
Only a site-pair independence is used, not independence of different edges. Since \(u_-,u_+\) are obtained by interval q and c from the entire two-site coordinate cells (not just means), the Hessian coefficient bounds hold on their convex hull in \((A,B)\) space as well: the constraints \(u_-q\le c\le u_+q\), \(q\le q_+\) are linear.

## Half edge: log of exact beta average is itself strongly convex

Define \(F_n(A,B)=\mathbb E_\beta[t^n H(1-tA,tB)^{-n-1}]\). In the interior, \(\nabla^2\log F_n\) is the tilted expectation of the log-integrand Hessian plus the positive semidefinite covariance of its gradients. Applying the isotropic Lorentz Hessian lower to \(q,c\) and the affine map in \(A,B\), the beta-integrated Hessian is bounded below by
\[
 \frac{n+1}{4}\,\mathbb E_{\rm tilted}\!\left[\frac{t^2}{(1-A_-t)^2}\right] I,
\]
where \(A_-\) is any certified nonnegative lower value of A on the entire conditional cell. The tilt \(t^nH^{-n-1}\) is nonnegative increasing in t. The integrand of this last expectation also increases, so their Chebyshev covariance is nonnegative: its lower is the **unweighted** arcsine expectation. Safely truncate the all-positive binomial series
\(\sum_{k\ge0}(k+1)A_-^k\,\mathbb E[t^{k+2}]\) after \(k=8\), with the rational arcsine moments initialized at \(\mathbb E t^2=3/8\), ratios \((2k+3)/(2k+4)\) for successive k. This adds a new beta-integrated variance credit without numerically differentiating elliptic functions. Degenerate boundary values are by interior limit; boundaries of positive shape measure do not require assigning a finite Hessian.

Finally apply the log-Jensen estimate to the product of the two ordinary positive functions and the exact already beta-integrated half-edge function, then exponentiate each nonnegative edge credit using \(1+\eta+\eta^2/2\le e^\eta\). This preserves the entirely directed positive modular spectral contraction. Optima are lower-bound selections, not fitted physics parameters.


## Two closed refinements of the reusable variance mechanism

For fixed coefficients \(k_1,k_2\) and interval radius \(\Delta\) around \(u_0\), write \(V_1=\operatorname{Var}(q-u_0c),V_2=\operatorname{Var}(c)\). Optimizing the one-parameter Young bound gives
\[
 k_1(\sqrt{V_1}-\Delta\sqrt{V_2})_+^2+k_2V_2.
\]
Indeed the bracket before \(k_1\) equals \(V_1+\Delta^2 V_2-\tau V_1-\Delta^2 V_2/\tau\); choose \(\tau=\min(1,\Delta\sqrt{V_2/V_1})\) with endpoint interpretation. For directed arithmetic use lower \(V_1\) and upper \(V_2\) in the positive part, and lower \(V_2\) in the last term. Equivalently use the reverse \(L^2\) triangle inequality along the Jensen line segment. This is a cancellation-free implementation option; the present replay instead checks a small fixed set of three Young factors.

The unweighted beta strong-convex coefficient also has an exact positive formula free of divided-difference cancellation:
\[
 \mathbb E_{\rm arcsine}\frac{t^2}{(1-a t)^2}
 =\frac{1+2r}{2r^3(1+r)^2},\qquad r=\sqrt{1-a}.
\]
To derive, start from \(\mathbb E(1-at)^{-1}=1/r\), differentiate to get \(\mathbb E(1-at)^{-2}=(1+r^2)/(2r^3)\), and combine the quadratic numerator using \((1-r)^2(1+2r)=1-3r^2+2r^3\). This continuous expression gives \(3/8\) at \(a=0\). The accompanying replay uses only the first nine positive Taylor terms for a slightly weaker but inexpensive direction.


Cold directed v2 replay at 32/12/4 returned EXIT0 in 59.146s. Four positive spherical mode lower endpoints are .000712376950084764, .000008588259382137745, .0000006843309751592849, .00000010763918633098289, total .0007217571796283895. Actual physical undamped P+Q >19.7809533505263. This improves the previous exact-mode lower 19.7801697348225 on the same outer/micro grid and is independent of the separate actual upper. The original accepted code is untouched.
