# The joint two-site Neumann logarithm at rank two

Use the two-site Neumann graph and its fully removed Ward kernel as in [the two-site Ward theorem](TWO_SITE_PARALLEL_JUNCTION_WARD.md). The momentum p is at the junction u, and q is at the interior x of the first long branch. Holomorphic divergence at (junction, first interior, unsourced interior) is \((\lambda_0,\lambda_1,\lambda_2)\). The anchor real height is \(A>0\), and both real sources have cosine projection. Set \(v=A(|p|+|q|)\), and use the same normalized orientation as the previous Ward notes. Then the genuine two-variable small-frequency expansion is
\[
\boxed{\quad
\mathcal K(p,q)
=-\frac{8\pi}{105}\lambda_2
 \left[4\lambda_1(pA)^2+(\lambda_1+10\lambda_0+5\lambda_2)(qA)^2\right]\log(1/v)
+ O(v^2).
\quad}
\]
This is uniform in the direction of approach, including the diagonals and axes. The \(q\)-axis coefficient is computed below independently of the previously known junction coefficient. The leading logarithm need not have a definite sign in the two holomorphic sources, and if its quadratic coefficient happens to cancel this estimate does not identify the next term. This is a fully removed normalized Schwinger amplitude, not a contact prescription.

## Exact parity and the genuinely mixed remainder

Use \(F_T(z)=zT^{-3/2}e^{-z^2/T}\), \(D_T(z)=T^{-1/2}e^{-z^2/T}\). The time variables are \((b,a,d,Y)\), \(X=a+d\), \(\Delta=XY+b(X+Y)\), and h is the holomorphic one-form of the two-site theorem evaluated at split \(s=1/2\). Write \(U(x,u)\) and \(V(x,u)\) for the time-integrated coefficients contracted with \(\partial_u z\) and \(\partial_x z\), respectively, so that
\[
\mathcal K(p,q)=-\frac{\lambda_2}{2\pi}\int_{\mathbb R^2}[f'_q(x)g_p(u)U(x,u)-f_q(x)g'_p(u)V(x,u)]\,dx\,du .
\]
One can project U to odd in x/even in u and V to even in x/odd in u before integrating. The projected U has the exact time integrand
\[
-\frac{Y}{\Delta}\frac{S_a(A,x)}2 S_Y(A,u)
\left[h_b D_b^+(A,u)\{F_d(x-u)+F_d(x+u)\}
+h_d F_b^-(A,u)\{D_d(x-u)-D_d(x+u)\}\right],
\]
where \(S_T(A,w)=F_T(A-w)+F_T(A+w)\), \(D_T^+=(D_T(A-w)+D_T(A+w))/2\), and \(F_T^-=(F_T(A-w)-F_T(A+w))/2\). The V projection similarly has the two factors \(S_Y(A,u)F_b^-(A,u)\), with its x factor either \((D_a(A-x)-D_a(A+x))/2\) times \(F_d(x-u)+F_d(x+u)\) or \(S_a(A,x)/2\) times \(D_d(x-u)+D_d(x+u)\), and the respective holomorphic coefficients. These formulas follow by summing the two independent path images and applying the x,u parities of the differentiated profiles; no oscillatory bound is needed for this projection.

For \(|w|>2A\), a centered F sum is bounded by \(C A/|w|\) times the absolute F heat factor at distance w with a weakened Gaussian. The centered D difference has the corresponding bound relative to D. This follows from the mean-value theorem and Gaussian polynomial absorption. Time-integrating as in the original two-site Laplace majorant then bounds either projected coefficient, outside the anchor-size spatial core, by
\[
\frac{C\,\min(1,A/|x|)\min(1,A/|u|)}{|x|+|u|}.
\]
On the core the finite sum of translated inverse-distance singularities from the two-site proof is locally integrable. In particular these projected coefficients are absolutely spatial integrable (even for bounded cosine inputs).

Subtract \(\mathcal K(p,0)\) and \(\mathcal K(0,q)\) from the true joint kernel; the residual inputs are exactly \(f'_q(g_p-1)\) and \((f_q-1)g'_p\). After scaling A to one put \(\Omega=|p|+|q|\). On radius ≤\(1/\Omega\), use \(|f'_q|\le q^2|x|\), \(|g_p-1|\le p^2u^2/2\), and their counterparts. Combined with the two minimum factors, the core integral is \(O(\Omega^2)\). On the far region split according to \(|x|\ge |u|\) or \(|u|\ge|x|\). Integrating in the smaller variable, use \(|f'_q|\le |q|\min(1,|q x|)\) and \(|g_p-1|\le C\min(1,p^2u^2)\). Both terms then have at most \(C\Omega[1+\log(\Omega r)]/r^2\) in the larger variable r. Its integral from \(1/\Omega\) to infinity is \(O(\Omega^2)\). This proves a true uniform joint statement:
\[
\mathcal K(p,q)-\mathcal K(p,0)-\mathcal K(0,q)=O(v^2).
\]
The known exact junction-axis logarithm may therefore be combined with a separately computed branch-axis logarithm, rather than assumed to extrapolate to directions away from the axes.

## Branch-axis tail and its domination

Put \(\bar U_A(x)=\int_\mathbb R U(x,u)du\), odd in x. For positive x, scale \(x\) to one; since the time-integrated kernel has degree −1 in spatial positions, \(\bar U_A(x)=\bar U_{A/x}(1)\). Set \(\epsilon_x=A/x\) for this paragraph only (it is a scaled height, not a time cutoff). The exact centered sums give
\[
\lim_{\epsilon_x\downarrow0}\epsilon_x^{-2}\bar U_{\epsilon_x}(1)
=-4\int_{\mathbb R}\int_{(0,\infty)^4}
\frac{Y}{\Delta} F'_a(1)F'_Y(u)
\left[h_b D_b(u)F_d(1-u)-h_d F_b(u)D_d(1-u)\right]d^4T\,du .
\tag{*}
\]
The factor −4 comes from the leading two centered sums and the two identical image terms after integrating u. This limit is not a pointwise expansion at a degenerating angular boundary only. To justify it, for \(|u|\ge\delta>0\) the standard Laplace majorant supplies domination; for large \(|u|\) it gives \(O(u^{-2})\) after dividing by \(\epsilon_x^2\). Near u=0, the distances \(1\pm u\) stay away from zero. In the first term use
\(Y/\Delta\le X^{-1}Y/(Y+b)\) and \(\int D_b^+Y/(Y+b)\,db\le C\sqrt Y\) for \(Y\le1\); for \(Y\ge1\) instead use \(Y/\Delta\le1/(X+b)\), whose D integral is \(O(X^{-1/2})\). If \(|u|\ge2\epsilon_x\), the resulting small-Y estimate grows at most as \(1+|\log|u||\). If \(|u|\le2\epsilon_x\), the u-integral of \(|S_Y|/\epsilon_x\) is bounded by \(C\min(Y^{-1/2}/\epsilon_x,\epsilon_x Y^{-3/2})\); after multiplication by \(\sqrt Y\) its small-Y integral is \(O(\epsilon_x[1+|\log\epsilon_x|])\). For the second term the D difference supplies \(C|u|d^{-3/2}e^{-c/d}\), and the Y time-integral of \(|S_Y|/\epsilon_x\) is \(O(1/|u|)\) outside that thin collar and \(O(1/\epsilon_x)\) inside it. The b time integral of \(|F_b^-|\) is bounded. These estimates make the neighborhood of u=0 uniformly negligible in the limit. The remaining a,d times have endpoint-separated Gaussian factors and are integrable. Thus (*) is a valid scaled spatial tail coefficient. Quantitatively, on \(|u|\ge\delta>2\epsilon_x\) the centered Taylor remainders cost at most C(ε_x/δ)^2 times the same integrable envelopes: the extra heat derivative powers are absorbed by the Gaussian at cost 1/u². On the complement the displayed estimates give C[δ(1+log(1/δ))+ε_x(1+log(1/ε_x))]. Taking δ=ε_x^(2/3) therefore bounds the error in the normalized tail coefficient by O(ε_x^(2/3)(1+log(1/ε_x))).

## Exact evaluation of the tail coefficient

Put \(\kappa=\lambda_0+\lambda_2/2\). Use inverse times \((\alpha,\beta,\delta,\gamma)=(1/a,1/b,1/d,1/Y)\), \(\eta=\beta+\gamma\), \(S=\eta+\delta\), \(\mu=\delta/S\), and \(\omega=\alpha+\delta\eta/S\). Then \(\Delta\) in inverse-time variables has numerator \(D=S\omega\), and
\[
Y/\Delta=\alpha\beta\delta/D,\quad
h_b=-\beta[\kappa(\alpha+\delta)+\lambda_1\delta]/D,\quad
h_d=-\delta[\lambda_1\eta-\kappa\alpha]/D .
\]
In (*) the factor \(h_b\delta(1-u)-h_d\beta u\) equals \(-\beta\delta(C-Bu)/D\), where \(C=\kappa(\alpha+\delta)+\lambda_1\delta\), \(B=\kappa\delta+\lambda_1S\). The u Gaussian has mean \(\mu\) and variance \(1/(2S)\). In particular \(E(C-Bu)=\kappa\omega\) and \(\operatorname{Cov}(u^2,u)=\mu/S\). Integrate the ratio \(\beta/\eta\) with the weight \(r^{1/2}(1-r)^{-1/2}\); its mass is \(\pi/2\) and its average \(\gamma\) is \(\eta/4\). Changing \((\delta,\eta)\) to \((\mu,S)\) and then S to \(\omega\) reduces (*) to
\[
2\pi^{3/2}\int_0^1\frac{d\mu}{\sqrt\mu}\int_0^\infty\frac{e^{-\omega}d\omega}{\omega^2}
\int_0^\omega \sqrt\alpha(1-2\alpha)
\left[\kappa\omega\left(\frac{3+\mu}{4}-\frac{\mu(\omega-\alpha)}2\right)
+\frac{\omega-\alpha}{2}(\kappa\mu+\lambda_1)\right]d\alpha .
\]
The inner two integrals give \(\sqrt\pi(3\kappa\mu-21\kappa-2\lambda_1)/105\); the final integral gives \(-8\pi^2(10\kappa+\lambda_1)/105\). Hence
\[
\bar U_A(x)=-\frac{8\pi^2}{105}(10\lambda_0+5\lambda_2+\lambda_1)\,\frac{A^2}{x^2}
+O\!\left(\frac{A^2}{x^2}(A/x)^{2/3}[1+\log(x/A)]\right)\qquad (x\to+\infty).
\]
The branch-axis Ward sign is \(+\lambda_2q/(2\pi)\int\sin(qx)\bar U_A(x)dx\). For an odd tail \(c/x^2\), the sine integral has leading \(2c q\log(1/|q|)\) by splitting at \(1/|q|\) and using the linear sine term. After subtraction of the explicit inverse-square tail, the spatial remainder has a finite first absolute moment; its sine integral is therefore \(O(q)\). This gives an \(O((qA)^2)\) amplitude remainder. This proves the new logarithmic coefficient with its orientation and supplies the joint formula above. Replacing the two axis logarithms by the common \(\log(1/v)\) changes at most \(O(v^2)\), since \(s^2\log(1/s)\) is bounded for \(0<s\le1\).

## Replay

The independent checker evaluates the exact gamma-beta polynomial reduction and checks the scaled-height limit directly by finite-height Gaussian and radial integrations before taking the height to zero. It tests three holomorphic source triples, including \(\lambda_0\) or \(\lambda_2\) dependence, and two quadrature resolutions at each height. These numerical limits support the signs and normalization; the coefficient and joint mixed bound are analytic.
