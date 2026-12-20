# Parity classification of isolated central real marks for all mixed multi-theta graphs

The mixed \(H=T=1\) graph consists of a central edge \(x\) and \(m\ge1\) length-two side paths with side-site coordinates \(y_i\). Use the previous [three-loop conventions](real_theta_three_loop_contact.md): first the \(m+1\) holomorphic volume forms in vertex order, then the marked heat form and the pairs of side propagators in the corresponding branch order. The marked form is differentiated in \(u_x\). Its scalar density is
\[
-\pi^{3/2}(-2i)^{m+1}(\pi/8)^m\,(\partial_{u_x}G_a(x))\prod_{i=1}^m B_i(x;y_i).
\]
All conclusions concern this isolated ordered graph mark, with no color, interaction vertex or physical Ward-identity sum inferred.

## All-m local versus partial-diagonal subtraction

For each branch use the uniform decomposition \(I_{i,x}=L_{i,x}+Q_{i,x}+T_{i,x}+E_{i,x}\) from the [diamond estimates](real_theta_central_contact.md). In particular \(L\) is odd bounded and supported in the branch first jet at \(y_i=0\), \(Q\) is even and \(O(|x|)\) supported in the second jet there, \(T\) is odd linear and \(O(|x|)\) after removing the branch quadratic jet, and \(E=O(|x|^2(1+|\log|x||))\). Expand an arbitrary Schwartz test to first order in \(x\), with remainder controlled in fixed branch seminorms. Then:
* For even \(m\), the leading product of all \(L\)'s and the terms with exactly one \(T\) and otherwise \(L\)'s are even, and integrate to zero against \(\partial_{u_x}G_a\). The only counterterm terms are a single \(Q\) with the other \(L\)'s on the test at \(x=0\), and the all-\(L\) product acting on the linear-in-\(x\) part of the test. Both have full-diagonal support and are bounded in the cutoff; no partial diagonal is needed.
* For odd \(m\), one \(Q\) with otherwise \(L\)'s on the test at \(x=0\), and the all-\(L\) product on the linear-in-\(x\) part, are even and die. Subtract the all-\(L\) product and the \(m\) terms with one \(T\) and otherwise \(L\)'s, all on the test at \(x=0\). The former is full-diagonal and potentially \(O(a^{-1/2})\); the latter have proper partial-diagonal supports and are \(O(1)\). For \(m=1\), the partial support is just \(x=0\).
* In either parity, each omitted tensor term has at least two powers of \(|x|\) (allowing one logarithm) or is odd under the pairing parity as above. The post-subtraction pairing is \(O(\sqrt a(1+|\log a|))\) uniformly in all side cutoffs. This bound uses the first-order Taylor expansion in branch seminorms, so no surviving pairing of arbitrary tests is unaccounted for.

## Explicit witnesses and coefficients

Let \(\rho_i=(t_{i,1}+t_{i,2})/a\), and set
\[
J_{n,\nu}(\rho)=\int_{(0,\infty)^n}
\frac{\prod_{i=1}^n[1-\rho_i p_i]_+}
{\sqrt{\prod_i p_i}(1+\sum_i p_i)^\nu}\,d^np .
\]
For \(n=0\), set \(J=1\). If the \(\rho_i\) tend to zero, \(J\to\pi^{n/2}\Gamma(\nu-n/2)/\Gamma(\nu)\) for \(\nu>n/2\). If every \(\rho_i=2\) and \(n\ge1\), strict positivity gives a strictly smaller integral.

For even \(m\), the test \(u_x\prod_i z_{y_i}\) times the Gaussian over all vertices has pairing
\[
(-i)^{m+1}2^{1-m/2}(m+1)!!\,\pi^{3(m+1)/2}
 J_{m,(m+5)/2}(\rho)+O(\sqrt a).
\]
For odd \(m\), the test \(\prod_i z_{y_i}\) times the same Gaussian has pairing
\[
(-i)^{m+1}(-1)^m\,2^{(3-m)/2}m!!\,\pi^{3(m+1)/2}
 (4a)^{-1/2} J_{m,(m+4)/2}(\rho)+O(1).
\]
These estimates use the *finite* ratios and are uniform in all side cutoffs. Thus the even mark generally has a finite nonzero profile-dependent limit, and the odd mark exhibits a local divergence along side-first or equal-cut profiles. The two- and three-loop constants and the one-loop leading divergence are special cases.

For odd \(m\), test the proper open face with test
\(\prod_{i=1}^{m-1}z_{y_i}\exp(-|x|^2-\sum_{i<m}|y_i|^2) f(y_m)\),
where \(f\) is compactly supported away from zero. Its pairing is
\[
(-i)^{m+1}(-1)^m\,2^{-(m+1)/2}m!!\,\pi^{1+3m/2}
J_{m-1,(m+4)/2}(\rho_1,\dots,\rho_{m-1})
\int f(y_m)\frac{\bar z_{y_m}}{|y_m|^6}\,dy_m
+o(1).
\]
For odd \(m\ge3\) this proves that *no* full-diagonal-only subtraction can render this family of isolated marks profile-independent. Choose \(f=z_{y_m}\) times a nonzero nonnegative compact radial bump supported away from zero, and compare equal and side-first cutoffs on the confined branches. At \(m=1\) the \(J\) factor is one, consistent with a profile-independent open-face term.

## Derivation of the finite-ratio tests

Use \(A=4a\). For each confined branch integrate its two Schwinger variables, complete the square conditional on \(x\), and write \(S_i=1/(2A_i)\) for its variance; \(V_x=1/(2\mu)\) is the scalar central variance. The only branch contributions for the monomial tests are \(-u_x\bar z_{\mathrm{residual}}\), with independent pairings \(2S_i\). The remaining central Gaussian is \(E[u_x^{m+2}]=(m+1)!!V_x^{(m+2)/2}\) for even \(m\) or \(E[u_x^{m+1}]=m!!V_x^{(m+1)/2}\) for odd \(m\). For the open-face test the far branch contributes its first order kernel \((u_{y_m}\bar z_x-u_x\bar z_{y_m})/|y_m|^6\); the centered complex Gaussian kills the first summand and the same odd-\(m\) real Gaussian moment remains. Each Gaussian vertex contributes \(\pi^{3/2}\), the marked heat derivative contributes \(-2u_x(\pi A)^{-3/2}/A\), and each confined branch supplies \((2/\sqrt\pi)^2\) from Schwinger normalization. This gives the displayed constants on rescaling by \(A\).

Change variables \(p_i=U_{i,1}U_{i,2}/(U_{i,1}+U_{i,2})\) on each rescaled branch as in the diamond. The interval length in its auxiliary coordinate is \([1-\rho_i p_i]_+\). Replacing \(A\) by zero costs \(O(\sqrt A)\) in the scalar integral: the relative scalar integrand change is bounded by \(C_m(A+\sum_i \min(A/p_i,1))\) against its zero-\(A\) integrable density. The even case overall exponent of \(A\) is zero; the odd case with all sites confined has exponent \(-1/2\); the odd open-face test with one fewer confined site has exponent zero. For the open-face test, the support of the last variable stays a fixed distance from zero. Its two radial propagators converge uniformly there to \(|y_m|^{-3}\) at \(x=0\), and the variation in small \(x\) contributes \(O(|x|^2)+o(|x|)\) after multiplying by the alternating factor. The other branch functionals are uniformly bounded in fixed test seminorms. The heat derivative turns the error into \(o(1)\); the large-\(|x|\) tail is Gaussian.

## Replay

Run `python subject/foundations/bv/marked/verify_real_all_multitheta_contacts.py`. The equal-cut witness masses at m = 1 through 5 are computed both by Laplace reduction and direct positive cube integration. This does not infer any formula from the samples.
