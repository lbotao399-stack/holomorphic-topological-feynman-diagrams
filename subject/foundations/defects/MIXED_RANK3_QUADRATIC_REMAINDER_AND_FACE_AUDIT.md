# Uniform cubic remainder and direct heat-face audit

Same graph and sources as MIXED_RANK3_GENUINE_QUADRATIC_ANGULAR.md: central N, sourced N/N and N/N, unsourced D/D, \(\lambda=(0,0,0,1)\). For any compact set of real frequency vectors,
\[
\mathcal K(A;p,q_1,q_2)=A^2\,\mathscr C(p,q_1,q_2)+O(A^3),\qquad 0\le A\le A_0,
\]
as \(A\downarrow0\), uniformly in the set. Equivalently for fixed anchor \(A_*>0\), \(\mathcal K(A_*;tp,tq_1,tq_2)=A_*^2t^2\mathscr C(p,q_1,q_2)+O(A_*^3t^3)\) uniformly on direction compacts. The cubic remainder is a bound, not an assertion of a nonzero cubic coefficient. This note also checks the normal jump and its normalization by the heat-face identity independently of the sign-measure computation.

## Folding evenness and quantitative heat estimates

Make the same double branch subtraction and retain both projected first-edge centered factors. For the first edge the only possibilities are \(D_T(A-x)-D_T(A+x)\) (spatial) or \(F_T(A-x)+F_T(A+x)\) (time), and each is odd in A. After division by A, its difference from its derivative at zero is bounded by
\[
\frac{C}{|x|}\min(1,A^2/x^2)
\]
times a finite sum of the ordinary softened heat slot envelopes evaluated at residuals \(x,A-x,A+x\). On \(|x|>2A\) this is Taylor's symmetric remainder using one extra pair of spatial derivatives (the third derivative of the odd factor); distances in the shift interval are comparable to \(|x|\). On \(|x|\le2A\) use the separate divided factors, \(1/A\le2/|x|\), and the zero-anchor derivative bound. All prefactors are the same as in the ordinary heat slot majorant. For example \(|z|^\ell|\partial_z^\ell F_T(z)|\) is bounded by \(C_\ell |z|T^{-3/2}\) times a weakened Gaussian if \(z\ne0\); likewise for \(D_T\) with its own prefactor. Values at z=0 can be discarded from the bulk integrals.

For clarity, the central slot is also even in A **after u folding**. In a junction-derivative term the two undifferentiated branch sums are even in u, unsourced D time factor is odd u, and the junction derivative is even u, so the central time slot uses \(F_b(A-u)-F_b(A+u)\). With a branch derivative and central b spatial, the corresponding summed differentiated branch contains a second-edge time sum even in u; together with odd junction profile and odd unsourced D factor, central uses \(D_b(A-u)+D_b(A+u)\). The other branch-derivative alternative puts du on its own second edge and b in time; the second-edge spatial difference is odd in u and the central slot is again the F difference. Unsourced D is always a time slot and uses its own F difference. Because F is odd in its residual and D even, all these pairs are even in A. Their errors relative to softened heat slots are bounded by \(C\min(1,A^2/u^2)\), by the same Taylor/near-strip argument. This refinement is important: using a first derivative instead of evenness would produce an unnecessary logarithmic loss. Holomorphic coefficients are independent of A.

Telescope these finitely many errors after the exact image projections. The Laplace majorants from the Ward recurrence then give products of branch weights \(W(x)/R_i\), where \(\min(x^2,1)/|x|=W(x)\) for an undifferentiated branch and \(W'(x)=\min(|x|,1)/|x|\) for a differentiated branch (prime here names the weight, not a derivative). Each reflected \(R_i\) has residual sum \(|x-c|+|x-\sigma u|\), \(c\in\{0,\pm A\}\); signs may differ between terms. A branch-derivative term retains \(\min(1,|u|)\) from the odd junction source. All source-dependent constants are bounded on a compact frequency set. Let \(I,I'\) denote the integrated branch bounds. For \(|u|\le1\) they satisfy
\[
I(u)\le C(1+A H_A(u)),\quad I'(u)\le CH_A(u),\quad
H_A=1+\log_+|u|^{-1}+\log_+|u-A|^{-1}+\log_+|u+A|^{-1}.
\]
For the first bound on bounded x, use \(|x|\le|x-c|+A\); the other is the elementary integral of the reciprocal. For \(|u|\ge1\), one may use \(C(1+\log(2+|u|))/(1+|u|)\) for either weight, enlarging C on a fixed annulus and taking \(A_0\) small (e.g. \(A_0\le1/8\)).

## Integrating the errors

On \(|u|\le4A\), use the crude error multiplier one. The \(L^j\) integrals of \(H_A\) there are \(O(A[1+\log^j(1/A)])\) for \(j=1,2\) by scaling and fixed translated logarithm moments. Thus \(I^2\) integrates to \(O(A)\). So does \(|u|I'I\), with extra factors of A. This controls all terms on the strip.

For central or unsourced errors outside the strip, use \(A^2/u^2\). On \(4A\le |u|\le1\), \(I\le C\) because \(H_A\le C(1+\log(1/|u|))\). The junction derivative therefore costs \(C A^2\int_{4A}^1 u^{-2}du=O(A)\). If a branch derivative is present, the bound \(|u|I'I\le C |u|[1+\log(1/|u|)]\) only improves this. The large-u region is integrable with \(O(A^2)\).

For a first-edge error, on \(|u|>4A\) split its x integral at \(|x|=|u|/2\). Inside, \(R_i\ge |u|/2\); therefore \(\int W(x)\min(1,A^2/x^2)dx/R_i\le C A^2[1+\log(1/A)]/|u|\), while the corresponding \(W'\) estimate is \(CA/|u|\). These follow by elementary splitting at A and at one. Outside, use \(C A^2/u^2\) times the unchanged I or I'. On \(4A\le|u|\le1\), the undifferentiated first-edge error times all remaining factors gives at most \(O(A^2[1+\log^2(1/A)])+O(A)\): when the other branch is differentiated retain \(|u|I'\le C\), and otherwise \(I\le C\). For the differentiated first-edge error its \(A/|u|\) is compensated by the junction \(|u|\), and the complement gives \(O(A^2[1+\log^2(1/A)])\). On \(|u|\ge1\), combine each inside bound with the other branch \(C(1+\log|u|)/|u|\), giving an integrable \(O(A)\) bound; outside is smaller. This proves a total \(O(A)\) error for the *divided* Ward coefficients. Multiplying by \(A^2\) gives the asserted cubic remainder. The arguments use only already removed bulk kernels; no upper error is divided by A.

## Direct heat-face audit of the normal atom in the coefficient

Near the active d1 collapse with \(u\in(1,2)\), \(n=x_1-u\), the exact heat identity is
\[
-\tfrac12\partial_n F_d(n)=\partial_d D_d(n).
\]
Freeze the spectator time-integrated density at d=0 in a small cutoff-supported neighborhood of the face. On this frozen term the distributional normal derivative of the real time slot \(-F_d\,dd/2\) equals \(D_h(n)-\sqrt\pi\,\delta(n)\) when integrated \(0<d<h\), since \(D_\epsilon(n)\,dn\to\sqrt\pi\,\delta(n)dn\). The continuous \(D_h\) part produces no atom. Equivalently if one restricts the original form to \(d=\epsilon\), the real slot is exactly \(D_\epsilon(n)dn\); it gives the same atom after inward orientation, with no time-slot differentiation. This computes the atom directly from a unit-normal truncated heat face rather than from the limits of \(F_d(n)dd\) at \(n\to0^\pm\).

The unfrozen error carries no atom: on compact u and x1 near the tube, the spectator integrated density is continuous as \(d\downarrow0,n\to0\) by the explicit \(b,a,X_2,Y\) integrable majorant of the angular note. For \(d<h\) subtract its value at the face; the sup-norm error tends to zero with h (locally uniformly in u), and \(\int_0^h |F_d(n)|dd\le\sqrt\pi\). For \(d\ge h\) the normal dependence is continuous by the same time majorants. The real spatial d alternative uses \(D_d(n)\) and gives no atom because \(D_d\le d^{-1/2}\) integrably at the origin after spectator bounds. Thus the direct-face mass must be multiplied by the same wedge of the residual central and first-edge forms at \(x_1=\pm u\). Those forms give the independently algebra-checked \( -D_b D_a/a\) coefficient after A differentiation and wedge with \((b/a)da-db\); the spectator angular moment remains \(5\pi^{5/2}/(1152u)\) before the stated normal/convolution/exterior factors. This audit checks the \(\sqrt\pi\) face normalization (not twice it, since the time component contains \(-1/2\)) and isolates the same nonzero singular part. Smooth/off-normal contributions may still affect the Fourier coefficient; the local audit alone is not a signed amplitude bound for a named frequency tuple.


## One explicit branch momentum in the nonzero direction set

The jump stays strictly signed at the named spectator momentum \(q_2=10^{-4}\), uniformly in \(u\in[1,2]\). This does not yet specify p or the first branch momentum. In \(J_X(q,u)/q^2\), the cosine and sinc differences change the positive \(q=0\) integrand in magnitude by at most \((qu)^2/2\le2q^2\) times that integrand. For the exponential difference use \(1-e^{-z}\le z^{1/4}\) at \(z=q^2Xs(1-s)/4\le q^2X/16\). In the positive reduced spectator measure after s-integration the relative \(X^{1/4}\) moment can be evaluated with the same reciprocal-time Dirichlet variables:
\[
u^{1/2}\,\frac{\Gamma(3/4)\Gamma(1/4)\Gamma(4)}
{\Gamma(1/2)\Gamma(15/4)}
\frac{\frac12+\frac34\,\frac{\frac14}{\frac{15}{4}}}{5/8}
< 5u^{1/2}.
\]
For an elementary strict bound, \(\Gamma(1/4)<5\) by splitting its Laplace integral at one, \(\Gamma(1/2)>3/2\), and \(\Gamma(15/4)=(11/4)(7/4)(3/4)\Gamma(3/4)\). The ratio inequality follows by rational arithmetic. Including \(16^{-1/4}u^{1/2}<1\) on the interval, the total relative error is at most \(5\sqrt{|q|}+2q^2\), less than 0.051 at \(q=10^{-4}\). The tube test therefore certifies a strictly nonzero distribution for this exact q2, and Fourier inversion and continuity give an open set of \((p,q_1)\) with both components nonzero and with nonzero plane-wave coefficient at this fixed q2. No finite interval for p or q1 is claimed.
