# Actual localized H=2 wheel has a tilted-detuning half-power divergence

This is a noncommutation result for the **actual signed wheel source**, not the denominator-only model. Use the fixed complex family
\[
 a=i,\qquad T=i\epsilon,\qquad b=(T-i)/(1+i),\qquad \epsilon\downarrow0.
\]
Take a smooth real test supported in a small normal tube about a trimmed segment of the split diagonal, equal to \(\psi(s)\) near the diagonal. Here \(X=(s+\xi,s+\eta,s)\) and \(\psi\) is compactly supported close to \(s=1/2\). At \(T\ne0\) use the canonical homogeneous finite parts of the two principal complex powers at their separated transverse stars. At \(T=0\), first take the angular coefficient limit as in the separate endpoint theorem. That endpoint density is locally absolutely integrable. In contrast, the localized detuned finite part has a nonzero asymptote proportional to \(\epsilon^{-1/2}\); its leading integrated normal coefficient at \(s=1/2\) is
\[
 \boxed{\frac{45056\sqrt2}{257985}>0.}
\]
One can choose a nonnegative \(\psi\) such that the resulting integrated leading coefficient has positive real part. This is not a claim about all split-boundary charts, about the unlocalized full period, or about a different path or branch prescription.

## Exact signed source calculation

Use \(w=(1+i)\xi/2-i\eta\) and the scaled complex coordinate \(u=s+w/T\) (and \(v=\bar u\)). Since \(T=i\epsilon\), the real transverse coordinates obey \(\xi/T=u-v\), \(\eta/T=(u-v)/2+i(u+v-2s)/2\). The Jacobian from \((\Re w,\Im w,s)\) to \(X\) has absolute value two. With \(a=i\) fixed and \(b(T)\) above, the scaled star tangents are \(U/T\to su,\ V/T\to(1-s)(1-u)\). The stars are affine-linear in \(T\) at fixed \(X\), so their Taylor expansion in this scaled coordinate is an ordinary polynomial through the needed orders.

For angular indices \(k,l\), let \(K=k+l\), \(d=9/2-K\), \(C=1+a\). The normalized positive angular Euler moment has two \(T=0\) branches: a regular integer series starting at \(T^K\), and a \(T^{9/2}\) series. Their leading coefficients are respectively
\[
 C^{k-l}\frac{\Gamma(k+3/2)\Gamma(l+3/2)\Gamma(d)}{\Gamma(15/2)}
 \quad\text{and}\quad
 C^{k-l}\frac{\Gamma(6-k)\Gamma(6-l)\Gamma(-d)}{\Gamma(15/2)}.
\]
Specifically the singular branch is its leading constant times
\[
 T^{9/2}(1+T)^{-k-d}\,
 {}_2F_1(6-k,6-l;1+d;T/(1+T)),
\]
and the regular branch has \(T^K(1+T)^{-k}\,{}_2F_1(k+3/2,l+3/2;1-d;T/(1+T))\) in place of that product. This is the standard exact Gauss connection at the Euler endpoint, on the branch from positive \(T\); every index difference is half integral, so no logarithmic angular resonance enters these branch expansions. The first two relative orders used by the checker are exact rational coefficients after extracting the single common \(\pi\) in the regular branch.

Let \(N(T,X)\) be the complete compact signed numerator including the angular factors, divided by neither of the two remaining common star powers. The source checker reconstructs its 16810 original signed Wick terms, then performs the exact two star divisions and the weighted local expansion. It verifies these lower-order cancellations as polynomial identities:
* There is no singular-branch star-power-sum one sector. In fact, \(K=7\) has no such rows.
* Each quadratic singular leading coefficient (the \(T^{13/2}\) weighted jet) vanishes identically at \(b=-a/(1+a)\), separately in its physical bright/dark labeling.
* The cubic singular weighted jet \(T^{15/2}\) also vanishes identically as a polynomial in \(a,s,u,\xi/T,\eta/T\) after clearing \(1+a\). Star-deformation terms times the previous identically vanishing coefficients are included by that identity.
* The leading regular degree-eight weighted jet is the zero polynomial, not merely a zero integral.

The first surviving singular quartic jet, at \(s=1/2\) along this tilted path, is
\[
 [T^{-17/2}N]_{\epsilon\downarrow0,s=1/2}
   =-\frac{11(1+i)}{8386560}\bigl(u^4+(1-u)^4\bigr).
\]
This is an exact Gaussian-rational reconstruction from the full signed source. The independent polynomial/Beta trace formula for the tilted tangent master with \(E=e^{2i\theta}=-1\), \(\theta=\pi/2\), gives its **unphased** integrated value
\[
 -\frac{11(1+i)}{257985}.
\]
For example the unphased moment of \(u^4\) is \(2\pi\Gamma(6)/[\Gamma(3/2)\Gamma(11/2)]=1024/63\), and symmetry gives the same for \((1-u)^4\). The two physical complex powers carry the common phase \(e^{-11i\theta}\); the source carries \(e^{17i\theta/2}\). Multiplying those phases, the normal Jacobian two, and \([s(1-s)]^{-11/2}=2048\) gives the boxed positive real value.

## Passage from the actual localized finite part to the tangent limit

This step is needed: a weighted source jet alone is not a detuning coefficient. On the trimmed tube the actual source can be written as a regular analytic term plus \(T^{9/2}\) times a second analytic term (polynomial in the real normal variables). The exact joint cancellations established above give the uniform bound, for \(r=|w|\),
\[
 |N(T,w,s)|\le C\bigl[(\epsilon+r)^9+\epsilon^{9/2}(\epsilon+r)^4\bigr].
\]
Indeed each compact source summand is analytic in \(T,\xi,\eta\) after factoring its angular branch, and the cancelled homogeneous polynomials give ordinary orders at least nine and four respectively. The verified singular quartic jet and its \(s\) dependence are therefore the smooth bounded-\(u\) limit of \(\epsilon^{-17/2}N\), with the stated fixed phase.

For bounded scaled transverse regions the two scaled star functions are smooth perturbations of \(e^{i\theta}su\) and \(e^{i\theta}(1-s)(1-u)\). Their two zeros are noncoincident, transverse, and the other star stays nonzero and off its principal cut in a neighborhood of each zero. Pull the homogeneous distribution back by the local scaled zero coordinate in those neighborhoods. The pulls converge to the linear-model distributions by smooth convergence of their local diffeomorphisms and inverse Jacobians; multiplication by the other smooth factor and integration in trimmed \(s\) preserve this limit. On the compact region excluding the two small zero neighborhoods the integrands are bounded, and principal branches converge away from their limiting cuts, a set of plane measure zero. This proves the bounded-\(u\) limit without assuming absolute integrability at either zero.

Finally the far scaled region is uniformly controlled. For \(R<|u-s|<\rho/\epsilon\), \(R\) large and \(\rho\) a sufficiently small fixed normal radius, both star moduli are bounded below by \(c\epsilon |u-s|\): the linear \(w\) terms dominate the \(O(\epsilon+r^2)\) geometry corrections. There are no distributional point singularities there. After the overall \(\epsilon^{1/2}\) normalization of the integral and the normal area factor \(\epsilon^2\), the regular-source absolute tail is at most a constant times \(\epsilon^{1/2}\log(\rho/(\epsilon R))\), and the singular-branch tail is \(O(R^{-5})\). These follow immediately from the preceding numerator bound and the inverse-star radial order eleven. First taking \(\epsilon\) to zero and then \(R\) to infinity therefore yields the complete tangent-plane finite part, not a truncated chart moment.

The coefficient is continuous in trimmed \(s\); choose \(\psi\) nonnegative and supported close to \(1/2\) so its integrated coefficient has positive real part. Thus the actual localized detuned value diverges like \(\epsilon^{-1/2}\), even though the actual \(T=0\) angular-limit density from the same source is locally absolutely integrable after its transverse order-ten cancellation. This proves noncommutation under the stated physical local prescription. The separate original-source algebra runs completed EXIT0; the companion standalone checker combines their hard assertions and the final Gaussian-rational tangent coefficient. The result allows cancellation elsewhere in a global contour or under a different branch choice.
