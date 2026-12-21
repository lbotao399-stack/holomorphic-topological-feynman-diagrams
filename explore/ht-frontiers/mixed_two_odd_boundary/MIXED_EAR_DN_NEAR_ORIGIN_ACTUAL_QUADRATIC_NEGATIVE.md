# Near-origin marker cone: negative tuned quadratic and an actual finite-ratio zero

For the actual compensated equal-chord DN labels, every nonzero smooth nonnegative even derivative supported in \(|p|\le10^{-8}\) has a unique physical source tuner; its **actual** directional quadratic is strictly negative. Consequently its physical value is negative for sufficiently small positive observation ratios and positive at every \(w\ge10^7\), so the exact response has a finite positive width zero. This is a robust opposite behavior to the all-ratio positive remote cone. It is not a claim of a unique zero or a uniform lower width interval.

## Exact shell-zero source and negative quadratic

At shell zero the angular argument \(v\) of [the projective bridge proof](MIXED_EAR_DN_PROJECTIVE_CUSP_WEIGHTED_BRIDGE.md) gives \(B_j=(1-3j/4)I_j+(j/4-1)J_j\), \(I_j=E[m^{j-1}v],J_j=E[m^{j-1}v^3]\). For \(j=1,\ldots,4\), substitute \(s=\sqrt{(1-r)m}\) in the conditional angular integral and swap \(r,s\); this yields
\[
I_j=\frac{B(j+1/2,1/2)-B(11/2,1/2)}{(5-j) B(1/2,11/2)}.
\]
For \(j\le3\), the same substitution for \(J_j\), followed by \(u=s^2\), yields the integrand \(u^{j+1/2}(1-u)^{-3/2} \int_u^1 (1-v)v^{3-j}dv\), divided by \(B(1/2,11/2)\). One integration by parts makes all Beta evaluations have positive parameters and gives the rational values in the check. No \(J_4\) is needed since its coefficient vanishes. The constant \(B_0=65/126\) is twice the known unweighted unit-bridge plateau, because the two passive rays coincide at zero. The normalized physical shell-zero linear coefficient is therefore exactly
\[
40C_{p=0}(a)=\sum_{j=0}^4\binom4j B_j a^j(1-a/2)^{4-j}
=\frac{1040-2016a+24a^2-504a^3-15a^4}{2016}.
\]
Its unique eligible root lies in \(12/25<a<1/2\), with exact endpoint values \(104077/9843750>0\) and \(-415/32256<0\). Run `node MIXED_EAR_DN_ZERO_SHELL_CUSP_REPLAY.js` to check the exact Beta and quartic identities, including the endpoint signs.

## Exact shell-zero physical quadratic and normalization

The complete **quadratic coefficient kernel at shell threshold zero** is the following exact polynomial in the original physical normalization:
\[
Q(a,0)=\frac{25a^4+2048a^3-1248a^2+8192a-5760}{1182720}.
\]
Throughout \([12/25,1/2]\) its value is strictly below \(-1/1000\): drop the negative square term and bound the positive terms at \(a=1/2\), obtaining at most \(-22503/18923520\). Integrating this kernel at general threshold against a smooth derivative gives the coefficient of \(w^2\) in the **actual** \(xF(w)\), before any subsequent width or marker rescaling. The shell-zero value here is the continuous kernel at \(p=0\), not an assertion that a literal nonsmooth step concentrated exactly at zero has that Taylor coefficient: the latter can have a nonuniform angular endpoint layer. The physical theorem only uses smooth derivative profiles and the exact integral of the coefficient kernel over their threshold law.

For each fixed smooth compact derivative \(H\), the first two mean derivatives of its Gaussian convolution are bounded by the supremum norms of the corresponding derivatives of \(H\); the bounded primitive obeys the analogous estimates. The full fair ear is even in \(w\) and has a second-derivative bound by a polynomial in the radial variable times \(e^{2wL}\). In the damped physical integral this bound is integrable on a fixed small right-neighborhood of zero. Thus expand the integral with the smooth marker first: the ear has no linear term, and the actual quadratic coefficient comes from the second shape coefficient. In that coefficient integral, the undifferentiated shell kernel is dominated uniformly by \(C\sqrt{R/d}\) in the stated beta-weighted variables. Fubini then gives its smooth-profile superposition. This order never differentiates the nonsmooth step at shell zero.

Here is a separate algebraic proof. In [the shell Gamma kernel](MIXED_EAR_DN_LOG_FREE_DOUBLE_TUNING_DIAGNOSTIC.md) keep the global physical factor \(8/[189\pi B(1/2,5)]\), using the explicit \(R^{-1/2}\) weight. After \(q=1-R\), the derivative \(m^j\) integral for shape order \(n=1,2\) is \(2\mathcal K(j,e,0,N)\), with \(e=n+1,N=n+4\), where
\[
\mathcal K(j,e,h,N)=\int_0^1 m^{j-1/2}(1-m)^{e-h-1/2}
 \int_0^1 q^N(1-mq)^{-e}\,dq\,dm.
\]
For the primitive, after the substitution \(u=s\sqrt{R/d}\) its threshold function is \(P_n(m,R)=2\int_0^{\sqrt{Rm/(1-m)}}(1+u^2)^{-n-2}du\). Differentiation gives \(\partial_mP_n=\sqrt{R/d}(1+R m/(1-m))^{-n-2}/(1-m)\). Integration by parts in \(m\) then yields
\[
\frac{B(1/2,n+3/2)B(1/2,N+1)-\mathcal K(j+1,e+1,1,N)}{j+1}
\]
for the primitive angular moment. These multiply the original \(q_n n!\), the derivative \(F^4\), and primitive \(-2a(n+1)F^3\); there is no changed Wick convention or new radial factor.

Evaluate \(\mathcal K\) by expanding \(q^N\) after \(t=1-mq\). For \(a_0=j-N-1/2,\ b_0=e-h+1/2,\ \ell=0,\ldots,N\), put \(v_\ell=\ell-e+1\). Its exact sum uses \((-1)^\ell\binom N\ell\) times
\[
\begin{cases}
\big[B(a_0,b_0)-B(a_0,b_0+v_\ell)\big]/v_\ell,&v_\ell\ne0,\\
-\partial_b B(a_0,b)|_{b=b_0},&v_\ell=0.
\end{cases}
\]
Evaluate this finite sum by analytic regularization in the first Beta parameter: insert \(m^\xi\) with real \(\xi\) large, then the terms integrate individually; the complete integral is analytic through \(\xi=0\) because the inner numerator is \(O(m^{N+1})\) before dividing by \(m^{N+1}\). No individual divergent integral was substituted without its canceling partners. At a nonpositive integer gamma-denominator argument, \(B=0\) and its \(b\) derivative is the correct finite term from the simple zero of \(1/\Gamma\). Away from these zeros the only nonrational coefficient is \(\log2\) from the half-integer digamma difference. Each log coefficient cancels in the complete physical quartic, as checked by [the standalone exact rational replay](MIXED_EAR_DN_ZERO_SHELL_QUADRATIC_EXACT_REPLAY.js). Identity of two degree-four polynomials is certified by five rational evaluations.

For comparison, the previous directed replay at shell zero used \(R=r^2\) and \(m=t^2/(1+t^2)\) or \(1/(1+t^2)\). Its printed **raw** quantity leaves out the same global factor and the extra 2 from \(R^{-1/2}dR=2dr\). Thus
\[
Q_{\rm physical}=\frac{16}{189\pi B(1/2,5)}\,Q_{\rm raw}
=\frac5{48\pi}Q_{\rm raw}.
\]
The old raw upper \(-.00627708\) therefore only implied the coarser negative physical bound near \(-.000208\); it is consistent with the exact quartic, not a differently normalized or changed amplitude. The separated finite-ratio kernel before angular Gaussian evaluation has factor \(5/(96\sqrt\pi)\); undoing its \(b,L\) Jacobian returns \(8/189\), multiplication by the radial and Gaussian densities yields \(8/(189\pi)\), and the extra 2 appears only in the raw \(r\)-grid as stated. The large-ratio proof uses the original separated prefactor directly, with no removal of this normalization. The directed replay is now an optional independent sign check rather than a premise of the exact polynomial proof.

## Explicit near-support transfer of both source signs and quadratic

Let \(p\le10^{-8}\). The unweighted constant \(B_0(p)-B_0(0)\) costs at most \(32\sqrt p\): each changed shell density is bounded by the smaller of its height scale \(1/(2\sigma)\) and its mean-derivative scale \(3p/(2\sigma^2)\), hence their geometric mean; the pair is below \(2\sqrt p\,d^{-3/4}\) and \(\int d^{-3/4}dm\le16\). For \(j\ge1\) the existing \(50p\) Lipschitz bound is smaller than \(32\sqrt p\) here. The total positive binomial source weight is \((1+a/2)^4<3\) on the bracket, so the change in \(40C\) is at most \(96\sqrt p\le.0096\). This is below the absolute values of both exact source-bracket endpoints. Positive shell mixtures preserve these signs without any shell-wise tuning; their one common eligible tuner lies in the bracket by the independently proved projective uniqueness and opposite endpoint signs.

For the Q perturbation use the exact Gamma kernel at fixed \(a\) in that bracket. Its \(f_\nu(y)=(1+y^2)^{-\nu}\), \(\nu=2,3\), has height at most one and slope at most 6. Each shifted density changes by at most \(\sqrt{6p}\,(R/d)^{1/4}\), so the pair contributes at most \(5\sqrt p\,(R/d)^{1/4}\). The exact common \(\sqrt{R/d}\) weight gives \(d^{-3/4}\) after using \(R\le1\); \(F^4<5/2\), and \(\sum|q_n|n!=34/25<7/5\). Thus the physical derivative change is below \(4\sqrt p\), using \(\int d^{-3/4}dm\le16\) and \(8/(189\pi)<1/70\). The primitive interval shifts by \(p\) at each endpoint, changing its inner weight by at most \(2p\). Use \(2aF^3<2,\ n+1\le3\), and \(\int d^{-1/2}dm=\pi\); its physical change is below \(p\). In total \(\lvert Q(a,p)-Q(a,0)\rvert<4\sqrt p+p<1/1000\). This preserves the strict exact negative quadratic at the **common** tuner for every nonnegative smooth derivative mixture supported there. Normalizing the derivative mass first is harmless since both coefficients are linear in that mass.

## Continuity through the physical equality cusp and finite zero

For the fixed marker and source the physical response is continuous on both open sides of \(w=1\) by the exact radial damping. Continuity at equality requires a separate argument, since the plus primitive has a weak tail. In the separated physical \(b,L\) formula, \(S_w(b)=O(\sqrt b)\) at zero and \(O((1+b)^{-3/2})\) at infinity uniformly near \(w=1\), and the Gaussian-smoothed \(H,h\) are bounded for the smooth compact derivative and bounded primitive. For \(L\le1\), the derivative radial kernel is bounded by \(C|S_w|/(b\sqrt L)\); the primitive kernel by \(C|S_w|/\sqrt L\); both integrable. For \(L\ge1\) split the \(b\)-integration at \(L\): the derivative radial factor after that integration is \(O(L^{-2})\), so its limits are dominated. The minus primitive has its additional \(e^{-4wL}\) and is likewise dominated. The plus primitive coefficient has explicit \(1-w\); its remaining radial kernel after \(b\)-integration is \(O(1/L)\) on \(L\ge1\). Retaining the original \(e^{-(w-1)^2 L}\) gives a difference bounded by \(C|w-1|[1+|\log|w-1||]\to0\), and its value at equality is exactly zero. This establishes actual continuity through the physical cusp, not analytic continuation across it, and does not suppress the allowed logarithmic slope.

At the exact tuner, the native fair-ear expansion makes the small-ratio physical value \(w^2Q+O(w^3)<0\) for sufficiently small positive \(w\). At \(w\ge10^7\) [the explicit unrestricted large-ratio theorem](MIXED_EAR_DN_EXPLICIT_ACTUAL_LARGE_RATIO_POSITIVE_REMOTE_CHANNEL.md) gives strict positivity at the very same fixed source. Actual continuity, including the possible equality cusp as just proved, implies at least one finite positive-ratio zero between a negative value and a positive value. The quadratic sign, the positive far sign and this existence statement are distinct; neither the equality value nor the number or multiplicity of the intervening zeros is asserted.
