# Positive remote-limit response for every ratio \(w\ge\sqrt3\)

For the actual compensated equal-chord DN labels and the uniquely tuned distant marker family, every fixed \(w\ge\sqrt3\) has \(G(w)=\lim_{P\to\infty}P^2xF_P(w)>0\). The same result holds with the \(M_2\) scaling for arbitrary sufficiently remote nonnegative derivative support, at each fixed ratio. Uniform positivity for the actual finite markers follows on each fixed compact ratio interval in \([\sqrt3,\infty)\), once the distance is sufficiently large depending on the interval. There is no assertion simultaneously over unbounded observation ratios for one finite marker.

Start from [the exact fixed-ratio limit](MIXED_EAR_DN_TRANSLATED_ODD_MARKER_EQUALITY_VALUE_SCALE.md). Set \(\alpha=(w-1)^2/w\), \(u=w/z>0\), \(k=2/w-2w/3\), \(r=4Q\) or \(4(1-Q)\) fairly in the active shape, and \(v=4V\) or \(4(1-V)\) fairly in the actual mixed shape. Frullani and ordinary Laplace integration give, with \(A=35/1024\),
\[
G(w)/A
=E_M[\log(\alpha+v+u)+(k+2u)/(\alpha+v+u)-2ku/(\alpha+v+u)^2]
-E_A[\log(\alpha+r)+k/(\alpha+r)].
\]
In this range \(\alpha\ge4/\sqrt3-2>0\), so all inverse terms are absolutely integrable; the positive pin marginal moment of any order below \(1/2\) ensures integrable logs. For \(w\ge\sqrt3\), \(k\le0\). Therefore replacing \(u\) by zero in the mixed expression decreases it strictly: the log and the \(k/s\) term increase with \(s\), and the remaining two terms involving \(u\) are nonnegative. This comparison is pointwise and does not assume native covariance–scale independence.

It remains to check that the two active-vs-mixed bare differences are already positive. Put \(\lambda=2+\alpha=w+1/w\), \(y=4/\lambda^2\le3/4\), and let \(c_A=1-2Q, c_M=1-2V\). The exact active Beta and native rational covariance moments give
\[
\Delta_1=E_A c_A^2-E_M c_M^2=13/100,\qquad
E_A c_A^4=13/80,\qquad E_M c_M^4=181/2800.
\]
Every higher mixed even moment is at most \(181/2800\), while every active even moment is nonnegative. The fair inverse-rate series therefore yields the strict comparison
\[
E_A(1/(\alpha+r))-E_M(1/(\alpha+v))
\ge\lambda^{-1}\left[\Delta_1 y+(13/80-181/2800)y^2-\frac{181}{2800}\frac{y^3}{1-y}\right]
\ge \lambda^{-1}y\left[\frac{13}{100}+\left(\frac{13}{80}-4\frac{181}{2800}\right)y\right]>0 .
\]
The last affine bracket is positive throughout \(0<y\le3/4\) by its endpoint values. The bare mixed-minus-active log difference has \(\lambda\) derivative equal to the negative inverse difference and tends to zero as \(\lambda\to\infty\); hence this log difference is also strictly positive. Since \(k\le0\), both terms enter \(G/A\) with positive or zero sign. This is a uniform analytic comparison of finite-ratio limits, using no interval boxes or extrapolation from isolated widths. The exact mixed fourth moment is obtained by the same native \(p_0,\ldots,p_4\) rational replay used for the equality value.

The original coarea proof of the fixed-ratio limit is uniform on compact ratio intervals bounded away from zero (use bounded shifts, uniform positive Gaussian-tail constants, and the compact old-shape estimates); hence compact brightness transfers to actual finite profiles. It does not justify swapping the unbounded \(w\) and remote-support limits.


## Uniform positivity for arbitrarily large actual observation ratios

The preceding compact-only transfer can be strengthened: there is a sufficiently distant lower support edge such that the actual uniquely tuned physical response is positive **simultaneously for every \(w\ge\sqrt3\)**. Distance is not quantified. This uses two separate simultaneous rescalings of the original physical kernel, not an unsupported exchange of the remote and large-ratio limits.

It suffices to prove each unit threshold response positive for all sufficiently large \(p,w\) uniformly with source \(a\to2\). A nonnegative derivative profile mixes these actual unit threshold responses with the same physical source; its exact tuner tends uniformly to 2 by the remote-support theorem. Assume contrary sequences \(p,w\to\infty\), \(a\to2\), with nonpositive actual values. Pass to a subsequence \(p/w\to\zeta\in[0,\infty]\). Use the separated physical kernel, exact \(b=\beta/w\), \(S_w(\beta/w)\to S_\infty(\beta)=1-E\Phi(\beta/z)>0\), which has uniform \(O(\sqrt\beta)\) at zero and absolute bound 2. This follows from the exact pin deficit and bounded passive phase rates.

If \(\zeta<\infty\), set \(L=\ell/w^2\). Then \(t=(\beta+\ell)/w^2\), \(\mu_\pm/w\to\pm\theta\), and Gaussian variance in the rescaled marker is \(\theta(1-\theta)/\ell\). Under \(w\,\bar H_L\) the two unit threshold density contributions at \(\pm p/w\) converge to the pair of positive Gaussian densities at \(\pm\zeta\). The smoothed primitive converges to the Gaussian-smoothed odd unit step at \(\pm\zeta\), hence its value at \(+\theta\) is strictly positive for interior splits and that at \(-\theta\) is its negative. Denote these limits at \(+\theta\) by \(H_\zeta\) and \(h_\zeta\). The two ear phases tend to one, so
\[
w[D_w(L)-tP_w(L)]\to\int_0^1[F_\theta^4 H_\zeta+2a(\beta+\ell)F_\theta^3 h_\zeta]\,d\theta\quad(a=2),
\]
strictly positive. The separated radial differential, multiplied by \(w\), becomes \(\beta^4\,d\beta\,d\ell/[\sqrt\ell(\beta+\ell)^5]\); damping tends to \(e^{-\beta-\ell}\) and is bounded by \(e^{-(\beta+\ell)/4}\) for \(w\ge2\). For dominance the derivative convolution \(w\bar H_L\) is bounded by \(2\sqrt{\ell/(\pi d)}\), \(d=\theta(1-\theta)\), and the primitive by 1. The derivative radial ratio is at most \(1/\beta\), and the primitive ratio with \(\beta+\ell\) at most 1. These estimates integrate the angular endpoint factor \(d^{-1/2}\) and the radial zero using \(S_w=O(\sqrt\beta)\). Hence \(w^2 xF_p(w)\) tends to a strictly positive full integral, contradiction.

If \(\zeta=\infty\), set \(L=z_0/p^2,\ \epsilon=w/p\to0\). Then \(t=(\beta+\epsilon^2 z_0)/w^2\), and the radial differential multiplied by \(p\) is \(\beta^4\,d\beta\,dz_0/[\sqrt{z_0}(\beta+\epsilon^2 z_0)^5]\). The damping tends to \(e^{-\beta}\). The paired threshold Gaussian formula with \(g=\sqrt{z_0/(\pi d)}e^{-z_0/d}\) gives \(p\bar H_L(\mu_\pm)\to2g\), \((p/w)\bar h_L(\mu_\pm)\to\pm2\theta g\). Consequently
\[
p[D_w(L)-tP_w(L)]\to\int_0^1[2F_\theta^4 g+4a\beta\theta F_\theta^3 g]\,d\theta\quad(a=2),
\]
again strictly positive. The same Gaussian threshold bound \(C\sqrt{z_0/d}e^{-z_0/(16d)}\) applies to both scaled convolutions (the primitive has a bounded extra factor \(|\mu_\pm|/w\)); the source and phase factors are bounded. The \(\beta\) damping is bounded by \(e^{-\beta/4}\) and the derivative/primitive radial ratios by \(1/\beta\) and 1. Thus \(p^2 xF_p(w)\) tends to a positive full integral, contradiction in the second regime.

The two contradictions give uniform shell positivity for \(p\ge P_0,w\ge W_0\), for any sources tending uniformly to 2 with the lower support edge. The compact transfer earlier covers the remaining \([\sqrt3,W_0]\), uniformly in such sources near 2. Integrating the strict shell successes against the chosen nonzero nonnegative exterior derivative proves the claimed simultaneous physical sign. Strict finiteness follows from the same exact physical shape and Gaussian bounds; the signed integrals for each shell are absolutely dominated by an integrable probability mass envelope before the superposition. No upper support assumption is used.
