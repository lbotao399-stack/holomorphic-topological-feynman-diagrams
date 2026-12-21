# Finite observation brackets for actual reflected Gaussian DN roots

Use the same fixed dimensionless Gaussian derivative \(H(p)=e^{-p^2}\), anchored primitive, common physical orientation, and reflected source \(a=-b_s\) as in MIXED_EAR_DN_GAUSSIAN_SOURCE_ROOT_ESCAPES_TO_INFINITY.md. (The subscript on \(b_s\) distinguishes source magnitude from the native shape variable.) The following complete physical signs hold:
- At \(w=1\), the actual response is strictly positive for every \(b_s\in[.562,.568]\), and strictly negative at \(b_s=1\).
- At \(w=3/2\), the actual response is strictly negative for every \(b_s\in[.5647,.5649]\), a closed interval containing the exact far threshold \(b_\infty\).
- For \(0\le b_s\le1\) the actual response is strictly positive at all \(0<w\le1/100\).

Thus one actual observation zero at \(a=-1\) is in \((1/100,1)\). For every fixed reflected source in the second closed collar, there is a bounded actual observation zero in \((1,3/2)\). In particular, for the nearby sources below \(b_\infty\) with a second escaping root, this locates a bounded root in a fixed explicit interval, disjoint from the large-width simple branch. These signs concern actual values, not the equality log cusp coefficient; no count within either finite bracket is asserted.

## Positive native shape and monotone integrated ear

Normalize \(\mathcal A=(96\sqrt\pi/5)xF_H\), use \(v=b/w\) for the native shape and \(L\) for the positive old active scale. In the proved physical kernel of MIXED_EAR_DN_ZERO_SOURCE_AND_GAUSSIAN_UNIFORM_SOURCE_INTERVAL.md, write
\[
\mathcal A(w,a)=\int_0^\infty \mathcal B_w(wv)e^{-(1-w)^2v}\,U_w(v;a)\,dv,
\quad U_w(v;a)=D^\flat_w(v;a)-P^\flat_w(v;a),
\]
where with \(\delta=1-w\),
\[
D^\flat_w(v;a)=v^{-1}\int_0^\infty \frac{e^{-\delta^2L}}{(1+L/v)^5}
   \frac{D_w(L)}{\sqrt L}\,dL,\qquad
P^\flat_w(v;a)=\int_0^\infty \frac{e^{-\delta^2L}}{(1+L/v)^4}
  \frac{P_w(L)}{\sqrt L}\,dL .
\]
For the reflected source \(F_\theta=1+b_s(\theta-1/2)\) increases in \(\theta\). At \(w\ge1\), pair \(\theta,1-\theta\) in the negative ray: the means sum to \(1-w\le0\), the smaller mean is weighted by the larger \(F_\theta^3\), and the Gaussian primitive with the same variance is odd and strictly increasing. Thus the angular integral of that ray is nonpositive. The positive ray has nonnegative mean but its coefficient \(1-w\) is nonpositive. Multiplying by \(a<0\) gives \(P_w(L)>0\) on the cases used here. Also \(D_w(L)/\sqrt L\) is decreasing in \(L\): on each angle the derivative factors are \((L+d)^{-1/2}\exp[-L\mu_\pm^2/(L+d)]\), and the minus term has further \(e^{-4wL}\). Rescale \(L=v\lambda\) in \(D^\flat\) to see it decreases with \(v\); \(P^\flat\) increases by its positive \(L\)-integrand. Therefore \(U_w\) is strictly decreasing in \(v\), and its endpoints bound the whole bin. The true native shape is strictly positive by the all-even moment ordering of MIXED_EAR_DN_ZERO_SHELL_EQUALITY_TWO_MOMENT.md, so no untracked signed product is dropped.

## Directed finite cover and independent physical tails

Run `node MIXED_EAR_DN_GAUSSIAN_BOUNDED_ROOT_SIGNS_REPLAY.js eqnear`, `... eqone`, and `... finite`. All three use the actual correlated native pin factor. Their finite cut is \(0\le b\le14\) in the shape variable, \(0\le L\le64\), with an explicit radial tail for every required bound. The script's complete output is normalized in \(\mathcal A\), not \(xF_H\) and not the near-origin equality normalization using \(96\pi/5\).

For the shape, expand the folded cosh into nonnegative Poisson weights \(\gamma_n(b)=e^{-2b}(2b)^{2n}/(2n)!\), retaining \(0\le n\le22\). The bare coefficient \(E_Ac_A^{2n}-E_Mc_M^{2n}\) is nonnegative by the proved phase ordering. For the pin contribution \(E[c_M^{2n}(1-\Phi(wbu))]\), use the exact covariance-pin polynomial in \(X\) from MIXED_EAR_DN_EXACT_COVARIANCE_WEIGHTED_PIN_LAPLACE.md, with its exact positive Bernstein certificate and nonnegative exact rational bin masses in \(\sqrt X\) through order 22. The conditional deficit is the monotone positive scalar \(\delta(z)=E_T[1-e^{-zT}],\ T\sim{\rm BetaPrime}(3/2,1/2)\). Bin it in \(z\in[0,21]\). In its scalar integral, set \(T=s^2\) on \(s\le1\) and \(T=s^{-2}\) on the other half to get respective densities \((4/\pi)s^2/(1+s^2)^2\) and \((4/\pi)/(1+s^2)^2\) on \(0\le s\le1\). Each density factor and deficit factor are bounded at their proper opposite endpoints, with no unverified independence of physical \(V,z\). The complete discarded shape series is at most twice the first missing Poisson weight divided by \(1-2b/(47)\), since its coefficient is \(\Delta_n+E[c_M^{2n}\delta]\le2\). Poisson term extrema on a shape bin use both endpoints and its one possible internal mode.

For each ear bin use \(\theta=t^2/(1+t^2)\) and its reflection on \(0\le t\le1\). With \(r=t/(1+t^2)\), the angular Gaussian weight becomes \(2r/[(1+t^2)\sqrt{r^2+L}]\), and the common Gaussian exponent factor \(L/(L+d)=1-r^2/(r^2+L)\). The ratio \(r/\sqrt{r^2+L}\) is monotone increasing in \(t\) and decreasing in \(L\), with the one indeterminate corner boxed in \([0,1]\). The primitive uses
\[
\frac{\bar h_L(\mu)}{\sqrt L}=\frac{\mu}{\sqrt{L+d}}\int_0^1 e^{-L\mu^2 q^2/(L+d)}\,dq ,
\]
an ordinary alternating series in \(L\mu^2/(L+d)\le9/4\) with its factorial remainder. The derivative and primitive ear weights are interval-boxed with their original signs. In each \(L\) bin the factors with powers 5 and 4 in \(1+L/v\) are integrated exactly; only the exponential and ear terms use endpoint interval enclosures. The explicit \(L>64\) bounds use \(D_w/\sqrt L\le16/\sqrt L\) and the two primitive radial attenuations \(e^{-\delta^2 L}\), \(e^{-(4w+\delta^2)L}\) with \(|\bar h|\le1\). For \(w=1\) the unattenuated primitive factor vanishes exactly. The \(\pi\) interval can be checked by the elementary Machin arctangent series. Rounded interval padding is explicit throughout: the exponential alternates at \(x/64\le3/4\) and is squared six times, giving relative error much smaller than \(10^{-10}\) for its use in Poisson weights and absolute error below \(2\cdot10^{-12}\) for the scalar and ear exponentials. For \(x\ge48\) the exponential is already smaller than that allowance. Square-root endpoint bounds are checked after padding. All interval operations use an absolute outward allowance at bounded intermediate arguments; finite positive pin bin masses use exact BigInt antiderivatives before directed conversion, and the outer \(L\)-sums and closed tail comparisons have additional guards. No sampled scalar is treated as a whole-bin result.

For \(b>14\), the complete shape upper tail is bounded by
\[
.92/\sqrt{14}+.044/14^{5/2}+.28/14+.39/14^{3/2}.
\]
Indeed the active folded upper is \(.46 b^{-3/2}+.11 b^{-7/2}\) by the two active Beta endpoint dominations; the mixed absolute adverse addition to its upper is at most one half times the mixed fair CDF Laplace bound \(.56 b^{-2}+1.17 b^{-5/2}\), using \(\max(0,-\Phi)<1/2\). Multiplying this complete shape tail by the upper \(P^\flat(\infty)\) bounds the omitted negative portion of the equality lower proof. For the equality upper at \(b_s=1\), use a stronger fact: the bare shape tail alone is \(> .18\). The active lower follows by retaining its low-rate endpoint and using \((1-r/4)^{5/2}\ge1-5r/8\) on \(0\le r\le4\), extending the negative lower beyond 4 under the Gaussian Laplace weight. This gives an integrated active lower \(\frac8{5\sqrt\pi}14^{-1/2}(1-\frac5{16\cdot14})\). The unpinned mixed tail upper is \(.56/14+.78/14^{3/2}\). Their difference \(>.18\) is checked rationally in the replay, and the positive physical pin deficit can only help the lower. Since \(U_w\) decreases, these bounds include the actual signed tail, not just its pointwise cutoff shape.

The checker reports normalized full bounds \(>.0068\) for the equality positive collar, \(<-.0033\) for the reflected equality \(b_s=1\), and \(<-.0004\) at \(w=3/2\) for the narrow collar (where the decreasing ear is already negative at the tail start, so the whole residual tail is dropped only for the upper bound). The exact quartic signs at \(5647/10000\) and \(5649/10000\) certify inclusion of \(b_\infty\) independently.

## Exact positive endpoint at \(w=1/100\)

For \(0<w\le1/100\) and \(0\le b_s\le1\), show that the full primitive angular bracket before multiplication by \(a=-b_s\) is strictly positive. In the plus term restrict \(\theta\in[1/4,1/2]\). There \(F_\theta\ge3/4\), \(\mu_+\ge1/2\), and the primitive expression integrated over \(s\in[0,1/2]\) is at least \((3/8)\sqrt{L/(L+1/4)}\) because \(e^{-1/4}>3/4\). The positive bracket contribution is \(>\frac1{30}\sqrt{L/(L+1/4)}\) including the factor \(1-w\). A negative mean is possible only when \(\theta>1/(1+w)\), where \(|\mu_-|\le w,\ \theta\ge1/2\), and \(\int_{\theta>1/(1+w)}d^{-1/2}d\theta\le3\sqrt w\). For \(L\le1/4\), use \(|\bar h_L(\mu_-)|\le w\sqrt{L/d}\), \(F^3\le27/8\), \(1+w\le101/100\) and simply \(e^{-4wL}\le1\); the negative cost is \(<(1/30)\sqrt L\), less than the plus lower. For \(L\ge1/4\) use \(|\bar h_L|\le w\), negative angular measure \(\le w\); the cost is \(<1/60\), whereas the positive lower exceeds \(1/60\). Thus the physical primitive \(P_w\le0\) throughout this regime (zero only when the signed source is zero), and both the positive derivative and positive native shape give strict physical positivity. Combining this exact endpoint with the directed sign at equality gives the stated \((1/100,1)\) bracket at \(a=-1\).
