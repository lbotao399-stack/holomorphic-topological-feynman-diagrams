# Actual strict Gaussian DN monotonicity on the left collar of radius .003

At the original fixed reflected source a=−1, with \(\mathcal A=(96\sqrt\pi/5)xF_H\), the actual integrated observation derivative satisfies
\[
\mathcal A'(w)<-.24\qquad(.997\le w<1).
\]
This is a genuine finite-width sign independent of the renormalized J, and expands the previous small left derivative collar by more than two orders. It does **not** show the root near the interior of (.90137,.99987) to be unique. The remaining unresolved region is below .997; no right-side claim enters this estimate.

Put \(s=1-w\in(0,.003]\), \(t=\alpha b=s²b/w\), \(v=b/w\). Decompose the actual positive amplitude contributions as \(f_D,f_+\), and minus \(f_-=-|f_-|\), all including the original outer prefactor \(w^{-1}e^{-t}B_w\). The prior real minus sign on [.9,1] in MIXED_EAR_DN_GAUSSIAN_MINUS_ONE_IMPROVED_LEFT_ENDPOINT_COLLAR.md applies; no conditional pointwise sign across angles is assumed.

## Positive derivative budgets outside the plus core

**Gaussian.** Use fixed λ=L/v so the original minus phase is static \(e^{-4b\lambda}\). For \(Q=L/(L+d)\), the log slope of the positive Gaussian mean factor \(\sqrt Q\,e^{-Q\mu_\pm^2}\) is
\[
\beta_\pm=-(1-Q)/(2w)+Q(1-Q)\mu_\pm^2/w\mp2Q\mu_\pm\theta .
\]
On [.9,1], \(|\beta|<3,|\beta'|<4.6\), directly from \(Q'=-Q(1-Q)/w,\ |\mu|\le1,|\mu'|\le1\). The paired log slope derivative is its weighted β′ average plus the variance of β, so absolute value <14. At equality the reflected angular relative slope is \(Q[1/2-yR(y)-Q\mu_\pm²]-1/2\le0\), in notation of the earlier Gaussian product proof. Thus each reflected Gaussian whole factor contributes upper slope 14s. The prefactor \(w^{-1}v^{-1/2}\) is \(w^{-1/2}b^{-1/2}\), so its relative slope is cancelled from above by the actual \(B'_w/B_w\le1/(2w)\). The remaining positive radial slope is at most \(3sb(1+\lambda)\). Integrate with \(\int B_w<.991\), \(D<1.394\), and the true shape T upper: for b≤1 use \( \int F^4/\sqrt d<5.576\) and ∫(1+λ)^−4=1/3; for b≥1 use \(\int F^4=121/80\), \(\bar H≤1\), and Beta(1/2,7/2)<1. This gives
\[
\int f_D'\le s[37+4.6\log(1/s)]<.192
\]
on the stated collar, using \(\int_1^\infty e^{-s²b} db/b≤2\log(1/s)+1\). For explicit arithmetic the bracket before dividing by w≥.9 is \(14(1.394)(.991)+3[1.86(.991)+(121/80)(.452(2\log(1/s)+1)+1.2)]\).

**Negative primitive.** At fixed λ the Gaussian mean derivative of \(-h(\sqrt Q\mu_-)\) is nonnegative: its sign is that of \(\theta+(1-Q)\mu_-/(2w)\), whose endpoints as an affine function of 1−Q are θ and \([1-(1-w)\theta]/(2w)\), both ≥0. The integrated reflected minus magnitude is positive on this w-domain. Its internal common attenuation increases with w and its minus phase is static, so its only adverse derivative after rescaling for the magnitude is relative \((1+w)'/(1+w)-1/(2w)=-s/[2w(1+w)]\). For the full negative term then
\[
f_-'\le |f_-|[\,1/w+s/(2w(1+w))\,],
\]
dropping favorable \(B'_w\) and \(-\alpha'\). The b-dependent Pminus magnitude is bounded above by the plateau at w, which is <\(.495+.53s<.497\): use the true w=1 plateau upper, \(I_-(w,L)\ge I_-(1,L)\) and both negative, \(1+w≤2\), and \(e^{-4wL}-e^{-4L}\le4sL e^{-3.988L}\) with \(|I_-(1,L)|<.586\). Combining true B mass and prefactor gives \(\int f_-'<.5\).

## Plus derivative: certified core decrease and true adverse tail

At fixed b the positive plus ear is \(P_+=s\int K_Pe^{-s²L}\,m(L)dL\), with \(m(L)=\int F^3h(\sqrt Q\mu_+)d\theta/\sqrt L>0\). It decreases in L, since \(h(x)/x\) and \((L+d)^{-1/2}\) each decrease as required, and θ integration preserves this. The measure proportional to \(K_PdL\) has first moment v/2. Multiplying it by the positive decreasing \(e^{-s²L}m(L)\) only lowers its normalized first moment (Chebyshev covariance inequality). Moreover \(\partial_w\log m≤1/w\) at fixed L, from \(x H(x)≤h(x)\) and \(\mu_+\ge w\theta\). Therefore, retaining the true correlated \(B'/B≤1/(2w)\) and dropping favorable \(K_P'\),
\[
 f_+' \le \frac{f_+}{s}[-A_0+R t],\qquad A_0=1-\frac{s}{2w}\ge.998,\quad R=2+1/w<3.004.
\]
This is an actual signed finite-b upper that keeps b-dependence; in particular do not drop the positive tail.

**Negative core:** choose \(32\le b\le w/(4s²)\), so \(t≤1/4\) and bracket is negative. Exact angular smoothing loss relative to h(μ+) is at most .508 in the integrated primitive \(P_+/s\): at w=1 use the earlier exact unweighted \(-G_h<.502\), and the change is ≤\(2s\int F^3\int L^{-1/2}(1-r_L)dL\le2s\), since \(r_L=\sqrt{L/(L+d)}\), \(\int L^{-1/2}(1-r_L)dL=2\sqrt d\), \(\int F^3\sqrt d=19\pi/128\), and \(\mu_+\le1\). The reference unsmoothed part is ≥\(H_+(w)K_0\sqrt v(1-t/5)\) by \(e^{-s²L}\ge1-s²L\) and the exact normalized first L moment v/5 under \(L^{-1/2}K_P\). Here \(H_+(w)K_0>.9\) from \(h(1)>.74\) and s≤.003. Thus \(P_+/s>.76\sqrt b\) on this core.

The actual correlated shape satisfies \(\sqrt b B\ge .451/b-3b^{-7/4}-1.625b^{-2}\) there by the exact active lower and improved absolute fair mixed tail. The lower RHS is positive for b≥32. In the core lower integral of the *magnitude* use true \(e^{-t}(A_0-Rt)\), which is positive and ≤1: the main term obeys \(e^{-t}(A_0-Rt)\ge A_0-(A_0+R)t\), and subtract both shape errors at full unit weight. Since the lower t endpoint is 32s²/w, log of upper/lower is \(\log(w/(128s²))>6.76\), and integrated shape errors cost below .35. The core's signed derivative is therefore
\[
\int_{\rm core} f_+'<-.76\big[.451(.998\cdot6.76-1.001)-.35\big]<-1.703 .
\]

**Adverse plus tail:** positive upper can enter only at \(t>\tau=.998/3.004\in(.331,1/3)\). There \(b>36000\), hence \(\sqrt b B<.455/b\) by the same true T cap. Drop smoothing and attenuation in the **inner** plus integral for an upper: \(P_+/s\le(15/16)K_0\sqrt v\). Combining it with outer damping and the actual tail derivative factor, the positive tail is at most
\[
.432\big[3.004e^{-\tau}-.998 E_1(\tau)\big]
<.432[3.004(.719)-.998(.4)]<.761.
\]
Here \(.455(15/16)K_0/w^{3/2}<.432\), \(e^{-\tau}<.719\), and \(E_1(\tau)>e^{-1}\log3>.4\). All b outside the core but below the tail threshold have nonpositive derivative by the same relative bound, so can be omitted **only** for an upper.

Finally \(.192+.5+.761-1.703=-.250<-.24\). This is a directional analytic comparison of all original sectors at finite w; it does not use a sampled derivative, the finite-part J, or any extra root claim. In the wider unresolved interval below .997 the plus-core logarithmic budget decreases while the Gaussian O(s log) and true positive passive tail increase; the same numerical inequalities no longer certify a sign. A proof there needs more paired correlation or sharper Gaussian and physical mixed mass, not a termwise monotonicity assertion.