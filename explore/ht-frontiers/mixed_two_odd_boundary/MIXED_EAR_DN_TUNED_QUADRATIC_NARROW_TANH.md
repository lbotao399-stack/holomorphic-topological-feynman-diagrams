# Narrow pointwise tanh: unique cusp tuner and negative quadratic

For the same two competing physical DN labels and common oriented observable, there is a unique exact cusp tuner with \(|\gamma|<2\) for all sufficiently small positive \(B/x\). It lies in \(-51/100<\gamma<-47/100\), in particular strictly within the previously used \(|\gamma|\le1\) source range. At this tuner the quadratic is strictly negative and is asymptotically linear in \(B/x\) with a strictly negative coefficient. This is complementary to the broad-marker scale 32 result. No finite small-B onset, intermediate-B range, integrated old0 theorem, or all-ratio sign is claimed here.

## Narrow limit and unique root

Write \(a=-\gamma\), \(\delta=B/x\), \(F=1+a(1/2-\theta)\), and \(k=r(1-\theta)/\theta\). Fix interior \(\theta,r,t\). The scaled Gaussian average of \(h_B\) tends to \(f(\theta)=\mathrm{erf}\sqrt{tk}\) by odd saturation. The scaled derivative average tends to
\[
\lim_{\delta\downarrow0}\frac{\overline H_B}{\delta}
 =\frac{2}{\sqrt\pi}\sqrt{\frac{tr}{\theta(1-\theta)}}e^{-tk}
 =-2\theta f'(\theta).
\]
Indeed in the Gaussian variable the scaled squared-sech is an approximate identity of mass 2; its mean is bounded uniformly by \(2\sqrt{tr/(\pi\theta(1-\theta))}\) using the supremum of the Gaussian conditional density. For the primitive the bound after scaling is 1. These bounds are integrable against both Beta and Gamma radial laws (and all the polynomial factors). Since the source dependence of \(Q_0\) is polynomial, convergence is uniform, including its gamma derivatives, for \(\gamma\in[-2,2]\). The actual sourced formula has the same polynomial coefficients by the compensated source construction; in particular the coefficient identities verified on \([-1,1]\) extend by polynomial equality. The resulting tuner here is interior to \([-1,1]\) anyway.

Integration by parts in \(\theta\) shows that the scaled limiting split contribution is the integral of
\[
2F^3[1-a(5\theta-1/2+t)]\,f(\theta).
\]
There is no boundary term since \(\theta f(\theta)=0\) at both endpoints. Under the cusp exponential law, \(\mathbb E f=\sqrt{k/(1+k)}\) and \(\mathbb Et f=(1+[2(1+k)]^{-1})\mathbb E f\), obtained by differentiating the elementary Laplace transform of erf. This gives the exact signed integrand used in replay.

For uniqueness, an equivalent exponential integration **before** the theta integration by parts gives the integrand \(W F^3(1-a H)\) with
\[
W=\frac{\sqrt{r/(\theta(1-\theta))}}{(1+k)^{3/2}},
\qquad H=5/2-2\theta+2(1-\theta)k.
\]
Under the beta-\(r\) law tilted by \(W\), the conditional \(k\)-density at fixed \(\theta\) is proportional to \((1-k/\alpha)^{9/2}(1+k)^{-3/2}\) on \((0,\alpha)\), where \(\alpha=(1-\theta)/\theta\). For larger \(\alpha\) the ratio of these densities is increasing in \(k\), with added right tail, so the conditional mean of \(k\) increases with \(\alpha\). Therefore the conditional mean of \(H\) decreases with \(\theta\). In the probability measure additionally tilted by \(F^3\), the normalized cusp is \(1-a\mathbb E_a H\). Its derivative equals \(-\mathbb E_a H-3a\,\mathrm{Cov}_a(H,(1/2-\theta)/F)\), strictly negative for \(0\le a<2\) because the conditional mean of \(H\) and the other covariance factor both decrease in \(\theta\), and \(H>1/2\). At \(a=0\) the cusp is positive and at \(a=2\) strictly negative (directly \(1-2H<0\) almost everywhere). For \(\gamma\ge0\) both terms of the original cusp integrand are nonnegative and one is strictly positive, including all finite \(B/x>0\). The unique limiting root is simple. Compact uniform convergence and uniform derivative convergence near it consequently give existence and uniqueness for all sufficiently small positive \(B/x\).

## Directed quadratic sign in the limiting tuner bracket

For the quadratic, the radial law is Gamma\((1/2,1)\), and for integer \(p\ge0\)
\[
J_p(k)=\mathbb E[t^p \mathrm{erf}\sqrt{kt}]
       =\frac{2p!}{\pi}I_{p+1}(\sqrt{k}),\quad
I_n(y)=\int_0^y(1+u^2)^{-n}du .
\]
This follows by differentiating in \(k\) and starting with zero at \(k=0\). Use the theta integration-by-parts formula above with the weights \(t^p\). After dropping common strictly positive normalizations, the limiting quadratic integrand is
\[
(1-r)^5F^3\left[\frac{13}{25}(1-r)\{L I_3-3a I_4\}
 -\frac{21}{25}\{L I_2-2a I_3\}\right],\qquad L=1-a(5\theta-1/2),
\]
in the uniform \((\theta,y)\) square with \(y=\sqrt r\); here \(I_j\) is evaluated at \(\sqrt{k}\). The limiting normalized cusp integrand, again omitting a strictly positive factor, is \((1-r)^{9/2}F^3\sqrt v[1-a(5\theta+1/2+(1-v)/2)]\), \(v=k/(1+k)\).

The exact companion BigInt replay encloses these integrals by 256×256 rectangular intervals with outward-rounded dyadic arithmetic. The monotone \(v\) reaches its cell extremizers at opposite corners. \(I_j\) is monotone, and its elementary endpoint recurrence starts at arctan. Arctan uses half angle/reciprocal transformations and an alternating remainder. The numerical-looking outputs are displays only; the strict inequalities are tested on exact integer interval endpoints. Replay directed cusp intervals at \(a=47/100,51/100\) are contained in \([0.00186,0.00690]\), \([-0.00741,-0.00195]\). For the four consecutive length-0.01 subintervals covering the bracket, the signed upper endpoints are respectively below \(-0.00559,-0.00495,-0.00431,-0.00367\) in the auxiliary common positive normalization. Thus the limiting quadratic is uniformly negative over the certified tuner bracket. Uniform convergence transfers that sign to the finite physical tuner, and convergence of the tuner gives the strictly negative limiting coefficient of \(B/x\).

Replay: save the companion JavaScript text and run with Node.js; no imports, network, special privileges, or floating arithmetic in certificate assertions. This only certifies the narrow limiting sign plus analytic transfer to a sufficiently narrow finite marker, not any numerical onset.
