# Exact far coefficient for the actual fixed a=−1 Gaussian DN observable

**Result.** In the original physical normalization \(\mathcal A=(96\sqrt\pi/5)xF_H\), with the fixed reflected Gaussian source \(a=-1\),
\[
 c_R=\lim_{w\to\infty}w^2\mathcal A(w)=-\frac{1283\pi}{17920}.
\]
Together with the previously established differentiable endpoint limit this also gives \(\lim_{w\to\infty}w^3\mathcal A'(w)=1283\pi/8960\). This is the actual far-width asymptote, not an equality finite part and not obtained by physical width inversion. All linked source weights are unchanged.

## 1. Exact angular primitive cancellation

Use the actual far compactification in [the exact far-width compactification](../../certificates/ht-dn-minus-one-full-positive-width-root/FAR_COMPACTIFICATION.md): \(t=1/w,\ b=tz,\ L=t^2y\). The previously justified dominated \(t\downarrow0\) limit has damping \(e^{-z-y}\), scalar shape \(R_0(z)\), and the \(y\)-kernels \(K_D=z^4/(z+y)^5,\ K_P=z^4/(z+y)^4\). For \(\theta\in(0,1)\), the rescaled angular means are \(\pm\theta\) at \(t=0\), \(d=\theta(1-\theta)\), \(F=1/2+\theta\). The actual angular pieces after \(d\theta/\sqrt d\) are
\[
 D=F^4e^{-y\theta^2/d},\qquad P_{\mathrm{added}}=-2F^3\theta\int_0^1 e^{-y\theta^2r^2/d}dr .
\]
The second expression already includes its physical sign; it multiplies \(K_P\), not \(K_D\). Set \(s=\sqrt{\theta/(1-\theta)}\), \(F(s)=3/2-(1+s^2)^{-1}\). Then \(d\theta/\sqrt d=2\,ds/(1+s^2)\) and \(F'(s)=2s/(1+s^2)^2\). The integrated \(P_{\mathrm{added}}\) is
\[
 -2\int_0^\infty F(s)^3 F'(s)\int_0^s e^{-yr^2}dr\,ds
 =-\frac12\int_0^\infty \big[(3/2)^4-F(s)^4\big]e^{-ys^2}\,ds .
\]
The \(D\)-term becomes \(2F(s)^4(1+s^2)^{-1}e^{-ys^2}\,ds\). These rewritings use Tonelli on the two separately signed parts; their absolute integrals are finite by the compactification bounds or directly from the y kernel masses.

For fixed \(z,s>0\), \(-\partial_yK_P=4K_D\). Let \(a_s=1+s^2\); integration by parts gives
\[
 \int_0^\infty e^{-a_s y}K_D\,dy
 =\tfrac14\left[1-a_s\int_0^\infty e^{-a_s y}K_P\,dy\right].
\]
After adding P, **all** \(F(s)^4\) terms still inside the y integral cancel. Only a boundary term \(F(s)^4/[2(1+s^2)]\) and the remaining \(-(3/2)^4/2\) times the \(K_P\) integral survive. Because \(\int_0^\infty F(s)^4/(1+s^2)\,ds=227\pi/256\) (put \(s=\tan v\) and average \((1-\frac12\cos2v)^4\)), and \(\int_0^\infty e^{-ys^2}ds=\sqrt\pi/(2\sqrt y)\), this produces
\[
 c_R=\frac{227\pi}{512}\mathbb E R_0(Z)
      -\frac{81\pi}{64}\mathbb E\!\left[R_0(Z)\sqrt{\frac{Z}{Z+G_4}}\right],
\]
with independent \(Z\sim\mathrm{Exp}(1)\), \(G_4\sim\mathrm{Gamma}(4,1)\). The last step follows from \(K_P=\mathbb E e^{-yG_4/z}\) followed by the \(y^{-1/2}\) Gamma integral.

## 2. Elementary exact evaluation

The exact zero-mode pin is \(R_0(z)=\int_0^1 \rho_0(X)\mathbb E_T[1-e^{-zXT}]\,dX\), with \(\rho_0=(12/5)(1-X)^2(1+X)\), total mass 1, and \(T\) the original \(\mathrm{BetaPrime}(3/2,1/2)\) variable. The published scalar transform is \(S_1(r)=\mathbb E(1+r^2T)^{-1}=(1+r)^{-2}\). For the first expectation integrate \(Z\) and set \(x=\sqrt X\), obtaining
\[
 \mathbb E R_0(Z)=1-\tfrac{24}{5}\int_0^1 x(1-x)^2(1+x^2)\,dx=13/25 .
\]

Set \(v=Z/(Z+G_4)\). Then \(v\sim\mathrm{Beta}(1,4)\), independent of \(Z+G_4\sim\mathrm{Gamma}(5,1)\). Conditionally \(Z=v(Z+G_4)\); integrating the total Gamma first yields the pin \(1-S_5(\sqrt{vX})\) with \(S_m(r)=\mathbb E(1+r^2T)^{-m}\). Differentiating under the probability integral gives \(S_{m+1}=S_m+rS'_m/(2m)\) and therefore
\[
 S_5(r)=\frac{64+69r+30r^2+5r^3}{64(1+r)^6}.
\]
With \(x=\sqrt X\), \(s=\sqrt v\), the two polynomial weights in the weighted expectation are
\[
 w(x)=\tfrac{24}{5}(x-x^3-x^5+x^7),\qquad
 g(s)=8(s^2-3s^4+3s^6-s^8).
\]
The \(x\) powers are odd and \(s\) powers even. For unequal nonnegative integers \(a,b\),
\[
 \int_{[0,1]^2}x^a s^b f(xs)\,dx\,ds
   =\int_0^1 f(r)\frac{r^b-r^a}{a-b}\,dr .
\]
Hence the second expectation is \(\int_0^1 P(r)[1-S_5(r)]dr\) where
\[
 P(r)=\frac{3072}{175}r-\frac{2048}{25}r^2+\frac{3072}{25}r^3
      -\frac{1024}{5}r^5+\frac{6144}{25}r^6-\frac{3072}{25}r^7+\frac{4096}{175}r^8 .
\]
Its total integral is \(128/315\). To audit the nontrivial part, put \(u=1+r\). The ascending coefficient vector of the numerator of \(P(u-1)S_5(u-1)\) **after** factoring out the denominator \(u^6\) is
\[
 \left(4096/35,-139264/175,284672/175,-239616/175,73728/175,
       0,-384/25,15744/175,-22992/175,12896/175,-656/35,64/35\right).
\]
In particular its u^5 coefficient vanishes: there is no \(\log 2\) contribution. Termwise integration of \(u^{j-6}\) from 1 to 2 gives \(88/525\). Thus
\[
 \mathbb E\left[R_0(Z)\sqrt{Z/(Z+G_4)}\right]=128/315-88/525=376/1575 .
\]
Finally \(227(13/25)/512-81(376/1575)/64=-1283/17920\), which proves the claim.

The recurrence, product polynomial, vanishing logarithmic coefficient and two expectation values were independently replayed in exact rational arithmetic. No data from a full-width replay, floating-point sign test, or arbitrary mixture enters the equality. The prior left/far derivative and pole theorem has separate scope and proof in [the actual signed derivative and elasticity-pole proof](DN_FIXED_SIGNED_SOURCE_ELASTICITY_POLE.md).
