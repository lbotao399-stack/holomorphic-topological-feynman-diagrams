# All-order connection recurrence and certified origin-to-one continuation

This note concerns only the symmetric angular shape deformation of the mixed four-cycle K5 period. Put \(\delta=t^2\), \(h=(5+\delta+\sqrt{\delta^2+6\delta+25})/2\), \(s=\sqrt h\) with \(h(0)=5,\ s(0)=\sqrt5\). Write \(E(\delta)=G(\delta)+H(\delta)\log\delta\) for the summed even angular fiber. The shared parity subtraction is off near the origin on this deformation, and the odd fiber is algebraic; no further shape integration is considered.

## Exact rational recurrence for both connection series

Use \(z=h-5\), and normalized open periods \(\Pi=(\Pi_0,\Pi_1,\Pi_2)^T=i\int_\delta^{\delta+4}(\omega_0,\omega_1,\omega_2)^T\) in the previous rank-three Picard–Fuchs note. Its first-order equation is \(d\Pi/dz=M(z)\Pi\), whose residue at z=0 is
\[
 N=\begin{pmatrix}0&-1/8&0\\0&0&0\\0&1/8&0\end{pmatrix}.
\]
Expand \(M=N/z+\sum_{j\ge0}M_j z^j\), and \(\Pi=P+Q\log z\). Then \(NQ_0=0,\ NP_0=Q_0\), and for \(n\ge1\)
\[
 \begin{aligned}
 (nI-N)Q_n&=\sum_{j=0}^{n-1}M_jQ_{n-1-j},\\
 (nI-N)P_n&=\sum_{j=0}^{n-1}M_jP_{n-1-j}-Q_n .
 \end{aligned}
\]
Its inverse is \(I/n+N/n^2\). All matrices and recurrences are rational. The physical initial coefficients are exactly
\[
 P_0=(\ell_*,4,-\ell_*-2\arctan2)^T,\quad
 Q_0=(-1/2,0,1/2)^T,\qquad
 \ell_*=\log(16/\sqrt5).
\]

For the first entry, split the real period at a fixed small u=R. Its small-end model is \(\int_\delta^R du/(2\sqrt{u(u-\delta)})=\operatorname{arcosh}\sqrt{R/\delta}\), with difference \(O(R)+o(1)\) as δ→0. The outer term tends to \(\int_R^4 du/(u\sqrt{4-u})=\operatorname{atanh}(\sqrt{4-R}/2)\). Thus \(\Pi_0=-\frac12\log\delta+\log8+o(1)\), and \(\delta/z\to5/4\) gives \(\ell_*\). The second entry tends to \(\int_0^4 du/\sqrt{4-u}=4\). For the third, \(\Pi_2+(\lambda/h)\Pi_0\to\int_0^4 du/[(u-5)\sqrt{4-u}]=-2\arctan2\), while \(\lambda/h=1+O(z)\), proving the remaining coefficients. Frobenius recursion determines the periods uniquely with these data.

Recover even E by the explicit output
\[
 E=\frac{4\sqrt h}{h-1}
 \left[\Pi_2+\frac{-h^2+5h+4}{4}\Pi_0+\frac{h-1}{4}\Pi_1\right].
\]
Compose \(z=h(\delta)-5\), and use \(\log z=\log\delta+\log(z/\delta)\), with the second term analytic at zero. This computes every regular and logarithmic connection coefficient using finite exact series arithmetic. In particular analytic coefficients are rational-linear expressions in \(\arctan 2,\log2\) after the common algebraic normalization (the apparent \(\log 5\) cancels between initial logarithm and \(\log(z/\delta)\)).

## Direct log coefficient recurrence and sharp analytic domain

For nonzero δ in the disk \(|\delta|<4\) slit along the negative real axis, set \(u=r^2-\delta\) in the angular integral:
\[
 E=s\int_0^4\frac{\sqrt{u(4-u)}}{(h-\delta-u)\sqrt{u+\delta}}\,du.
\]
The log coefficient has the semicircle formula
\[
 H=\frac{\delta}{s}\frac2\pi\int_{-1}^{1}\sqrt{1-x^2}\,
     \frac{\sqrt{1+\delta(1-x^2)/4}}{1-\delta x^2/h}\,dx .
\]
Equivalently its near-origin exact power-series recurrence is
\[
 H=\frac{\delta}{s}\sum_{j,k\ge0}
   \binom{1/2}{j}(\delta/4)^j(\delta/h)^k
   \frac{(1/2)_k(3/2)_j}{(2)_{j+k}}.
\]
This uses the elementary normalized moments of \(x^2\sim\mathrm{Beta}(1/2,3/2)\). Interpret the double sum as a coefficient recurrence or a locally convergent sum; the integral, not an assumed convergence of its geometric expansion, supplies the full disk extension. Compute h rationally by \(h_0=5\) and
\(5h_n=h_{n-1}-\mathbf1_{n=1}-\sum_{j=1}^{n-1}h_jh_{n-j}\), and \(s/\sqrt5\) by the square-root recurrence. For instance the coefficients of \(\sqrt5\,H\) in degrees 1 through 7 are
\[
 1,\quad51/800,\quad-6309/640000,\quad1335283/1024000000,\quad
 -44707071/327680000000,\quad14016053537/1310720000000000,\quad
 -1014268238993/1048576000000000000 .
\]

To verify that H is analytic throughout \(|\delta|<4\), the sqrt in its integrand has positive real part locally and no zero; \(h,s\) are analytic and nonzero there. If \(h=\delta y\) for real \(y=x^2\in(0,1)\), its defining quadratic forces \(\delta=(1-5y)/(y(1-y))\) real. For real negative δ in the disk the chosen h is positive; for real positive δ it exceeds δ; both exclude that equality (endpoints y=0,1 are impossible as well). Thus no denominator vanishes. Similarly \(h-\delta-u=4h/(h-1)-u\) cannot vanish for \(u\in[0,4]\): for a candidate \(0<u<4\) it would force negative real h and hence real δ, incompatible with the chosen h in the real interval; the endpoints give no equation. For a negative argument \(\delta=-x\), \(0<x<4\), the upper and lower boundary values of E differ by
\[
 E_+(-x)-E_-(-x)
 =-2is\int_0^x\frac{\sqrt{u(4-u)}}{(h+x-u)\sqrt{x-u}}du
 =2\pi i H(-x).
\]
The second equality is the substitution \(u=x(1-y^2)\) in H. Boundary continuity follows with uniform local integrals of the \(1/\sqrt{|u-x|}\) model. Therefore \(G=E-H\operatorname{Log}\delta\) glues holomorphically across the slit by Morera and across the origin by the connection recurrence. Both series converge throughout \(|\delta|<4\).

The radius four for H is sharp. Put \(\tau=\delta+4\) positive and \(s_*=\sqrt{(1+\sqrt{17})/2}\). Near x=0 in the H integral, the factor multiplying \(\sqrt{\tau+(4-\tau)x^2}\) equals \(-4/(\pi s_*)+O(\tau+x^2)\) and is analytic in x near zero. The symmetric elementary local integral of \(\sqrt{\tau+4x^2}\) has coefficient \(-\tau\log\tau/4\). Terms from the amplitude remainder and from replacing 4−τ by 4 have bounded τ derivatives after local integration; the rest of the x-domain does also. Consequently
\[
   H(-4+\tau)=H(-4)+\frac{\tau\log\tau}{\pi s_*}+O(\tau),
\]
with nonzero coefficient. This ties the origin log coefficient to the adjacent nodal degeneration without assuming anything about a full spatial period.

## Explicit truncation guarantee at δ=1

On \(|\delta|=2\), the real part of the radicand defining h is at least 9, so \(\Re h\ge3,\ |h|<7\). Then \(|h-\delta x^2|\ge1\) and the integral gives \(|H|\le\sqrt{42}<7\). Also \(h-\delta=4+4/(h-1)\), so for \(0\le u\le4\) the real part of \(h-\delta-u\) is at least \(1/8\) using \(\Re(h-1)\ge2,\ |h-1|<8\). Since \(|u+\delta|\ge|u-2|\), the E integral yields \(|E|\le64\sqrt{14}\). Thus \(|G|\le64\sqrt{14}+35<275\) on that circle, including boundary values at the seam. At δ=1, Taylor tails after degree n are bounded by \(7\,2^{-n}\) for H and \(275\,2^{-n}\) for G, by Cauchy. In particular the exact recurrence provides a certified connection to δ=1 without a numerical deformation or any multidimensional cubature.
