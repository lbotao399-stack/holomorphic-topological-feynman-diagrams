# Closed finite tangent trace on the actual outer shape line

Let \(a=u+i\), \(u\in\mathbb R\), \(C=1+a\), and \(T=-i\epsilon(1+u^2)\) on the transverse surface. Define \(B(a)\) to be the complete longitudinal integral of the **regular order-nine tangent trace**, with the ordinary same-point angular endpoint background \(F_{\rm end}(a)\) excluded. This is a local tangent calculation integrated in the split longitudinal variable; it is not a claim that the actual full split cube has a uniform finite expansion for arbitrary \(u\).

Set
\[
 g(u)=99u^3+(-26+99i)u^2+(73+10i)u-36+145i .
\]
Then the exact unphased normal trace, divided by the common angular \(\pi\), is
\[
 \mathcal B(a;s)
 =-\frac{512a^4 g(u)}{11025\,\bar a\,C^3}\,s^9(1-s)^9 ,
\]
and the physical finite tangent coefficient is
\[
 \boxed{ B(a)=\frac{\pi^2 a^3\bar C\,g(u)}
 {20160\,\bar a^2 C^2}. }
\]
In particular there is no longer an interpolation or a fixed-point assumption behind the longitudinal factorization. The formula gives both [previously audited benchmarks](TRANSVERSE_REGULAR_FINITE_TRACE_OFF_CENTER.md) at \(u=0\) and \(u=1/10\).

## Exact symbolic trace calculation

The replay starts from the actual 15,842 signed compact Rows and the physical Euler regular branch. For a row let \(K=r+s'\) denote the angular label sum, with \(s'\) distinct from the split longitudinal \(s\). Only rows of joint order \(K+p+q=8,9\) can enter. The regular Euler leading and first relative coefficients (with the common \(\pi\) extracted) are used exactly:
\[
 C^{r-s'}\,\frac{\Gamma(r+3/2)\Gamma(s'+3/2)\Gamma(9/2-K)}
                  {\pi\Gamma(15/2)},\qquad
 -r+\frac{(r+3/2)(s'+3/2)}{1-(9/2-K)}.
\]
The shape factor \(a^{i+l}b_0^{j+m}C^{r-s'}\), \(b_0=-a/C\), is collected as \((-1)^{j+m}a^{i+j+l+m}C^{r-s'-j-m}\), so every row sum is exact after a common power of \(C\) is cleared. The replay checks that each grouped degree-eight base, indexed by both star powers and the two longitudinal exponents, vanishes identically over \(\mathbb Q(a)\). In particular the degree-nine terms from differentiating a star in one such base cancel before the normal pairing; this is not inferred from values at a set of shapes.

The remaining terms are the degree-nine rows and the exact first-order Euler, shape and precursor-coordinate derivatives of degree-eight rows. Write
\(w=\alpha\xi+\beta\eta\), \(\alpha=a/C,\ \beta=-a\), \(w=T(\zeta-s)\). As \(\bar T/T=-1\), the inverse plane map is
\[
 \xi/T=\{\bar\beta(\zeta-s)+\beta(v-s)\}/\Delta,\quad
 \eta/T=\{-\bar\alpha(\zeta-s)-\alpha(v-s)\}/\Delta,\quad
 \Delta=\alpha\bar\beta-\bar\alpha\beta
       =2i a\bar a/(C\bar C),\quad v=\bar\zeta .
\]
The regular insertion is affine in \(v\). At this phase the two tilted traces span \(-\zeta\) to \(2-\zeta\), so the antiderivative difference is exactly twice the insertion's value at \(v=1-\zeta\) before applying the holomorphic Gamma weights. This preserves full source and trace signs. For the remaining longitudinal powers, the structure of \(e=i+j+k+p,\ f=l+m+n+q\) is exact: for raw degree eight both are 10, while raw degree nine has \((e,f)=(9,10)\) or \((10,9)\); a first precursor derivative reduces the appropriate exponent by one. Every term is therefore divisible by \(s^9(1-s)^9\). The replay reduces the residual polynomial in \(s\) over \(\mathbb Q(i)(u)\) and checks that all nonconstant terms vanish, yielding the displayed coefficient. This proof uses neither interpolation nor a choice of regular shape samples.

The physical normal Jacobian is \(J=|1+a|^2/|a|^2\) on \(\Im a=1\). At the fixed negative phase the regular residual phase is \(e^{-2i\theta}=-1\). Restoring the common angular \(\pi\) and star weight \([s(1-s)]^{-11/2}\), the longitudinal Beta integral is \(B(9/2,9/2)=35\pi/32768\). This derives the stated \(B(a)\), and its longitudinal density is absolutely integrable at both endpoints since its power is \([s(1-s)]^{7/2}\).

## Sign and shape-line integrability of the detuning term only

The imaginary part of \(g(u)\) is \(99u^2+10u+145>0\) for all real \(u\) (negative discriminant and positive leading term). Hence the **complex tangent trace** \(B(u+i)\) never vanishes on the real line. Its oriented weighted real part can nevertheless change sign. For the local transverse surface multiplier
\(L_0=i e^{i\pi/4}a^2/[8C^2(1+u^2)^{7/2}]\), the sign of \(\Re(L_0 B)\) is exactly the sign of the real polynomial
\[
\begin{split}
 P(u)={}&-99u^{15}-766u^{14}-3069u^{13}-6232u^{12}-5550u^{11}
 +9300u^{10}+39834u^9+74816u^8\\
 &+87313u^7+67450u^6+24031u^5-12568u^4-25952u^3
 -17120u^2-5084u+288.
\end{split}
\]
It comes from \(\Re[(i-1)a^7\bar C^5g]\) after multiplying the denominator by its conjugate, which introduces only positive factors. The exact rational root-count replay certifies exactly three distinct real roots in total, one each in \((1/21,1/20)\), \((11/16,9/13)\), and \((23/12,25/13)\); no negative real roots. Their simplicity and \(P(0)=288\) imply sign alternation. This is the weighted **detuning-only** trace, not \(L_0(F_{\rm end}+B)\). Moreover \(B(u+i)=O(|u|^3)\) and \(L_0=O(|u|^{-7})\) at large \(|u|\), so this algebraic weighted tangent term alone is integrable along the real \(u\) parameter line. That estimate is not a global outer-integral result: the actual full cube expansion has only been justified on a suitable small tested transverse patch, and the endpoint background and possible other chart contributions are not evaluated by this trace.

Replay: pass the independently validated compact Rows pickle to the companion checker. It verifies all symbolic group identities and the longitudinal factorization over the rational-function field, then the weighted polynomial and its strict rational root isolations. No upstream modification is made here.

An independent cold replay reproduced the exact rational-function factorization, Beta contraction, and three strict real-root isolations. The formula is for the tangent term alone, not an analytic continuation theorem for the whole split fibre.
