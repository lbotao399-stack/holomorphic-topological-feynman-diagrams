# A balanced nonzero mixed coefficient and the exact linear constant under the x-ear logarithm

This builds on NONPARALLEL_RANK4_TWO_XY_EARS_MIXED_HOMOGENEOUS.md and NONPARALLEL_RANK4_ONE_X_EAR_LOG_CUSP.md. Same fixed graph and hol data; arguments are dimensionless (real height scaled to one). We give an analytic positive lower bound at the natural mixed direction \((1,1)\), not a certified-only extreme ray; and a closed constant for the first-order term after the one-x-ear logarithm.

## Balanced \(\mathcal M(1,1)>0\), using all the actual Ward slots

Use the compact radial kernels of the mixed-shape note. For fixed \(s,\eta,x\in[0,1]\), write \(a=\sqrt{s(1-s)},c=\sqrt{\eta(1-\eta)},b=sx,d=\eta x\), \(C_1(\rho)=e^{-a\rho}\cos(b\rho)\), and similarly for the second ear. The ordinary mixed product is \((1-C_1)(1-C_2)\ge(1-e^{-a\rho})(1-e^{-c\rho})\). Its radial integral over \(d\rho/\rho^2\) is therefore at least
\[
(a+c)\log(a+c)-a\log a-c\log c\ \ge\ 2\log2\,\min(a,c).
\]
The last inequality follows by monotonicity in the larger of a,c and equality at a=c. Since a,c are invariant under independent \(s\mapsto1-s,\eta\mapsto1-\eta\), the weight \(s+\eta\) averages to 1. The survival function of \(\sqrt{s(1-s)}\) for uniform s is \(\sqrt{1-4y^2}\), \(0<y<1/2\), so the integrated minimum of the two independent values is \(1/3\). The x integral is \(\int_0^1x^2(1-x^2)dx=2/15\). Including the exact prefactor, the ordinary part of \(\mathcal M(1,1)\) is at least \(4\pi^2\log2/45\).

Each single-B radial bracket is
\[
\tfrac12\left[\arctan\frac{b+d}{a+c}+\arctan\frac{b-d}{a+c}\right]-\arctan\frac ba
\ \ge\ -\arctan\frac ba ,
\]
because the first two arctangents sum to a nonnegative value (b,d nonnegative). The double-B bracket is nonnegative after radial integration, by the difference of the two positive-denominator reciprocals with \((b+d)^2\ge(b-d)^2\). Therefore the exact pessimistic magnitude of the negative part is bounded by
\[
\frac{\pi^2}{2}\int_0^1 x(1-x^2)^2 J(x)\,dx,\qquad
J(x)=\int_0^1\big(s^2+s+\tfrac13\big)\arctan\big(x\sqrt{s/(1-s)}\big)\,ds.
\]
Integration by parts against the polynomial primitive \(s^3/3+s^2/2+s/3\), followed by \(s=\sin^2\theta\), gives
\[
J(x)=\frac{7\pi}{12}-x\big(I_3/3+I_2/2+I_1/3\big)
=\frac{\pi x(28x^2+67x+41)}{48(1+x)^3},
\quad
I_n=\int_0^{\pi/2}\frac{\sin^{2n}\theta\,d\theta}{1+(x^2-1)\sin^2\theta}.
\]
Use \(I_0=\pi/(2x)\) and \((x^2-1)I_n=\int\sin^{2n-2}\theta-I_{n-1}\). The rational x integral is exactly \(\pi(15\log2-7)/90\). Consequently
\[
\mathcal M(1,1)\ge
\frac{\pi^2}{180}\left[16\log2-\pi(15\log2-7)\right]
>\frac{\pi^2}{4500}.
\]
For the strict elementary inequality, \(0.69<\log2<0.7\) follows from the convergent \(2\sum_{j\ge0}3^{-2j-1}/(2j+1)\) series. Also \(\pi<22/7\) follows from the positive integral of \(x^4(1-x)^4/(1+x^2)\) on [0,1]. Thus the bracket is greater than \(16\cdot0.69-(22/7)\cdot3.5=0.04\). This proves a genuine mixed coefficient at equal nonzero x,y magnitudes without numerical integration. The corresponding full mixed coefficient is \(-8\mathcal M(1,1)\) at p=q=r=0. Numerical Gauss samples around 0.7027 are a check, not the sign proof.

## Matching the x-ear marginal logarithm

For one active x-ear \(v=|k_x|\downarrow0\), use the exact reduced star \(S(v)\) and one-sided spatial variable u>0. Let \(F_v^\Delta(u)\) be its reduced change density relative to \(v=0\); the total difference is \(2\int_0^\infty F_v^\Delta(u)du\). Let \(L(u)\) be the fixed-u linear damping coefficient of the previous note, with tail \(L(u)=-a_*/u+O(u^{-3})\), \(a_*=\pi^3/120\). Subtract it only up to \(u\le1/v\), then scale \(u=U/v\) in the remaining integral. The same estimates used for the log (Taylor error for damping on \(u\le1/v\), h integration with the Gaussian and controlled split exponential, sine on the sourced-split term) imply:
- on bounded physical u the remainder after marginal subtraction is \(O(v^2)\) in integral;
- for \(u\ge2,\ U\le1\) it is \(O(v^2)\) per u;
- for \(U\ge1\) its scaled absolute density is \(O(U^{-2})\).
Thus dominated convergence in the matched variable U is justified. With \(a=\sqrt{s(1-s)(1+y)}, b=s\), this gives
\[
S(v)=S(0)-2a_* v\log(1/v)+(C_L+C_{\rm out})v+o(v),
\]
\[
C_L=2\int_0^\infty[L(u)+a_*1_{u\ge1}/u]du,
\quad
C_{\rm out}=2\int_0^\infty[F_\infty(U)+a_*1_{U\le1}/U]dU ,
\]
where the ordinary and sourced-split scaled parts are
\[
F_\infty(U)=
\frac{\pi^2}{4U^2}\int_0^\infty\!\frac{y\,dy}{(1+y)^4}\!\int_0^1(s+\tfrac12)[e^{-aU}\cos(bU)-1]ds
+\frac{\pi^2}{16U}\int_0^\infty\!\frac{y^2dy}{(1+y)^4}\!\int_0^1(s^2+s+\tfrac13)e^{-aU}\sin(bU)ds .
\]
The two finite parts use precisely these complementary matching scales; the answer does not depend on splitting an unregulated integral into divergent pieces.

### Inner finite part, evaluated analytically

Feynman combine the h denominators in the explicit \(L(u)\). With \(d=2s-1,\ C=s\sqrt{1-s},D=\sqrt s(1-s)\), one obtains
\[
L(u)=\frac{\pi^3}{64}\int_0^1
\frac{u[(C-D)-u(C+D)]}{(u^2-2du+1)^{3/2}}\,ds .
\]
For example the \(2,3/2\) denominator combine has factor \(\Gamma(3/2)/[\Gamma(2)\Gamma(3/2)]=1\) after the h integral. Complete the square \((u-d)^2+1-d^2\) and integrate in u to a large upper cutoff, adding \((C+D)\log\) of that cutoff. The exact finite part at fixed s is
\[
(C+D)\log(1-s)+2C+\sqrt s(1-2s).
\]
For verification, the primitives needed are those of \(r^2,r,1\) over \((r^2+g^2)^{3/2}\) with \(r=u-d,g^2=1-d^2\). At the lower point \(r=-d\), \(\sqrt{r^2+g^2}=1\), and \(\log(2/g)+\operatorname{atanh}d=-\log(1-s)\). Upper remainders are uniform in s because \(d,g\) stay bounded and \((r/\sqrt{r^2+g^2}-1)/g^2=O(r^{-2})\). The s integral is \((8/15)\log2-98/225\) by beta/log-beta differentiation. Hence
\[
C_L=\pi^3\left(\frac{\log2}{60}-\frac{49}{3600}\right).
\]

### Outer finite part, evaluated analytically

The two radial primitives after matching are
\[
\int_0^\infty\frac{e^{-aU}\cos bU-1+aU\,1_{U\le1}}{U^2}\,dU
=a\left(\gamma-1+\tfrac12\log(a^2+b^2)\right)-b\arctan(b/a),
\qquad
\int_0^\infty e^{-aU}\sin(bU)\frac{dU}{U}=\arctan(b/a).
\]
Here \(\gamma\) is Euler's constant. For the first, differentiate in b and use the second; at b=0 its a derivative is \(\log a+\gamma\) by the standard split exponential integral at U=1, and it vanishes as a→0. All matched exchanges are dominated: for \(U\le1\) the first numerator is \(O((a^2+b^2)U^2)\), integrable in y against \(y/(1+y)^4\), and at \(U>1\) the tail is bounded by \(2/U^2\). The sine integral in absolute value is bounded by \(C[1+\log_+(b/a)]\), integrable in s,y.

For reproducible exact evaluation of the remaining outer integrals, set \(r=(1+y)^{-1/2}\in(0,1)\),
\(D=1-s+sr^2\), \(\theta=\arctan(r\sqrt{s/(1-s)})\). In \(C_{\rm out}/\pi^2\), the part from \(\gamma-1+\frac12\log s-\log r\) evaluates by beta products to
\[
\pi\left[(\gamma-1-\log2)/60+13/900\right].
\]
The remaining integrands are
\[
\tfrac12(s+\tfrac12)\sqrt{s(1-s)}\,r^2(1-r^2)\log D
+\left[\tfrac14(s^2+s+\tfrac13)r(1-r^2)^2
       -s(s+\tfrac12)r^3(1-r^2)\right]\theta.
\]
Integrate both terms by parts in r. The log boundary is zero; the \(\theta\)-boundary gives \(\int_0^1(1/3-s^2)\arcsin\sqrt s\,ds/24=-\pi/768\). The remaining rational integral has a **minus** sign and numerator \(\sqrt{s(1-s)}N(r,s)/D\), with
\[
N=(s^2+s+\tfrac13)(r^2/8-r^4/8+r^6/24)+s(s+\tfrac12)(r^4/12-r^6/30).
\]
All terms are integrable, including the r=0,s=1 corner (the r powers further suppress it). To integrate in s first use
\[
\int_0^1\frac{\sqrt{s(1-s)}\,s^j}{1-s+sr^2}\,ds
=\left\{\frac{\pi}{2(1+r)^2},\frac{\pi(r+3)}{8(1+r)^3},
\frac{\pi(r^2+4r+5)}{16(1+r)^4}\right\}_{j=0,1,2}.
\]
The first is the elementary semicircle resolvent and the others follow by polynomial division. The final rational r integral is \(\pi(1037-960\log2)/57600\). Summing the elementary part, boundary and negative rational term gives
\[
C_{\rm out}=\frac{\pi^3}{1440}(24\gamma-31).
\]
Thus \(C_L+C_{\rm out}=\pi^3(120\gamma+120\log2-253)/7200\).

The full one-ear amplitude has the ordinary sector correction \(\pi^3v/6\) from \(U(v)=1-\pi v/4+O(v^2)\), while its cos sector has no linear term. Therefore the completed expansion is
\[
\boxed{
K_x(v)=-16\pi^2/9+\frac{2\pi^3}{15}v\log(1/v)
+\frac{\pi^3}{900}(403-120\gamma-120\log2)v+o(v).
}
\]
The signed final linear coefficient is about 8.63202542. The coefficient is an actual matched asymptotic of the full amplitude; it is neither a derivative at the origin nor an assigned physical counterterm. The replay checks each exact rational/Beta step and supplies independent illustrative quadratures of the already convergent finite-part expressions.
