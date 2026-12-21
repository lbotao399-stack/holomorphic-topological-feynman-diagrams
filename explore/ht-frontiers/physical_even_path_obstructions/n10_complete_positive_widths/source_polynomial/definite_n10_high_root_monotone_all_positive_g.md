# Global monotonicity of the original fully definite n10 high source zero

Use the complete all-positive-g root count already proved for the signed full nine-width n10 fixture. Let \(t=\xi/1000\), \(u=1/(1000g)\), and \(F(t,u)=\mathbb E R(t+uv)\), with normalized triangular density \(w(v)=v\) on \(0<v<1\), \(w(v)=2-v\) on \(1<v<2\). The only varying inputs are the independently chosen fixed physical source parameters, not the integrated widths. The unique high branch of physical positive zeros, which first enters at \(g_{\min}\), is strictly increasing on its **entire** domain \(g>g_{\min}\).

## Pure zero count and exact separation

At u=0, the same exact R′ positive low interval, positive intermediate rectangle, and strictly decreasing high halfline prove exactly two positive simple zeros of the pure R, of which \(q_{\rm lo}<1/500000\) and \(q_{\rm hi}\in(.016,.019)\). In detail \(R(0)<0<R(1/500000)\), derivative positive through q=.003, strict positive from q=.001 to q=.016 by specializing the certified middle rectangle to u=0, and strictly decreasing from q=.016 to the strictly negative q=.019 and beyond. Thus \(R>0\) strictly between those pure roots and \(R<0\) strictly on their positive outside intervals.

At moderate inverse-source \(u\in[.001,.0109]\), the fixed t0=1/500000 evaluation \(F(t_0,u)\) has all Bernstein lower controls strictly positive (minimum >2.6208e−30). This exact test is the bivariate rectangle formula specialized to t=t0. The unique positive root t*(u) therefore lies above t0 and in particular above the pure low root. At this t*, the positive-density support [t*,t*+2u] lies to the right of the pure low root; it must strictly straddle the pure high root q_hi, since otherwise F could not be zero. Consequently R has exactly the sign sequence positive then negative across this support.

## Strict negative inverse-source derivative at the root

Use the density \(f(q;u)=u^{-1}w((q-t)/u)\) on the previous support, with t fixed. It is continuous at the inner kink \(q=t+u\) and vanishes at both moving endpoints, so differentiation under the finite integral yields the ordinary piecewise density derivative without an endpoint delta term. Its score \(s(q;u)=\partial_u\log f(q;u)\) is
\[
 s(q;u)=\begin{cases}
 -2/u, & 0<v<1,\\
 (2v-2)/(u(2-v)), & 1<v<2,
 \end{cases}\qquad v=(q-t)/u.
\]
This is nondecreasing across the whole support, strictly increasing in the upper triangular half (any intermediate jump value can be chosen at v=1). Its near-upper-end pole is integrable against f because f vanishes linearly there, and R is a polynomial on this bounded support. At the actual root F=0, for any score value at the pure high zero between its one-sided values,
\[
 \partial_uF(t_*,u)=\int R(q)f(q;u)\,[s(q;u)-s(q_{\rm hi};u)]\,dq<0 .
\]
The integrand is nonpositive on both portions by the verified R signs. On an interval above both the pure high zero and \(t_*+u\), it is strictly negative since the score is strictly increasing there. Such an interval has positive length because the support strictly straddles q_hi. The sign \(F_t(t_*,u)<0\) follows separately from the simple coefficient-variation proof. Implicit differentiation gives \(dt_*/du<0\), hence \(d\xi_*/dg>0\).

For larger u up to the high-branch entrance threshold (\(.0109\le u<u_0\)), every one of the seven nonconstant-in-u t-coefficient functions already has strictly negative derivative by its translated coefficients (their lower bracket endpoints are all ≤.0109). Therefore \(\partial_uF<0\) for t≥0 directly; the same monotonicity conclusion holds. For u≤.001, i.e. g≥1, the previously stronger \(1/g^2<d\xi_*/dg<2/g^2\) argument proves the result there too. This covers the entire high-branch interval \(g>g_{\min}\). All comparisons concern the fully definite actual real signed graph; no claim on arithmetic of the source-zero location.

Exact supporting interval replay: the clean source proof package's `source_all_g_monotone_high.py` is an independent rational check using only the directly integrated pure small receipt.
