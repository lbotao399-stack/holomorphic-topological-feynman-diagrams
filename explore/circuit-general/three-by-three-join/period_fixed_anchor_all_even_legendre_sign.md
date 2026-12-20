# Legendre formula and the exact alternating sign for all even fixed anchor powers

Use the actual graphs and variables \(q,\delta,N,d,L\) of [the even-anchor coefficient formula](period_fixed_anchor_all_even_power.md). The finite coefficient sum there simplifies substantially. Let \(\lambda_\ell\) be the coefficient of the usual \(P_\ell(x)\), normalized by \(P_\ell(1)=1\), in the Legendre expansion of \(P_d(x)^N\). Then the complete highest nonzero homogeneous scalar component is
\[
\frac{(-1)^q\,2\,\gamma_\delta}{(2q-2)!}\,
\frac{\lambda_{L-\delta}}{2(L-\delta)+1}B(N,1).
\]
Every relevant \(\lambda_{L-\delta}\) is strictly positive. Consequently this actual component has sign \((-1)^{\delta/2}\) for every even \(0\le\delta<q\), while the complete graph period is positive regardless of that sign.

## Coefficient integral as a Legendre linearization

The beta coefficient without the outer angular and Gamma factors is
\[
[v^\delta]\int_0^1\sum_JD_J\,
u^J(1-u)^{L-J}(u-v)^{L-J}(1-u+v)^J\,du.
\]
This is the preceding beta formula after replacing its formal series variable by \(v/u\) and multiplying by \(u^L(1-u)^L\); the final integrand is polynomial. Shift \(u=x+v/2\). Set \(a=x(1-x)+v^2/4\). The two grouped factors become \(a+v/2\) and \(a-v/2\). Up to degree \(L\) in \(v\), one may replace the shifted interval by \([0,1]\): each of its two short boundary segments is of length \(O(|v|)\) and both grouped factors there are \(O(|v|)\), so their integrated product is \(O(|v|^{L+1})\). Since \(\delta\le L\), this is sufficient.

The binomial-square Rodrigues identity is
\[
\sum_j\binom{d}{j}^2 X^j Y^{d-j}
=(X-Y)^d P_d((X+Y)/(X-Y)).
\]
With the preceding pair of grouped factors and \(y=1-2x\), the target coefficient is therefore
\[
[v^\delta]\int_0^1 v^L P_d\!\left(\frac{1+v^2-y^2}{2v}\right)^N\,dy.
\]
The half-sized \(y\)-interval incorporates the Jacobian because the integrand is even under \(y\to-y\).

Define \(I_\ell(v)=\int_0^1 v^\ell P_\ell((1+v^2-y^2)/(2v))\,dy\). Its constant coefficient is \(1/(2\ell+1)\): use the leading coefficient \(2^{-\ell}\binom{2\ell}{\ell}\) and the elementary beta integral of \((1-y^2)^\ell\). The Legendre generating function gives
\[
 \sum_{\ell\ge0} I_\ell(v)t^\ell
 =\int_0^1[(1-t)(1-v^2t)+y^2t]^{-1/2}\,dy.
\]
For \(w=v^2\), its derivative equals \(t/[2(1-wt)\sqrt{1-wt(1-t)}]\), following by the elementary antiderivative of \((A+t y^2)^{-3/2}\). For \(k\ge1\), the \(w^k\) coefficient before differentiation is therefore
\[
\frac{t^k}{2k}\sum_{j=0}^{k-1}4^{-j}\binom{2j}{j}(1-t)^j,
\]
a polynomial in \(t\) of degree at most \(2k-1\). It follows that \([v^{2k}]I_\ell(v)=0\) whenever \(\ell\ge 2k>0\). After Legendre linearization, every \(\ell>L-\delta\) would require just such a positive power \(2k=\delta-L+\ell\le\ell\), whereas \(\ell<L-\delta\) cannot enter. The only survivor is \(\lambda_{L-\delta}/(2(L-\delta)+1)\).

## Strict positivity

The Legendre product coefficient for \(P_a P_b\) onto \(P_c\) is \((2c+1)\) times the square of the Wigner \(3j\) symbol with zero magnetic entries (NIST DLMF equations 34.3.19 and 34.3.21: https://dlmf.nist.gov/34.3#E19). When \(|a-b|\le c\le a+b\) and \(a+b+c\) is even, its strict positivity follows from the zero-magnetic factorial formula with \(s=(a+b+c)/2\):
\[
(2c+1)\frac{(2s-2a)!(2s-2b)!(2s-2c)!}{(2s+1)!}
\left(\frac{s!}{(s-a)!(s-b)!(s-c)!}\right)^2.
\]
Thus \(P_d^2\) has positive coefficients at every even degree from 0 through \(2d\); multiplying \(N/2\) such squares gives positive coefficients at every even degree through \(L\), by choosing an admissible maximum-sum channel in each product. This also covers \(d=0\) separately by \(P_0=1\).

Exact three-way recurrence/binomial/Legendre agreement for every even \(\delta<q\) at q=2 through q=9 is provided by period_fixed_anchor_all_even_legendre_replay.py.
[Exact recurrence, binomial and Legendre replay](period_fixed_anchor_all_even_legendre_replay.py), independently rerun through q=9.
