# Exact one-dimensional covariance-weighted native pin Laplace transforms

Under the actual normalized mixed native old shape of the physical equal-chord DN labels (\(z=\tau_{\rm tree}/(4ce)\), \(V=P/\tau_{\rm tree}\)), every nonnegative integral covariance power has an explicit scalar rational Mellin law. This extends the exact marginal pin scale, does not assume \(V,z\) independently distributed, and is not an uncut sign claim at \(w=1\).

Write \(A=1/2-s\), \(M=5\pi/(192\sqrt2)\), and let \(k\ge0\) be an integer. Take \(i=0,\dots,k+1\), \(l=0,\dots,i\), \(h=0,\dots,i-l\), and define the nonnegative integers \(K=k+1-i,\ N=i-l-h,\ m=k+1-l\). The rising factorial \((X)_n\) means \(\prod_{r=0}^{n-1}(X+r)\). Define the polynomial
\[
P_k(s)=\sum_{i,l,h}
 \frac{\binom{k+1}{i}\binom{i}{l}\binom{i-l}{h}}{k+2+l-i+h}
 (1-A)_l\,
 \frac{(A+\tfrac12)_K(A+1)_{K+h}
       (A+\tfrac12)_{i-l}(A)_{N}}
      {(2A+1)_m}.
\]
Despite its displayed quotient form, each summand is a polynomial of degree at most \(k+1\). To see this, \((2A+1)_m\) factors as a power \(2^m\) times the half-integer factors of length \(\lceil m/2\rceil\) starting at \(A+1/2\) and the integer factors of length \(\lfloor m/2\rfloor\) starting at \(A+1\). The two numerator half-integer lengths \(K,i-l\) sum to \(m\), so at least one contains all required half-integer factors. If \(N\ge1\), extract \(A\) from \((A)_N\); the remaining two integer lengths \(K+h,N-1\) sum to \(m-1\), so at least one contains all required integer factors. If \(N=0\), the integer length \(K+h=m\) suffices. Thus integer- and half-integer-factor division is exact before any evaluation, including at a putative removable singularity.

The exact normalized law is
\[
E[z^s V^k]=
 \frac{96}{5}\frac{P_k(s)}{(1-s)_{k+4}\cos(\pi s)}
\qquad (|\Re s|<1/2).
\]
To derive it from the native four-Beta chain, write the four Beta functions as Gamma ratios. Their common surviving first factor is \(\Gamma(3/2)/\Gamma(5+k-s)\). The four shifted \(A\)-Gamma factors extract precisely the four numerator Pochhammer factors displayed above, leaving \(\Gamma(A+1/2)^2\Gamma(A+1)\Gamma(A)\). The remaining factor \(\Gamma(1-A+l)\) extracts \((1-A)_l\Gamma(1-A)\), and the surviving denominator is \(\Gamma(2A+1)(2A+1)_m\). Apply duplication to one \(\Gamma(A+1/2)\Gamma(A+1)\), reflection to \(\Gamma(A)\Gamma(1-A)\), and use \(4^{-s}2^{-2A}=1/2\); the last half-shift factor is \(\Gamma(1-s)\). The unnormalized constant is \(\sqrt2\pi/4\) before division by \(M\). For \(k=0\), \(P_0=(5/2-s)/2\), which recovers the previously verified native marginal exactly.

Define explicit rational coefficients and a signed polynomial density on the auxiliary interval:
\[
d_{kj}=\frac{96}{5}\frac{P_k(j)}{\prod_{\ell=1,\ell\ne j}^{k+4}(\ell-j)},\quad
p_k(X)=\sum_{j=1}^{k+4}d_{kj}X^{j-1},\qquad 0<X<1.
\]
The strict degree inequality gives the complete partial fraction decomposition of the rational part. Consequently for any bounded Borel test \(f\),
\[
 E[V^k f(z)]=\int_0^1 p_k(X)\ E_{Z_0}f(Z_0/X)\,dX,
 \qquad Z_0\sim\mathrm{BetaPrime}(1/2,1/2).
\]
This follows by applying Fourier uniqueness to the finite signed measures of \(\log z\) (the Mellin equality on the imaginary line). It does not assert positivity of the auxiliary \(p_k\) or independence of the actual \(V,z\). The positive physical measure on the left is unchanged.

In particular the true covariance-weighted finite Wick transform for \(b\ge0\) is
\[
 E[V^k\Phi(b/z)]
 =\int_0^1p_k(X)\big[(1+2bX)e^{bX}\operatorname{erfc}\sqrt{bX}
        -2\sqrt{bX/\pi}\big]\,dX .
\]
The inner formula is the exact same integration by parts in the \(\mathrm{BetaPrime}(1/2,1/2)\) kernel as at \(k=0\). The bracket also equals the positive \(\mathrm{BetaPrime}(3/2,1/2)\) Laplace transform, which is numerically preferable for large arguments and admits nonnegative directed integration. Expanding \((1-2V)^{2j}\) by binomial coefficients now yields every Wick covariance moment by a one-dimensional polynomial/Laplace integral; the covariance correlations are retained, without any high-dimensional native shape quadrature.

A finite-radial-cutoff equality sign program can use this result as follows: truncate the positive cosh Taylor order on the compact \(b\)-range using its elementary Taylor remainder, evaluate the exact finite list of correlated transforms above, and bound the separate unbounded radial tail by the signed-tail theorem and an explicit error. No enclosure of the total equality amplitude is claimed here.
