# Exact mass coefficient after integrating the full unfiltered outer tail
Use the same physical projected density
\[
H(a,b)=\frac{ab}{8(ab+a+b)^{9/2}((a+1)(b+1))^{3/2}}F(a,b).
\]
Then the full survivor integral has a strictly negative leading tail coefficient:
\[
\lim_{b\to\infty}b^2\int_0^\infty H(a,b)\,da
=C=\pi^2\left(\frac{1933}{67375}-\frac{5024}{121275}\log2\right)<0.
\]
Consequently \(\int_{b\ge B,a>0}H\,da\,db=C/B+o(B^{-1})\), and \(\int_{\max(a,b)\ge B}H\,da\,db=2C/B+o(B^{-1})\). This integrates every split and every survivor rate, not a finite belt. It is still a tail asymptotic, not a sign theorem for the whole finite outer domain or an explicit starting rate for the asymptotic sign.

## Uniform dominance (no interchange based on the fixed-a limit alone)
Use the unsigned term comparisons in the previously proven both-large diagonal/mixed quadrants and strong/weak corner bounds. The geometry and constants in these comparisons never used the source sign; the previous **max exponent assertions** were for the positive rows. Repeating both exact support tests on all 16,810 rows gives maximum exponent 3 in either variable for the both-large quadrant estimates, and maximum strong-rate exponent 3 for the mixed corner. Thus \(|F(a,b)|\le K a^3b^3\) for \(a,b\ge1\), and \(|F(a,b)|\le K b^3\) for \(a\le1\le b\), for some finite common constant K. These bounds follow termwise before signing and use the same four-quadrant and weak-strong Beta estimates (hence no control needed from cancellation). The physical multiplier is at most \(1/(8a^5b^5)\) for \(a,b\ge1\), and at most \(a/(8 b^5)\) for \(a\le1\le b\), because \(T\ge ab,BC\ge ab\) or \(T\ge b,BC\ge b\), respectively. In particular \(b^2|H(a,b)|\le (K/8)\min(a,a^{-2})\), which is integrable in \(a\), uniformly for \(b\ge1\). The known pointwise coefficient is \(aL(a)/(8(a+1)^6)\), giving the interchange by dominated convergence. The large-\(b\) tail integration follows by integrating the \(o(1)/b^2\) error. Adding the reflected tail double-counts \(a,b\ge B\), whose unsigned mass is only \(O(B^{-2})\) by the same both-large bound.

## Exact evaluation and normalization
Put \(a=t^2\) in \(\int_0^\infty aL(a)/(8(a+1)^6)\,da\) using the closed all-shape formula. With \(P(a)=2355a^4+4905a^3+2865a^2+315a\), the common factor is \(64\pi/1819125\). The rational \(R\) term gives \(45247\pi/128\) by ordinary half-integer Beta integration. Pair \(P(t^2)(\arctan t-\pi/2)\) before integrating, since treating the two summands separately would be divergent. Use the primitive which vanishes at \(t=0\) with logarithmic part \((2355/2)\log(1+t^2)\), obtained by the partial fractions of \(uP(u)/[2(1+u)^6]\), \(u=t^2\). Integration by parts leaves no endpoint term and uses
\[
\int_0^\infty\frac{\log(1+t^2)}{1+t^2}\,dt=\pi\log2,\qquad
\int_0^\infty(1+t^2)^{-j}\,dt=\frac{\Gamma(1/2)\Gamma(j-1/2)}{2\Gamma(j)}.
\]
The remaining \(120(1+1/t^2)\) angle channel is \(120\int_0^\infty t\arctan t/(1+t^2)^5\,dt\), another elementary integration by parts. Together the bracket is \(\pi[52191/64-(2355/2)\log2]\), giving C. The first three positive terms of \(2\operatorname{artanh}(1/3)\) suffice to prove strict negativity by rational comparison. Exact exponent inventory and value passed individually; combined [standalone checker](verify_fully_integrated_outer_tail.py) reconstructs Q, reconstructs the preceding all-shape L, and reproduces this evaluation.
