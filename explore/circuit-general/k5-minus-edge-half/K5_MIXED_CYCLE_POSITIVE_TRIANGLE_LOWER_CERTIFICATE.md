# Full lower certificate by positive moving-triangle polynomials

For the original mixed K5 spherical label 2244343341, this lowers the full positive integral by a pointwise polynomial; no spatial cutoff or compact extrapolation is used. The spherical-to-position identity and exact primitive relation give
\[
 P+Q=4\sqrt\pi(1+\pi^2/6)+256\pi^{3/2}S .
\]
The certificate below proves \(S>0.0005407334605964223594381781434996288734\), and consequently **\(P+Q>19.522\)**. The script is k5_mixed_cycle_positive_triangle_lower_certificate.cjs. The no-argument default is the small portable K=2048,E=5 test (about 3 seconds); it proves \(P+Q>19.34837\). Use `node ...cjs 4096 8` for the degree-eight bound or `node ...cjs 8192 10` for the degree-ten bound. Plain Node.js CommonJS with built-in BigInt suffices, with no dependencies. Raw-script SHA-256: `76f7770595a1f68d050d710aa73372e5a52db286b2df0c4954327c09d0f6363a` (3742 UTF-8 bytes).

## Keep all fixed-anchor factors exactly

Use anchors 0 and 3 antipodal and 5 perpendicular. Project each of the three moving \(S^5\) points to plane coordinates \((x,y)\) along anchors 3 and 5, with residual radius \(R=\sqrt{1-x^2-y^2}\) and conditional independent uniform direction on \(S^3\). The normalized uniform planar density is \(2R^2/\pi\) on the disk. The three anchor edge weights at each moving site are \((p,q,2)\), with \((p,q)=(3,1),(3,2),(1,4)\) respectively for vertices 1,2,4. Thus the unnormalized positive weight of a single site is exactly
\[
 \frac{2^{1-(p+q+2)/2}}{\pi}\,
 \frac{R^2\,dx\,dy}{(1+x)^{p/2}(1-x)^{q/2}(1-y)} .
\]
No fixed-anchor power is replaced by Jensen or a truncated series in the integrand. Its moment enclosures use a controlled convergent series as follows. For a monomial \(x^a y^b\), expand \(1/(1-y)\) and integrate y over its symmetric interval. The surviving terms have y exponent \(2k\), starting at \(k=\lceil b/2\rceil\); their y integral is \(4(1-x^2)^{k+3/2}/[(2k+1)(2k+3)]\). Substituting \(x=2w-1\) leaves the exact unnormalized moment
\[
 \frac{2^{4-p-q}}\pi
 \sum_{k\ge\lceil b/2\rceil}
 \frac{4 W_k}{(2k+1)(2k+3)}
 {\mathbb E}_{\mathrm{Beta}(A_k,B_k)}(2w-1)^a ,
\quad
 A_k=k+(5-p)/2,\ B_k=k+(5-q)/2,\quad W_k=4^kB(A_k,B_k).
\]
All individual Beta means are finite rational binomial sums. The initial \(W_0\)'s are \(1/2,2/3,4/3\); their exact forward ratio \(4A_kB_k/[(A_k+B_k)(A_k+B_k+1)]\le1\) gives absolute tail after K bounded by \(2W_{K+1}/(2K+3)\) before the common factor. This follows from the telescoping coefficient sum and \(|2w-1|^a\le1\). For even a the actual tail is nonnegative, so one may use a one-sided enclosure. The code normalizes by each certified positive site mass Z_i, and obtains \(x^a y^bR^{2m}\) from the finite multinomial expansion. All computations stay in directed BigInt intervals.

## Pointwise lower polynomial for the moving triangle

For a moving edge of doubled weight b=2,2,1, write \(T\) for the dot product of its two site directions and \(z=(1+T)/2\). Then
\[
 \operatorname{chord}^{-b}
       =2^{-b}(1-z)^{-b/2}
       \ \ge\ 2^{-b}\sum_{n=0}^{E}\frac{(b/2)_n}{n!} z^n .
\]
This is a pointwise lower bound on the whole sphere since z is nonnegative and every binomial coefficient is positive; the product of the three truncated polynomials therefore remains a lower bound. After expanding in \(T=x_i x_j+y_i y_j+R_iR_j\ell_{ij}\), integrate the planar monomials by the site moments above. The remaining exact angular contraction uses three independent transverse \(S^3\) directions. Fix the first, so \(\ell_{12}=t,\ell_{14}=s\) are independent and have normalized \(S^3\) coordinate laws, and
\[
 \ell_{24}=ts+\sqrt{(1-t^2)(1-s^2)}\,\xi,\qquad \xi\sim\mathrm{Uniform}[-1,1].
\]
Thus \(\mathbb E[\ell_{12}^i\ell_{14}^j\ell_{24}^k]\) is zero unless i,j,k have the same parity. Otherwise it equals the finite sum over \(0\le l\le k/2\) of
\[
 \binom{k}{2l}\frac1{2l+1}\,
 M(i+k-2l,l)M(j+k-2l,l),\qquad
 M(2a,l)=\frac{(1/2)_a(3/2)_l}{(2)_{a+l}}.
\]
Parity makes the total transverse-radius exponent even at every site, so the required site moment is of the polynomial \(R^{2m}\) type. Algebraic expansion may produce signed site contractions, which the interval computation handles; the pointwise inequality was applied **before** that expansion.

Finally multiply the normalized moving polynomial moment by \(Z_1 Z_2 Z_4/256\): the fixed anchor factor is 1/8, and the three moving powers supply another \(2^{-5}\). The outputs enclose this minorant, not S from above.

## Audited output

At site-series cutoff K=4096 and edge degree E=8 the certificate executes 1,200,375 exact moment contractions and gives lower endpoint
\[
 S_{\rm minor}>0.0005041487436931680234458305884072922437
\]
with the outward endpoint convention (equivalently, use \(\ge\) at the displayed rational endpoint). At K=8192,E=10 it executes 6,126,406 terms and gives the stronger outward lower endpoint
\[
 S_{\rm minor}\ge0.0005407334605964223594381781434996288734 .
\]
The last degree-ten bound implies \(P+Q>19.522\) using, for example, \(\pi>314159/100000,\sqrt\pi>177245/100000\) and \(S>5407/10^7\) in the exact relation at the top. The degree-eight run is sufficient for \(P+Q>19.470\). No positivity assertion about intermediate signed tensor terms, numerical recognition, or inferred upper value is involved.
