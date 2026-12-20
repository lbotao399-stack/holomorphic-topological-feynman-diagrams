# A common-contour angular residue reduction for every even bare dilogarithm moment

This result reduces the unlogged universal moments to two real integrations and a finite polynomial average; it also supplies the alphabet and homogeneous weight for a level-two hyperlogarithm evaluation. It applies in particular to the unlogged six-dilogarithm moment \(\mathcal B_{2,0,0}\). It does not yet give its ordinary MZV vector.

## The even angular coefficient and its rational kernel

For even \(m\ge4\), define \(A_m^+(n)=\mathbf1_{\sum n_i\text{ even}}\sum_{\epsilon_i=\pm1}\prod_i\epsilon_i\,|\sum_i\epsilon_i n_i|\). The even projection is essential: for instance the raw sign sum at \((1,1,1,1,1,2)\) is \(8\), whereas the sine integral vanishes. With this convention the existing angular normalization is
\[
 I_m(n)=\int_0^\pi\frac{\prod_i\sin(n_i\theta)}{\sin^2\theta}\,d\theta
       =-\pi(-1)^{m/2}2^{-m}A_m^+(n).
\]
Let \(\Phi_m(z_1,\ldots,z_m)=\sum_{n_i\ge1}A_m^+(n)\prod z_i^{n_i-1}\). Summing each sine series for \(|z_i|<1\) before integrating gives \(\sin\theta/[(1-z_i e^{i\theta})(1-z_i e^{-i\theta})]\). The even \(m\) integrand is invariant under \(\theta\mapsto2\pi-\theta\), so pass to half the full unit-circle contour. Its rational differential, apart from constant normalization, is
\[
 \frac{w(w^2-1)^{m-2}}{\prod_j(1-z_jw)\prod_j(w-z_j)}dw.
\]
The only poles inside are \(w=z_j\), and 0 is regular. Combining the angular normalization with the unit-circle residues yields
\[
 \Phi_m(z)=4\sum_i
 \frac{z_i(1-z_i^2)^{m-3}}
 {\prod_{k\ne i}(1-z_i z_k)(z_i-z_k)}.
\]
The Vandermonde poles are removable in the sum; the formula is invariant under \(z\mapsto-z\). The companion exact finite replay includes the odd raw-sum counterexample and independently checks the even coefficients through several asymmetric inputs.

## Common phase contour before decomposition

The prior absolutely convergent Fourier moment series has radial factor \(j!/S^{j+1}\), where \(S=\sum n_i\) and \(j=|J|\) counts the frequencies carrying denominator \(n_i^{-1}\). Put \(p_i=1-\mathbf1_{i\in J}\), so their powers are \(n_i^{-1-p_i}\). Use
\(\int_0^1 r^{S-1}(-\log r)^j\,dr=j!/S^{j+1}\) and
\(\int_0^1 y^{n-1}(-\log y)^pdy=n^{-p-1}\), with \(p=0,1\).
Then change the latter variables to \(y_i\in[0,r]\), writing the logarithm as \(\log(r/y_i)\). First give the entire angular kernel a common exact contour prescription by replacing its arguments \(y_i\) by \(y_i e^{i\delta c_i}\), where the \(c_i\) are positive distinct constants, \(\delta>0\). The original absolutely convergent series, now with phase factors of modulus one, gives dominated convergence to the original integral as \(\delta\downarrow0\). In particular no diagonal principal values are chosen independently.

Only then split the rational sum into its \(m\) residues and perform the leaf integrations at fixed center \(C=y_i\), \(0<C<r<1\). At each fixed sufficiently small positive \(\delta\), all star terms are integrable: pair-product poles are away from the paths, while moving difference factors are bounded away from zero on a fixed scale and contribute at worst logarithmic growth as \(C\to0\). This also follows from the elementary ratio bound \(|Ce^{i\alpha}-ye^{i\beta}|\gg_{\delta,c}\max(C,y)\). For the leaf labeled \(k\), partial fractions and integration give
\[
 \frac{e^{-i\delta c_k}}{1-C^2 e^{2i\delta c_i}}
 \left[
  \operatorname{Li}_{p+1}\!\left(\frac rC e^{i\delta(c_k-c_i)}\right)
  -\operatorname{Li}_{p+1}\!\left(Cr e^{i\delta(c_k+c_i)}\right)
 \right],\qquad p=p_k.
\]
Thus in the limit the real part is
\((\Re\operatorname{Li}_{p+1}(r/C)-\operatorname{Li}_{p+1}(Cr))/(1-C^2)\), and the imaginary contribution is \(i\pi\,\mathrm{sgn}(c_k-c_i)(\log(r/C))^p/(1-C^2)\) (for \(p=0,1\)). Averaging over phase rankings leaves the whole original series limit unchanged. For any specified \(h\) leaves the expectation of their relative signs is \(0\) if \(h\) is odd, \(1/(h+1)\) if \(h\) is even, since the center rank amongst those \(h+1\) labels is uniform. Equivalently, use the same auxiliary \(u\) in every leaf factor and average uniformly over \(u\in[-1,1]\). This averaging retains the even contact terms that would be lost by taking independent principal values.

These limiting star expressions are uniformly integrable. Near the endpoint corner use \(x=C/r,v=r^2\). Since all \(c_i\) are positive and distinct, the magnitudes of \(c_k+c_i\) and \(c_k-c_i\) are uniformly comparable over all leaves and rank permutations (fixed \(m\)). The logarithmic \(\operatorname{Li}_1\) difference is bounded by a constant times \(1+\log(1+(1-v)/(1-x))\) near \(x=v=1\): bound the moduli of its two complex log arguments by fixed multiples of respectively \((1-xv)+\delta\) and \((1-x)+\delta\), and their arguments by a constant. The dilogarithm is uniformly bounded there. After the star factors combine the rational denominator is bounded by \((1-x^2v)^{-2}\). If \(j>0\) there is at least one power of \(-\log v\), and if \(j=0\) the center has at least one power of \(-\log x\). This linear vanishing makes the corner integrable even with the indicated log-ratio powers. Away from that corner there are only integrable logarithmic powers; near \(x=0\) inversion gives growth at most logarithmic squared per leaf, accompanied by the measure factor \(x\). Thus dominated convergence applies to the integrated stars under the *common* phase prescription.

## The exact double integral and weight

Write \(T=-\log x,L=-\log v\). For \(p\in\{0,1\}\) set
\[
 D_p(x,v)=\Re\operatorname{Li}_{p+1}(1/x)-\operatorname{Li}_{p+1}(xv).
\]
Thus \(D_0=\log x+\operatorname{Li}_1(x)-\operatorname{Li}_1(xv)\) and
\(D_1=2\zeta(2)-\tfrac12\log^2 x-\operatorname{Li}_2(x)-\operatorname{Li}_2(xv)\), the ordinary inversion identities on \(0<x<1\). The Fourier normalization and residue factor give for \(m=2a+2\)
\[
 \mathcal B_{a,0,0}=
 -2^m m \sum_{\ell=0}^{m-1}\binom{m-1}{\ell}
 \sum_{q=0}^1\frac1{2^{m-\ell-q}}
 \int_0^1\!\int_0^1
 \frac{x T^q L^{m-\ell-q}}{(1-x^2v)^2}\,
 \frac12\int_{-1}^1(D_0+i\pi u)^{m-1-\ell}(D_1+i\pi u T)^\ell\,du\,dv\,dx .
\]
Here \(q\) marks whether the center has \(p_i=1\), and \(\ell\) counts those marks among leaves. Indeed the radial substitution gives \(C\,dC\,dr/r=x\,dx\,dv/2\); the \(m-1\) leaf denominators and numerator produce exactly the square denominator. The average is a finite real polynomial, using \((i\pi)^{2d}=(-6\zeta(2))^d\).

The numerator has homogeneous formal weight \(2m-1\). Integrate by parts in \(v\) using \(\partial_v[(1-x^2v)^{-1}]=x^2(1-x^2v)^{-2}\). At each fixed generic \(x\) take the ordinary regularized finite coefficients of the boundary terms; the total original integral in \(v\) converges. The upper boundary factor \(1/[x(1-x^2)]\) is a sum of simple outer poles \(0,\pm1\); the lower boundary factor is \(1/x\). In the remaining integral the derivative introduces only \(v=0\) and \(1/x\), since the \(v\)-dependent polylogarithms are at \(xv\). After multiplying by \(1/[x(1-x^2v)]\), partial fractioning introduces the additional letter \(1/x^2\) in \(v\); its coefficients are only combinations of \(1/x\) and \(1/(x-1)\). The derivative loses one unit of weight and the \(v\)-primitive adds it back. The outer parameter reduction now uses the same four-letter varying alphabet \(0,1,1/x,1/x^2\) and outer alphabet \(0,\pm1\) as the logged theorem. Tangential initial values at \(x=0\) and the last integration provide a homogeneous level-two weight \(2m\) construction. The proof does not equate ordinary numerical and motivic weights.

At 96 clustered Gauss nodes, independent integration of this exact double formula gives \(71.50608179655062\) for \(m=4\) and \(-705.9753773079574\) for \(m=6\), versus previous direct-plane checks \(71.50608179656193\) and \(-705.9753773105792\). This is a numerical normalization control, not an arithmetic fit.

The [exact word replay](period_even_dilog_bare_euler_word_replay.py) verifies all 258 formal product coefficients in the four-dilogarithm control and all 3,790 in the six-dilogarithm case. Their independent midpoint path evaluations agree with direct-plane quadrature. No ordinary-MZV expansion of the unlogged six-dilogarithm moment is asserted here.
