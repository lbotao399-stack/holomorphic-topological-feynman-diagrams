# Full mixed-K5 positive cube cutoff: the second term is log squared

> **Physical edge labels.** The [strict position reduction](K5_MIXED_CYCLE_STRICT_POSITION_EDGE_DELETION.md) identifies `2244343341` with `J[2122212422]` on finite labels `1,2,3,4,5` in lexicographic order after sending vertex `0` to infinity. Use `(x,y,u)=(2,1,3)` and `(A0,A3,A5)=(0,4,5)`, with `0` recovered by spherical compactification. The three moving powers are `2,2,1` on `xy,xu,yu`; the powers to `A3` are `1,2,4`. Thus the edge assignment in this asymptotic derivation is the physical one. The independent numerical lower replay is a separate checker audit.

In physical \(P+Q\) units, let \(L_K\) be the full difference between the exact norm and the positive cube truncation of the three moving-edge binomial factors at \(K\). With the established conventions (moving doubled powers \(2,2,1\), moving sites \(x,y,u\), exponent-two edges \(xy,xu\)), the expansion is
\[
 L_K=\frac{2\sqrt{\pi}}{3K}
       +\frac4{27\pi}\frac{(\log K)^2}{K^{3/2}}
       +O\!\left(\frac{\log K}{K^{3/2}}\right).
\]
This is an asymptotic result, not a finite-K enclosure. The new term comes from the exponent-two edge \(xu\) at anchor \(A_3\). It is not the single-log exterior coefficient of the different edge \(xy\).

## Local conditional estimates and the log-squared coefficient

Send \(A_0\) to infinity, \(A_3\) to 0 and \(A_5\) to \(e\), \(|e|=1\). The Euclidean measure has coefficient \(1/(1024\pi^9)\) in spherical norm units; its denominator is
\[
 |x|\,|y|^2|u|^4|x-e|^2|y-e|^2|u-e|^2
 |x-y|^2|x-u|^2|y-u|.
\]
The \(xu\) cutoff tail exactly multiplies by \((1-|h|^2/[(1+|x|^2)(1+|u|^2)])^{K+1}\) with \(h=x-u\). Put \(s=|h|\) and \(r=|x|\). In a fixed small chart \(r<a\), the range \(2s<r<a\) has conditional third-site integral
\[
 \int_{\mathbb R^5}\frac{d^5y}{|y|^2|y-e|^2|y-x|^2|y-u|}
   = |S^4|\log(1/r)+O_a(1).
\]
For \(|y|>4r\) but \(|y|<1/4\), replace the denominator by \(|y|^5\), with relative error \(O(r/|y|+|y|)\), whose radial integral is bounded. The \(|y|\le 4r\) part scales by \(r\), with all local estimates uniform: the \(0\) pole stays away from the pair and the adjacent pair powers sum to three. The rest is bounded by integrability at \(e\) and infinity. The exterior factors of \(x,u\), other than \(|h|^{-2}\), are \(r^{-5}[1+O(s/r+r)]\). Their conditional integral in \(x\) on this range is therefore
\[
 \tfrac12 |S^4|^2 [\log(1/s)]^2 +O_a(\log(1/s)).
\]
The error bound includes the \(s/r+r\) terms by direct radial integration. For \(r\le2s\), scale both local variables by \(s\). The x external powers sum to five; the y factors have total power five. The scaled bounded integral is finite even at individual \(0,h/s\) poles (all single exponents are below five, and on any joint local singularity at only one of the two separated centers the combined exponent is below ten); the remaining y annulus grows at most logarithmically. Thus this innermost region adds only \(O(\log(1/s))\).

The exact geometric multiplier may be replaced in this cap by \(e^{-Ks^2}\) at order \(O(K^{-3/2}\log K)\) or better. Its difference is at most \(C e^{-cKs^2}[Ks^2(r^2+s^2)+Ks^4+s^2]\); a factor \(r^2\) removes the x logarithm, and the extra \(s^2\) terms are subleading. Finally the angular h factor is \(|S^4|\) and
\[
 \int_0^\infty s^2 e^{-Ks^2}[\log(1/s)]^2\,ds
    =\frac{\sqrt\pi}{16}K^{-3/2}(\log K)^2+O(K^{-3/2}\log K).
\]
Using \(|S^4|=8\pi^2/3\), the spherical coefficient is \(1/(1728\pi^{5/2})\); conversion by \(256\pi^{3/2}\) gives \(4/(27\pi)\).

## Control of the other one-edge contributions

Here is the exact power-counting support of the error estimates. For a designated pair \(\{i,j\}\), let \(A\) denote the sum of its two weights to the given anchor; \(B\) denotes the sum of the remaining site's weight to that anchor and its two edges to the designated sites. Condition on \(s=|h|\) in a fixed anchor stereographic chart; take \(r=|x_i|\). In the annulus \(2s<r<a\), the third integration is bounded by a constant times \(1\) if \(B<5\), \(1+\log(1/r)\) if \(B=5\), and \(r^{5-B}\) if \(B>5\). This follows by splitting the third point at \(|y|=4r\): the outer radial exponent is \(4-B\), and the inner rescaled ball has finite integral by separation of anchor and adjacent pair, with adjacent powers at most four. Exterior anchor factors simply multiply by uniform constants on each disjoint chart, and third-point excursions to the other anchors are bounded. On \(r\le2s\), the same rescaling by \(s\) gives conditional x integral \(O(s^{5-A})\) for \(B<5\), \(O(s^{5-A}(1+\log(1/s)))\) for \(B=5\), and \(O(s^{10-A-B})\) for \(B>5\). In the rescaled compact integrals, \(i,j\) positions differ by one. Each moving singleton has power below five; a two-variable cluster at a fixed center has total at most 8 because only one designated site can coincide with that center and the third site. At a free joint coincidence the internal adjacent weight is at most four. This proves uniform scaled integrability, including all orientations. Away from fixed anchor caps, there is no singular exterior factor for the pair, and the integrated third-point factor is uniformly bounded by the same local radial estimates using adjacent weights at most four.

The \((A,B)\) arrays at anchors \(A_0,A_3,A_5\) are:
- \(xy\): \((6,4),(3,7),(4,5)\).
- \(xu\): \((4,6),(5,5),(4,5)\).
- \(yu\): \((4,7),(6,5),(4,6)\).

Thus for \(xu\) the two other caps give at worst a conditional \(O(1+\log(1/s))\); for \(yu\) all caps give at worst \(O(s^{-1}(1+\log(1/s)))\). The relative binomial tail for exponent one is bounded by \(z^{K+1}\): \(c_{m+K+1}\le c_m\) for the decreasing \((1-z)^{-1/2}\) coefficients, then sum and divide by \((1-z)^{-1/2}\). Consequently \(yu\)'s cutoff integrates \(s^3\) times its conditional bound times \(e^{-cKs^2}\), giving \(O(K^{-3/2}\log K)\). Fixed large spherical chords are exponentially small under the finite original norm. These bounds also justify removing all non-\(A_3\) regions from the new \(xu\) asymptotic.

The dominant \(xy\) tail needs a sharper error than the earlier \(O(K^{-5/4})\). Near \(A_0\) use the chart sending \(A_3\) to infinity and \(A_0\) to zero. The third-site amplitude
\[
 F(x,y)=\int |v|^{-1}|v-e|^{-2}|v-x|^{-2}|v-y|^{-1}\,d^5v
\]
satisfies the full two-variable bound \(F(x,y)=F(0,0)+O(\eta)\), \(\eta=\max(|x|,|y|)\). In \(|v|\le 4\eta\) the integral costs \(O(\eta)\) uniformly (Hölder \(4,2,4\) gives three translated power-four integrals). In \(4\eta<|v|<1/4\), Taylor expand the moving factors. The linear term times the constant part of \(|v-e|^{-2}\) is odd on each centered shell and integrates to zero. Its remaining smooth-anchor variation is \(O(\eta|v|^{-4})\); the Taylor second-order remainder is \(O(\eta^2|v|^{-6})\), both integrating to \(O(\eta)\). Outside this local ball the derivative is absolutely bounded in integral. This removes the spurious logarithm of the absolute-gradient estimate.

Replacing \(F\) by its exact origin value and the two other smooth-anchor pair factors by their origin values therefore costs, at fixed \(|h|=s\), at most \(O(1+\log(1/s))\) in the pair convolution. Indeed outside \(2s\) the extra O(r) changes the radial integrand from \(r^{-2}\) to \(r^{-1}\); inside \(2s\) the base \(s^{-1}\) costs only constant times the extra \(s\). The omitted exterior of the replacement's whole-Euclidean convolution has bounded conditional mass. Replacing the exact tail factor by its Gaussian costs the same or better by the preceding \(O(r^2+s^2)\) estimate. Outside \(A_0\), the upper bounds from the array give at worst \(O(1+\log(1/s))\). Hence \(xy\) has its previously computed \(2\sqrt{\pi}/(3K)\) term with error sharpened to \(O(K^{-3/2}\log K)\).

## Overlap between omitted edges

For the three nonnegative relative tails \(R_e\), the full relative loss is \(1-\prod_e(1-R_e)\). Dropping the \(yu\) term changes the integrated loss by at most the whole \(yu\) loss, so only the \(xy,xu\) overlap needs explicit treatment. In the \(xu\) proof the only log-squared sector was
\[
 |h_{xu}|=s,\quad 2s<|x|=r<a,\quad 4r<|y|=t<1/4.
\]
Everywhere else the positive \(xu\) tail alone was already \(O(K^{-3/2}\log K)\). In this sector, the additional \(xy\) geometric tail is at most \(\exp(-cKt^2)\), since \(|x-y|\ge 3t/4\). The would-be nested logarithms now obey the bound
\[
 \int_{2s}^{a}\frac{dr}{r}\int_{4r}^{1/4}\frac{dt}{t}e^{-cKt^2}
 \le \int_{8\sqrt K s}^\infty \frac{e^{-cv^2}}{v}
                   \log\!\frac{v}{8\sqrt K s}\,dv .
\]
After scaling \(s\) by \(K^{-1/2}\) this is integrable against \(s^2e^{-cKs^2}\,ds\), so this sector's overlap is \(O(K^{-3/2})\). The other overlaps involving \(yu\) are bounded by its full loss. This establishes the full-cube coefficient without double counting, and shows why an extrapolation from the \(xy\) exterior's single log would miss the actual second term.
