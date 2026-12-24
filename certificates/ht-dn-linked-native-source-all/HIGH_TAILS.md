# Complete omitted-coefficient tail appendix, projective source floors 112 and 200

This appendix is source-independent in its coefficient sign proof: floor 112 and floor 200 require separate exact finite polynomial runs but the same shape-tail lemma. It covers only the positive linked fixed-source DN scalar. The rational table endpoint substitutions and the S-radical comparisons below were checked by exact integer cross multiplication, not a grid.

## Native modal representation, posterior and adjacent ratios

Use the exact three-term positive Gamma/Laplace generator and normalization from the published POSITIVE-LAPLACE-SOURCE.md and Catalan generator. Write κ=X/(2−X), W=1−κ, v=log κ, u=1−X, N_j=2j+3. Apart from j-dependent factors,
\[
g_j=(1+\kappa)^2\sum_{r=0}^2 a_rL_{4-r,j},\qquad
a_0=W(1-\kappa^2)(1+2N_j\kappa),\
a_1=W[2+(2N_j+1)\kappa+4N_j\kappa^2],\
a_2=2N_j\kappa^2.
\]
Here \(L_{m,j}/K_j(0)=\ell_{m,j}=\int s^{m-1}e^{-\kappa s} \mathbb E e^{-s^2/(4A)}\,ds/\Gamma(m)\), \(A\sim\mathrm{Gamma}(j+1/2)\). The exact endpoint amplitude is \(g_j(1)=(48/5)(2j)!/[4^j j!(j+2)!]\). Put \(A_j=g_j(X)/g_j(1)\) and \(r_i=A_{i+1}/A_i\).

The Gamma adjacent ratio for any normalized Laplace atom lies in \([1,1+m/(2(j+1/2))]\): write its inner integral in A as F, use \(0\le A F'(A)\le(m/2)F(A)\) after \(s=\sqrt A r\), and apply Gamma size bias and integration by parts. Its adjacent ratio is at least that for the endpoint atom \(m=2,\kappa=1\): the ratio of inner integrals is nondecreasing in A, because higher A tilts s upward, and \(s^{m-2}e^{(1-\kappa)s}\) is increasing. Finally \(a_r/N_j=\alpha_r+\beta_r/N_j\) with nonnegative coefficients, so its adjacent ratio is at least \(N_j/(N_j+2)\). These give the exact common bounds
\[
 (i+1.5)/(i+2.5)\le r_i\le(i+2.5)/(i+.5).
\]
On κ≥1/2 each \(\beta/\alpha\le5/4\), so the lower bound improves to \(1-(5/2)/[N_i(N_i+2)]\).

## Pair RMS and rare event

The conditional symmetric pair law j+k=n is a tilt by \(A_j A_k\) of \(h_n(j)\propto\binom{n+2}{j}\binom{n+2}{n-j}\). Its birth and death rates are \(b_j=k(k+2)/r_{k-1}\), \(d_j=j(j+2)/r_{j-1}\), with zero boundary rates. For \(D=j-k\), stationarity gives \(\mathbb E[D(b-d)+b+d]=0\). For \(D\ge0\), use the stated improved lower ratio for the upward correction and the stated upper ratio for the downward correction \((i+.5)/(i+2.5)\) to get \(b-d\le-(n+1.5)D+1.5n+2.5\), \(b+d\le(n^2+D^2)/2+3n+3\). Therefore \((n+1)\mathbb ED^2\le n^2/2+3n+3+(1.5n+2.5)\mathbb E|D|\), giving for \(n\ge4\) the RMS bound \(.85+\sqrt{n/2+3.4}\). If κ≥1/2 the upward correction is at most \(5/8\), from \((5/2)k(k+2)/[(2k+1)(2k+3)-5/2]\). The inequalities become \(b-d\le-(n+1)D+n+1.625\), \(b+d\le(n^2+D^2)/2+2n+1.25\), and the RMS bound improves to \(.625+\sqrt{n/2+2.225}\). The tables only use \(n\ge20\).

To bound rare pairs, on the outward half \(j\ge\lceil n/2\rceil,\ k\ge1\) the actual outward likelihood ratio is bounded by the base ratio at j−1. Indeed
\[
 \frac{k(k+2)(k+1.5)}{k+.5}\le(k+1)(k+3),\qquad
 \frac{j+2.5}{(j+.5)(j+1)(j+3)}\le\frac1{j(j+2)}.
\]
Thus the absolute count distance is stochastically dominated by the base distance shifted by one. For even n the shifted comparator’s first outward ratio gains, rather than loses, the factor of two for the folded central atom; its farther support only strengthens stochastic dominance. The base D is a size-n draw without replacement from equal plus and minus populations. Maclaurin’s inequality gives its mgf bound \((\cosh a)^n\le e^{na^2/2}\). Consequently at β=1/4,
\(\varepsilon=\mathbb P(\min(j,k)<n/4)\le2e^{-(n/2-2)^2/(2n)}\le12(.9)^n\)
for every listed cutoff and later n. At β=8/25 the same proof gives \(12(.938)^n\).

## Bounds L, R, M and normalized coefficient test

Define the weighted latent shape score without the common factor \(2\log(1+\kappa)\). The m=2,3,4 component scores lie respectively in \([0,2W],[-(3W+\kappa),2W],[-(4W+2\kappa),2W]\). This follows from the explicit positive polynomial factors, their endpoint log derivatives, and \(0\le\kappa\mathbb E_m s\le m\). For the m3 and m4 weights relative to m2, decreasing \(K_j\) gives successive \(\ell_{m+1}/\ell_m\le1/\kappa\); using \(N_j^{-1}\le1/3\) gives
\[
 \ell_1^*=W[(2+\kappa)/(6\kappa^3)+1/\kappa^2+2/\kappa],\qquad
 \ell_0^*=W(1-\kappa^2)[1/(6\kappa^4)+1/\kappa^3].
\]
Each rare component weight is at most \(p_i=\ell_i^*/(1+\ell_i^*)\). Thus the modal residual range is bounded by
\[
 R_*(\kappa)=\min\{6-4\kappa,\ 2W+(4W+2\kappa)p_0+(3W+\kappa)p_1\}.
\]
All terms on the right are nonincreasing in κ. In the centered adjacent-L proof, use the larger full latent range \(6-4\kappa\), not \(R_*\).

A general bound for \(M=u^2D_X^2\log g_j\) is \(9/4+(6-4\kappa)^2/4\). Indeed \(uD_X=W\partial_v\) and \(u^2D_X^2=W^2\partial_v^2+\kappa W^2/(1+\kappa)\partial_v\). The positive intrinsic terms are at most \(3W^2\), or at most \(W^2(1.5+3\kappa/(1+\kappa))\le1.5\) before using variance. This uses the degree-two log variance ≤1, common prefactor curvature ≤1/2, coordinate term with total score ≤3, and nonpositive Laplace log curvature. The mixture variance is bounded by the square of half the latent range. Near the right edge, centering every latent score at W gives the stronger uniform bound
\[
 M_{\rm right}=4W^2+p_1[(1+3W)^2-W^2]+p_0[(2+3W)^2-W^2].
\]
It decreases with κ and directly verifies the four near-right M rows beginning at X=31/32. In the final row use .062, a relaxed bound relative to the older .055; the final endpoint estimate still has >1 strict margin.

For the sharp moving-left M used in the first three floor-112 rows, compare each component score to the m4 score at the same j. The relative m3 and m2 scores satisfy \(e_1\in[-.2,1+\kappa]\) and \(e_2\in[0,4-3\kappa+2\kappa^2]\). For m3, the positive-polynomial ratio to m4 is \(f=1+2\kappa+W/(1+2N_j\kappa)\). With \(\alpha=2N_j\kappa\) its possible negative weighted derivative is bounded by \(\alpha/[(1+\alpha)(2+\alpha)]<.2\); its upper weighted derivative plus the removed endpoint factor is at most \(2\kappa\). The Laplace contribution is between 0 and W by \(M_{m+1}-M_m=\operatorname{Var}_m(s)/M_m\le1/\kappa\). For m2 the positive-polynomial and removed endpoint contributions are at most \(2W+\kappa+2\kappa^2/(1+\kappa)\) and the Laplace shift at most \(2W\), giving the stated range. \(M_m\) here is the Laplace atom mean, not the curvature bound M. The mean/variance comparison with Gamma of matching shape and mean follows from the single-crossing likelihood argument in the positive Laplace proof. Also \(\ell_2/\ell_4\le(1+\kappa)^2\) by the finite positive polynomial times \(e^{-s}\) half-integer kernel representation. Therefore the m2 weight is at most \(\gamma/(1+\gamma)\), \(\gamma=\kappa(1+\kappa)/(1-\kappa)^2\). Center the two relative ranges at \((.8+\kappa)/2\). For lower and upper κ at a shape chart, set \(F=(1.2+\kappa_+)/2,\ E=3.6-3.5\kappa_-+2\kappa_-^2\). The curvature bound is \(.25+8\kappa_++2\kappa_+^2+F^2+[\gamma(\kappa_+)/(1+\gamma(\kappa_+))](E^2-F^2)\). The intrinsic bound here uses the sharper m3 polynomial log variance \(\le .25+4\kappa\) (its quadratic atom has probability at most \(2\kappa\)); the common prefactor and coordinate change give the remaining \(4\kappa+2\kappa^2\).

The centered L formula, with \(j=\beta n\) as a real evaluation point and \(W=1-\kappa\), is
\[
 d(j)=\frac{5\sqrt2}{2}\frac{(j+5/2)^{3/2}}{j^2-1/4},\quad
 \mathcal R=\frac{1+5/[\kappa^2(j^2-1/4)]}{1-2/[\kappa(2j+3)^2]},
\quad
 L=W\min\{\kappa d(j),10/[\kappa^2(j^2-1/4)]\}
 +4W/[\kappa(2j+3)^2]+(6-4\kappa)(\mathcal R-1)/4.
\]
For each table row replace every factor by its outward endpoint bound (use κ upper for \(\kappa d(j)\); use κ lower in the denominators, W and latent range). For the adjacent Laplace comparison and likelihood-ratio total variation, see [the adjacent modal slope derivation](MODAL_SLOPE.md). The reversible-pair and right-dominant bounds used here are given above. The table includes the sharper lower-left curvature guards. An executable finite sign test does not replace any of these omitted-coefficient estimates.

Exact conditional symmetrization bounds \([s^n]C/[s^n]q^2\), \(s=\lambda^2\), by −n/2+M/X plus a pair-square correction. For table code C use
\[
 \frac{(X+L)^2 S(n)^2}{2X}+12(.9)^n\,\frac{(Xn+R)^2}{2X},
\]
with β=1/4. For code G use the unconditional correction \((XS(n)+R)^2/(2X)\). Here \(S(n)=b+\sqrt{n/2+c}\), with (b,c)=(.85,3.4) if the shape chart begins below 2/3 and (.625,2.225) otherwise. At the cutoff \(n=N\) use the displayed rational upper S. Both expressions are convex in X with chart constants fixed. After division by n the bounds decrease for \(n\ge N\): for C use \((X(n+1)+R)^2/(n+1)\le (1+1/n)(Xn+R)^2/n\); for G use \((XS(n)+R)/\sqrt n\) decreasing. Every endpoint at \(n=N\) below is strictly below −1. Thus each higher coefficient is strictly negative. In particular the proof does not use a mesh of source values.

## Complete high-floor cutoff table

The first six records are three rows specific to each floor. The subsequent fourteen shape records are common except the last, used only at floor 112. The three columns after N are the centered slope bound, conditional RMS upper at N, and R. Dash means the unconditional G formula does not use L.

| Floor | X left | X right | N | L | S | R | M | test |
|---|---|---|---:|---:|---:|---:|---:|:---:|
|112|13/50|29/100|153|.3044|9.7887|5.403|4.206|C|
|112|29/100|33/100|143|.2952|9.5045|5.322|4.790|C|
|112|33/100|3/8|133|.2839|9.2107|5.210|5.442|C|
|200|13/50|29/100|181|.2349|10.5403|5.403|9.547|C|
|200|29/100|33/100|166|.2377|10.1452|5.322|9.330|C|
|200|33/100|3/8|150|.2415|9.7044|5.210|9.035|C|
|both|3/8|1/2|135|.2366|9.2703|5.077|8.694|C|
|both|1/2|5/8|100|.1856|8.1576|4.667|7.695|C|
|both|5/8|2/3|85|.1193|7.6250|4.182|6.622|C|
|both|2/3|3/4|82|.0995|7.1996|4|6.25|C|
|both|3/4|4/5|82|.0592|7.1996|3.6|5.49|C|
|both|4/5|17/20|82|.0426|7.1996|2.991|5.028|C|
|both|17/20|9/10|115|–|8.3532|2.096|4.566|G|
|both|9/10|37/40|75|–|6.9278|1.275|4.11|G|
|both|37/40|19/20|111|–|8.2227|.913|3.887|G|
|both|19/20|31/32|88|–|7.4240|.583|3.668|G|
|both|31/32|63/64|62|–|6.3892|.355|.879|G|
|both|63/64|95/96|22|–|4.265|.175|.22|G|
|both|95/96|127/128|21|–|4.195|.116|.098|G|
|112|127/128|319/320|20|–|4.125|.087|.062|G|

## Compact λ in [64,86]: self-contained omission envelopes

Exact published code dependency is certificates/ht-dn-linked-native-source-fifty-six-to-sixty-four/{base.py,oldbase.py,check.py}; its README states both majorants. All new source slabs use the same pointwise analytic estimates with the exact new upper endpoint \(\Lambda\), not a numerical extrapolation.

**Global.** Let \(T=j+3\), \(j\ge115\). For m=2,…,6, exact Gamma moments and Lyapunov give \(\ell_m(\kappa)\le\ell_m(0)\le2T^{m/2}\). Also \(\ell_2(1)\ge1-3/[2(j-.5)]>1/2\) by \(e^{-x}\ge1-x\) and \(\mathbb EA^{-1}=1/(j-.5)\). Normalize \(A_j=\sum_r p_r(\kappa)\ell_{4-r}(\kappa)/\ell_2(1)\), \(p_r=(1+\kappa)^2a_r/(8N_j)\). The sum of the coefficient ℓ¹ norms of these three polynomials is less than 13 (separately ≤14/3, 7, 1), with degree ≤6, so their first and second derivative norm sums are ≤78 and ≤390. Using \(\ell'_m=-m\ell_{m+1}\), \(\ell''_m=m(m+1)\ell_{m+2}\) and \(|\kappa'_X|\le2,|\kappa''_X|\le4\) gives \(|A_j|\le52T^2, |A_j'|\le1040T^{5/2}, |A_j''|\le22464T^3\). The endpoint formula gives \(g_j(1)\le11/T^2\) by the central binomial bound, even for \(j\ge47\). Thus \(|g_j|\le572,|g_j'|\le11440\sqrt T,|g_j''|\le247104T\). For \(q_j=u^j g_j\) the derivatives are at most \(572,1716T,5332T^2\) in absolute magnitude, using \(T>100\). From \(B=uq,\ V=(1-3X)q+Xu q'\), all four fields \(V,V',B,B'\) per mode are bounded by \(5400T^2<(2j+4)^5\). Multiplying by \(\Lambda^{2j}/(2j)!\), the omitted sum beginning at \(J=N_G+1\), \(n=2J\), is bounded by
\[
 \frac{\Lambda^n(n+4)^5}{n!(1-r)},\qquad
 r=\frac{\Lambda^2}{(n+1)(n+2)}\left(\frac{n+6}{n+4}\right)^5 .
\]
The ratio decreases later. The fixed scripts assert \(r<1/12\) and tail \(<10^{-17}\) for the entire exact upper source endpoint. The narrow first range inherits the ratio rule and verifies its own exact tail at \(4097/64\).

**Right.** At \(X\ge15/16\), \(\kappa\ge15/17\), and \(u\le U=1/16\), one can eliminate any dependence of **this compact tail** on compensated derivative estimates. With the same normalized \(A_j=\sum p_r\ell_m/\ell_2(1)\), use \(\ell_m(\kappa)\le\kappa^{-m}\le(17/15)^6<3\) for \(m=2,\dots,6\) by dropping the Gaussian factor. For every \(j\ge47\), \(\ell_2(1)>1/2\). The same coefficient norm sums 13,78,390 and the derivative identities give \(|A_j|\le78,\ |\partial_\kappa A_j|\le780,\ |\partial_\kappa^2 A_j|\le7644\). Thus \(|A_j'|\le1560,\ |A_j''|\le33696\) in X. Differentiating \(q_j=u^jg_j\) yields bounds \(78u^j,\ (78j+1560)u^{j-1},\ (78j(j-1)+3120j+33696)u^{j-2}\), respectively, in units \(g_j(1)\). Then \(|V'_j|\le3|q_j|+3|q'_j|+u|q''_j|\), and the other three fields are smaller under this common polynomial majorant. Hence all four are bounded by \(g_j(1)\,u^{j-1}(78j^2+3276j+38610)\), certainly less than \(31000000\,(j+5)^2g_j(1)\,U^{j-1}\). Let \(a=\Lambda^2/4\), \(J=N_R+1\) and \(r=aU((J+6)/(J+5))^2/[(J+1)(J+3)]\). Summation with the exact endpoint coefficient gives the archived tail
\[
 \frac{(48/5)\,31000000\,(J+5)^2 U^{J-1} a^J}{J!\,(J+2)!\,(1-r)}<10^{-24}.
\]
Left/right charts use their own field bounds; rescaling the X derivative to the chart coordinate multiplies it by U≤1. A uniform pointwise omission bound can be enclosed in every interval Bernstein control coordinate: at a given point use the same omitted value in each coefficient, since the Bernstein basis sums to one. No claim is made that the infinite omitted field has shape coefficients at the finite degree. The directed product envelopes include this uncertainty.
