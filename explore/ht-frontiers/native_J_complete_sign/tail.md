# Direct physical sign of the native J integrand from b=81, with a cutoff-tail interval

**Results.** Fix the original compensated Gaussian \(a=-1\) and normalized physical \(\mathcal A=(96\sqrt\pi/5)xF_H\). For the **unit-cutoff renormalized native equality density** \(j(b)=\partial_w f_w(b)|_{w=1}+k\,\mathbf1_{b\ge1}/b\),
\[
 \boxed{\quad j(b)>.005\,b^{-3/2}\ \ (b\ge81),\qquad
           .0229<\int_{81}^{\infty} j(b)\,db<.202 .\quad}
\]
This reduces the remaining independent enclosure of J to its compact physical integral on \(0\le b\le81\). No grid, independent-sign mixture replacement, or new compact numerical evaluation is used. It is not a sign of the full unrenormalized derivative.

Use the original fixed-b decomposition in the published `MIXED_EAR_DN_GAUSSIAN_RENORMALIZED_J_SECOND_TAIL.md` (in `explore/ht-frontiers/mixed_two_odd_boundary/gaussian_radius_covariance/`):
\[
 j(b)=B' U_1+BQ-k_0\sqrt b\,(B-cb^{-3/2}),
 \quad Q=\dot U_1-U_1+k_0\sqrt b,\quad k_0=H_1K_0,\quad k=c k_0 .
\]
Here \(B=\mathcal B_1(b)\), \(B'=\partial_w\mathcal B_w(b)|_1\) at fixed native b, \(c=4/(5\sqrt\pi)\in(.451,.452)\). The exact reflected plateau combination
\[
D_\infty=-\frac{257\pi}{4096}\operatorname{erf}(1)-\frac{335\sqrt\pi}{6144e}+\frac{203\pi}{768}\operatorname{erfc}(1),
\qquad Q_\infty=D_\infty+\frac{19\pi}{64e}\int_0^1e^{q^2}dq
\]
gives \(.4285<Q_\infty<.435\) with \(Q_\infty=(U_0^-)'(1)-U_0^-(1)-G_h\). The lower follows from \(\operatorname{erf}(1)<.843\), \(\operatorname{erfc}(1)>.157\), \(\sqrt{\pi}<1.773\), \(.367<e^{-1}<.368\), and the first five nonnegative terms of the last integral. For the upper use the exact expression for the plateau derivative (<−.067) with \(\operatorname{erf}(1)>.84,\ \pi>3.14,\sqrt\pi>1.77,e^{-1}>.367,\pi<22/7\), and the prior exact smoothing bound \(-G_h<.502\).

## 1. The shape counterterm is favorable above b=8

The actual physical shape is \(B=A_{\rm act}-M\) with \(M\ge0\) by the positive pin-survival measure. The precise fair active formula uses \(q\sim{\rm Beta}(3/2,7/2)\):
\(A_{\rm act}=\frac12\mathbb E(e^{-4bq}+e^{-4b(1-q)})\).
Let \(\mathsf C=1/(2B(3/2,7/2))\). On the first ray, \((1-q)^{5/2}\le1-q\). Therefore the gap below \(c b^{-3/2}=\mathsf C\int_0^\infty q^{1/2}e^{-4bq}dq\) is at least \(\mathsf C(2/5)e^{-1}(4b)^{-5/2}\), by restricting the \(q^{3/2}\) loss integral to \(0\le q\le1/(4b)\). The second fair ray is at most \(\mathsf C\Gamma(7/2)(4b)^{-7/2}\), by setting \(r=1-q\) and omitting the bounded factor \((1-r)^{1/2}\). For \(b\ge8\) the first gap wins since \(4b>(5e/2)\Gamma(7/2)\). Thus \(B\le c b^{-3/2}\), and the term \(-k_0\sqrt b(B-cb^{-3/2})\) is nonnegative on the range of interest.

Use also the published actual fair-rate bounds
\[
 B \ge b^{-3/2}\big[c(1-15/(16b))-3b^{-3/4}-1.2/b\big],
 \qquad 0\le B'\le3b^{-9/4}.
\]
They retain the physical signed correlation; the nonnegative width derivative also follows directly from the real positive pin. On the right below, put \(p_0=.451,\ p_1=15p_0/16+1.2\) so \(B/b^{-3/2}\ge p_0-p_1/b-3b^{-3/4}\) for \(b\ge81\).

## 2. Signed ear envelope, both directions

At equality use \(r=L/(b+L)\), \(q_L=L/(L+d)\), \(F=1/2+\theta\), and the true fixed-b D kernel obeying \(\dot K_D/K_D=1-5r\). For the plus Gaussian \(\mu_+=1\), so its contribution to \(\dot U_1-U_1\) is negative with kernel multiplier \(5r+2q_L\theta\). Use \(\sqrt{q_L}e^{-q_L}\le1/\sqrt{2e}<.43\) and explicit angular integrals \(\int F^4=121/80,\ \int\theta F^4=547/480\). The D radial mass of \(L^{-1/2}\) is \(K_D^0/\sqrt b\), \(K_D^0=B(1/2,9/2)=35\pi/128\), and its normalized r mean is \(1/10\) by the beta law. Thus the adverse plus Gaussian magnitude is less than
\(.43(K_D^0/2)[(121/80)/2+2(547/480)]/\sqrt b<.57/\sqrt b\).

The minus Gaussian retains \(e^{-4L}\). Its fixed-b derivative-minus-value multiplier is \(-5r+2q_L\mu_-\theta-4L\), \(|\mu_-|\le1\). With \(K_D\le1/b\), \(1/\sqrt{L+d}\le L^{-1/2}\), its magnitude is at most
\((121/160)b^{-1}\int e^{-4L}L^{-1/2}(7+4L)dL<5.1/b\).
For an **upper** bound on this contribution discard the favorable \(-5r-4L\), giving \(<(121/160)(2/b)\int e^{-4L}L^{-1/2}<1.35/b\).
The unsubtracted positive D ear itself satisfies \(0<D\le .3/\sqrt b+.7/b\), by the same plus angular maximum and minus exponential. The equality primitive has no plus term in the value itself; the minus component is nonpositive and bounded below by its plateau \(-P_\infty>-.495\), because \(K_P\le1\) and the angular sign is negative by reflection. Thus \(-.495<U_1\le D\).

For the plus-primitive smoothing, its adverse difference from plateau is the positive integral \(\int(K_P-1)g(L)dL\), where \(g(L)=L^{-1/2}\int F^3[h(\sqrt{q_L})-h(1)]d\theta\le0\). The simple bound \(0\le-g(L)\le (23/240)L^{-3/2}\) follows from \(1-\sqrt{q_L}\le d/(2L)\), \(h'\le1\), and \(\int F^3d=23/120\). Its positive integral is \(<(23/240)8K_D^0/\sqrt b<.66/\sqrt b\), by the original \(K_P=(1+L/b)^{-4}\) substitution \(L=b x\) and one integration by parts. For an upper Q estimate one may instead discard this loss.

For the last, reflected minus-primitive residual, write the exact plateau bare density as \(\ell_w(L)=(1+w)e^{-4wL}I_-(w,L)/\sqrt L\). Its contribution minus the plateau derivative combination is
\(\int (K_P-1)(\ell'_1-\ell_1)dL+\int \dot K_P\ell_1dL\).
The second term is favorable for a lower bound (both factors nonpositive). The first absolute value is at most
\[
 \frac4b\int_0^\infty e^{-4L} L^{1/2}(3.05+10L)\,dL<3.1/b,
\]
using the exact differentiated primitive, \(|I_-|\le\int F^3=5/4,\ |I_-'|\le\int\theta F^3=71/80<.9\). For the upper bound the favorable term costs at most
\((4/b)(5/2)\int e^{-4L}L^{1/2}<1.11/b\). Thus all physical ear comparisons give
\[
 Q_\infty-\frac{1.23}{\sqrt b}-\frac{8.2}{b}\ \le Q(b)\le\
 Q_\infty+\frac{5.6}{b}.
\]
These are exact upper/lower algebraic-envelope constants: the strict elementary decimal comparisons follow from \(\pi<22/7\) and the Gamma half-moments of \(e^{-4L}\).

## 3. Strict sign and explicit cutoff interval

For \(b\ge81\) the lower normalized shape \(p_0-p_1/b-3b^{-3/4}\) and lower ear \(.4285-1.23/\sqrt b-8.2/b\) are positive and increasing. Use \(B'U_1\ge-1.485b^{-9/4}\) and drop the favorable counterterm. At \(b=81\), \(b^{1/2}=9\), \(b^{3/4}=27\); exact rational evaluation gives
\[
 (p_0-p_1/81-3/27)(.4285-1.23/9-8.2/81)-1.485/27
       >.00596>.005.
\]
The normalized lower bound increases afterwards. To integrate a stronger bound, expand that same product, dropping only the positive cross corrections. With \(q_0=.4285\) this gives the tail lower
\[
 2p_0q_0/9-p_0(1.23)/81
 -(p_0(8.2)+p_1q_0)\frac2{3\cdot729}
 -(3q_0+1.485)\frac4{5\cdot243}>.0229 .
\]

For the upper use \(B Q\le .452 b^{-3/2}(.435+5.6/b)\), \(B'U_1\le 3 b^{-9/4}(.3/\sqrt b+.7/b)\), and the bounded actual counterterm. The multiplier is \(k_0=25\pi h(1)/64<.92\), not \(k=c k_0\); the inequality uses \(\pi<22/7\) and \(h(1)\le1-1/3+1/10-1/42+1/216\):
\[
 0\le-k_0\sqrt b(B-cb^{-3/2})
 \le .92\left[(15(.452)/16+1.2)b^{-2}+3b^{-7/4}\right].
\]
All terms integrate explicitly from 81, giving
\[
 .452\left(\frac{2(.435)}9+\frac{2(5.6)}{3\cdot729}\right)
 +\frac{.9\cdot4}{7\cdot2187}+\frac{2.1\cdot4}{9\cdot19683}
 +.92\left(\frac{15(.452)/16+1.2}{81}+\frac4{27}\right)<.202 .
\]
Thus \(J=\int_0^{81}j+\) a directed positive tail in \((.0229,.202)\), without relying on an unquantified asymptotic remainder for the compact cutoff. This proof does not imply positivity of the entire compact integrand.
