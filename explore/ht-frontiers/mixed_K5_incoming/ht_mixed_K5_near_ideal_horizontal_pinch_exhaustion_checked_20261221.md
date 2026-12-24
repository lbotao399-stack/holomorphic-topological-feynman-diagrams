# Uniform near-ideal horizontal-corridor tail for the actual anchor pinch

Canonical equal-disk imaginary threshold \(\alpha_0=\pi/(2a)\), with the actual finite angular amplitude and canonical site profiles. This proves a uniform exhaustion estimate at **both ideal ends of the \(A_0,A_3\) side within a fixed opposing horizontal corridor**. No assertion is made about the unrestricted center/orientation integral; in particular the \(A_5\) ideal end and nonhorizontal sectors are not covered here.

Use upper-half-plane coordinates with \(A_0=0,\ A_3=\infty,\ A_5=1\), and near the 0 end put
\[
 (x,z)=(pt,p),\quad 0<p<p_*,\quad |t|<t_* .
\]
Center area is \(dt\,dp/p\). Take the site directions in small opposite horizontal-angle windows, and both radial gaps
\(A=\cos(\alpha r_y),\ B=\cos(\alpha r_u)\) small and positive. Write
\(E=A+B,\ \lambda=A/E,\ \mu=B/E\).
All window sizes and \(p_*\) are fixed small constants. Profiles, angular cutoff and compact ancillary weights are as in the canonical finite integrand. Let the integral over the transverse coordinate and both site angles at fixed \(p,A,B\) be \(I(p,A,B)\). Then, with one ratio-integrable function
\[
 f(\lambda)=1+\lambda^{-1/2}(1+|\log\lambda|)^2+
                                  (1+|\log\mu|)^2,
\]
the following uniform estimates hold:
\[
 |I(p,A,B)|\le C f(\lambda)
 \begin{cases}
 p^3 E^{-4},&p\le C_0E,\\
 p E^{-2},&p>C_0 E ,
 \end{cases}
\]
where \(C_0\) is a sufficiently large fixed constant. The two regions describe merged and resolved near-ideal anchor scales. The estimate is on the complex, angle/transverse-integrated quantity, not on the absolute value of the original integrand.

## 1. Uniform model geometry, numerator and angular derivatives

With the usual upper-half-plane orthonormal frame, the three Busemann gradients are
\[
 g_0=\frac{(2t,1-t^2)}{1+t^2},\quad
 g_3=(0,-1),\quad
 g_5=\frac{(2p(pt-1),\,p^2-(pt-1)^2)}{(pt-1)^2+p^2}.
\]
Consequently \(g_5-g_3=(-2p+O(p^2),O(p^2))\), uniformly in the fixed corridor. In a horizontal angular window each of their two clustered cosine phases has essentially the same angular sign derivative, but their difference has magnitude comparable to \(p\). The own-anchor phase \(c_0\) and any convex combination of the two clustered cosines form a uniformly invertible map in transverse coordinate \(t\) and that site's angle: at \(p=t=\eta=0\) the transverse derivative of \(c_0\) has magnitude two, the clustered angular derivative has magnitude one, and its transverse derivative is zero. This remains uniform over the convex coefficient and the small chart.

The product of actual positive real-center anchor profile factors is \(W_0=p^3 W_{\rm sm}(p,t)\), with \(W_{\rm sm}\) smooth bounded positive in the chart. Indeed the center Poisson factors scale as \(p^{-1},p,p\) respectively, and the diagonal exponents are \((7/2,7/2,3)\). The actual complex site denominators at imaginary dilation are then the expected powers of \(A_j+i S_j c_i\); all six site exponents sum to seven. Factors not listed are uniformly bounded with the needed derivatives.

In scaled transverse and angle coordinates, derivatives of the actual finite angular amplitude of order \(j=1,2\) are \(O(E^j E^{1-j}(1+|\log E|))\), hence bounded. To justify the unscaled bound, at fixed radial gaps near the diametral patch the true hyperbolic angle gap is \(q\asymp\sqrt{E^2+w^2}\). The joint incoming analytic collar and expansions give amplitude \(O(q(1+|\log q|))\) after its constant corner value and derivative bound \(O(q^{1-j}(1+|\log q|))\) in relative angle. The usual complex angle disc of radius \(c q\) avoids the local square-root points and yields the same bounds by Cauchy. Our coordinate changes have bounded derivatives, so their scaled derivatives retain these bounds. This is sufficient for the two integrations by parts below; no full smooth extension at the corner is assumed.

## 2. Merged region p≤C₀ E: three anchors without a new log

Scale the transverse coordinate and both angles by \(E\), leaving \(p\) fixed. They supply \(E^3\) and the total denominator exponent supplies \(E^{-7}\). The baseline is thus \(p^3E^{-4}\). To control small gap ratios use the exact Feynman combination of the two same-direction clustered factors:
\[
 Z_3^{-\beta_3}Z_5^{-\beta_5}
 = \frac{\Gamma(\beta_3+\beta_5)}{\Gamma(\beta_3)\Gamma(\beta_5)}
   \int_0^1\frac{\theta^{\beta_3-1}(1-\theta)^{\beta_5-1}}
      {[\theta Z_3+(1-\theta)Z_5]^{\beta_3+\beta_5}}d\theta .
\]
This follows from the positive-real-part Laplace representation. Its convex combined cosine has exactly the coordinate property above, and its real gap is unchanged. Thus the effective paired site exponents are y \((3/2,2)\), u \((1/2,3)\). If \(\lambda\le1/2\), integrate once by parts in the grouped \(y\) cosine holding \(c_0\) fixed, reducing exponent two to one. If \(\mu\le1/2\), do twice in the grouped \(u\) cosine, reducing exponent three to one. In scaled coordinates the derivatives of the regular-gap other site, Jacobians and cutoff are bounded relative to their original denominator sizes; the actual angular amplitude derivative bounds just proved apply. No derivative of the low-gap other factor occurs, since \(c_0\) is held fixed. The beta measures are finite probabilities and the estimates are uniform in their parameters.

For completeness, the conditional orientation estimates are the same elementary opposing-pair estimates as in the compact proof: with scaled gap \(\omega\) and scaled center \(T\) relative to the pair-zero center, put \(R=|T|+\omega\). Exponents \((v,w)\) give upper
\[
 C\left[R^{-w}\int_0^{CR}(\omega+t)^{-v}dt+
         R^{-v}\int_0^{CR}(\omega+t)^{-w}dt+
         R^{1-v-w}\right].
\]
This follows by the uniform inverse angle derivatives and the separation of the two zeros away from the opposing center. The pair-zero centers of all convex combinations differ by \(O(p)\), so in the merged region the shifts on the scaled center variable are bounded. When the y gap is small, its lowered \((3/2,1)\) exponents give integrated cost \(\lambda^{-1/2}\) times at most two logarithms; the regular u profile has large-center decay at least \(|T|^{-1/2}\), so the tails are integrable. When u is small its lowered \((1/2,1)\) exponents give an integrable logarithmic bound in \(\mu\), and the regular y profile decays faster than \(|T|^{-1}\) or at worst with a harmless logarithm. This proves the merged estimate for all ratios. In center and radial variables \(dp/p\) and \(E\,dE\,d\lambda\), its contribution to the \(E\) integrand is bounded by
\[
 CE^{-3}\int_0^{C_0E}p^2\,dp=O(1).
\]
Thus this genuine near-ideal three-anchor sector cannot supply an additional global radial log.

## 3. Resolved region p≫E: a uniform tail for the A₀,A₃-end corridor

For each site partition its small angular window into where its clustered \(A_3\) cosine is small compared with \(p\), and the complement. In the first retain \(A_3\) and \(A_0\), with \(A_5\) far by separation; in the other retain \(A_5\) and \(A_0\), with \(A_3\) far. A smooth partition depending on \(c_3/p\) suffices; its derivatives in scaled variables are \(O(E/p)\). Each dropped far factor has exponent at least one for both sites, so in the scaled integral it supplies at least one factor \(E/p\). Its derivatives relative to the retained expression in scaled variables cost at most \(O(E/p)\), including when used in the following integrations by parts. The product gain is \((E/p)^2\), regardless of the two sites' possibly different retained anchors.

The retained pair centers are the two geodesic crossings \(t_3(p)=0\), \(t_5(p)=(1-\sqrt{1-4p^2})/(2p)=p+O(p^3)\). For each pair in the compact corridor, \(g_0+g_j\) is zero at its crossing and has nonzero horizontal derivative there; its component in the horizontal angle window is uniformly comparable to \(t-t_j(p)\). Thus the conditional bound above applies with separate shifted scaled center variables \(T-t_j(p)/E\); no bound discards this shift. If the small u gap retains its exponent-two \(A_3\), integrate by parts once holding its \(c_0\) fixed; in the other case it is already dropped. Small y gap exponents are at most \(3/2\) and need no cancellation here. These operations preserve the far-factor gain.

The product of the two shifted tails is bounded **uniformly in their relative shift**, even if \(|t_3-t_5|/E\) is large. On the unit neighborhood of the possibly small-gap site center use the regular other site's bounded profile and the same integrable ratio estimate. Outside that neighborhood, use the tail envelopes in \(L^{4/3}\) for the y site (at least \(|T|^{-1}\) decay) and \(L^4\) for the u site (at least \(|T|^{-1/2}\) decay), with their logarithmic ratio factors. Translation invariance and Hölder give uniformity. This proves the resolved estimate with gain \((E/p)^2\). Consequently the part with \(C_0E<p<p_*\) has radial contribution bounded by a constant times
\[
 E^{-1}\int_{C_0E}^{p_*}dp\le p_*/E .
\]
After integration in \(E\) down to incoming radial threshold this is at most \(O(p_*)\) times its radial logarithm. Thus, within the stated corridor, center exhaustion at this end cannot spoil the previously found compact logarithmic coefficient. At the other \(A_0,A_3\) end use inversion exchanging the two ends. The diagonal reference profile again scales as \(p^3\) (the two opposite diagonal exponents agree); the clustered exponents now are y \(3/2+1=5/2\), u \(1/2+1=3/2\), and the unclustered site exponents are y \(1\), u \(2\). In the merged region integrate by parts once in a low-gap y grouped factor to lower \(5/2\) to \(3/2\), or once in a low-gap u own-anchor factor of exponent 2, as applicable. The identical conditional estimates give integrable ratio powers and center tails. In the resolved region the y far factor always has exponent at least one, but the u far factor may have exponent \(1/2\) if it is at the remote opposite anchor. If both retained pairs are the same, the *combined* far exponent is at least two (the two possibilities are \(3\) and \(2\)); if the pairs differ, the smallest combined far exponent is \(3/2\), with retained pairs \((A_0,A_5)\) at y and \((A_0,A_3)\) at u in the original labels. In that mixed case the two shifted center profiles have separation \(\gtrsim p/E\). Their y tail is \(|T|^{-1}\) up to logarithms (retained exponents \(1,3/2\)), and the u tail is also \(|T|^{-1}\) up to logarithms (retained \(2,1\), or \(1,1\) after the relevant integration by parts). Split the center integral near each center and outside both neighborhoods. At distance less than half of the separation from one center, the other tail supplies inverse separation times logarithms, while the first profile has at most a logarithmic growing integral, with the already controlled small-gap local integrable factor. Outside both neighborhoods integrate the product of two inverse-distance logarithmic tails. Thus the overlap is at most a constant times inverse separation and a fixed power of its logarithm, times \(f(\lambda)\). This absorbs into an extra \(P^{-1/2}\) for \(P=p/E\), so the total gain is at least \(P^{-2}\) again. In particular the same resolved bound \(pE^{-2}\) and same \(O(p_*)\) coefficient-exhaustion bound hold at both horizontal ends of the \(A_0,A_3\) side.

At the third ideal end \(A_5\), use an isometry carrying it to zero and one of the other anchors to infinity. The geometry estimates just proved do not depend on the exponent labels. Now the baseline is \(p^4\) since the own diagonal exponent is 3 and the two clustered exponents sum to 7. In the merged sector each site has effective pair exponents \(1,5/2\); if that site's gap is small, one grouped integration by parts changes \(5/2\) to \(3/2\), giving the same integrable gap endpoint factor and the same uniform center tails. In the resolved case same-name retained pairs have total far exponent 3 or 2. The only mixed sum below two is \(3/2\), with retained y pair \(A_5,A_0\) of exponents \(1,3/2\) and retained u pair \(A_5,A_3\) of exponents \(1,2\). The preceding shifted-center argument gives the extra \(P^{-1/2}\) also in this case. Thus at the third end the horizontal estimates are \(p^4E^{-4}f(\lambda)\) merged and \(p^2E^{-2}f(\lambda)\) resolved. Their radial contributions are integrable at the merged scale and at most \(O(p_*^2)\) times the radial log for the resolved scale.

All conclusions concern opposing horizontal windows in thin geodesic corridors tending to the ideal anchors. Other near-ideal center regions, nonhorizontal angular sectors and joint global continuation have not been included. Hence these uniform horizontal bounds do not by themselves exchange the unrestricted center exhaustion and threshold limit, and the unrestricted global logarithm is not asserted.
