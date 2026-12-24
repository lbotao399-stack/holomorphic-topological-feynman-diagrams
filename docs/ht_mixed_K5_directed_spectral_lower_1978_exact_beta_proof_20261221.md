# Actual lower above 19.78 with normalized exact beta-mode reduction

The first directed replay `ht_mixed_K5_directed_spectral_lower_fastdot_20261221.cjs 32 12 4` already certifies **actual undamped \(P+Q>19.7800309957904\)**, using the established directed Jensen conditional beta means. It changes no prior replay. Four positive angular modes have certified sphere-normalized lower contributions \(0.0007117473662875378,\ 0.000008572854489558948,\ 0.0000006826389219692766,\ 0.00000010727683318758716\); the total lower is \(0.0007211101365322511\). Each site uses 147456 directed microcells. Cold runtime 55.17 seconds, EXIT0. The independent actual upper is \(20.499678050302\), so the new interval can be quoted as \((19.7800309957904,20.499678050302)\).

## Economical positive dot enclosure

Keep all earlier certified cell projections, moments, prior exact Jensen arcsine conditional means, and the positive Fourier–Chebyshev mode formula. For the three-site contraction first replace one factor by precomputed directed products \(\lfloor w_k T_{ik}\rfloor\). Each remaining dot has \(L=B_0^2\) nonnegative products of two nonnegative factors. The code explicitly checks each nonzero factor is between \(10^{-90}\) and \(10^{20}\); hence all nonzero products and positive partial sums are normal and finite. IEEE binary64 round-to-nearest with unit roundoff \(u=2^{-53}\) gives \(\widehat D\le(1+u)^{L+1}D\), by induction over the L products and sum. Bernoulli's inequality \((1+u)^{-(L+1)}\ge1-(L+1)u\) proves the deliberately smaller discount \(\lfloor1-(L+8)2^{-50}\rfloor\). Multiply and round downward once. All outer products and sums still use explicit directed arithmetic. Thus the common dot is faster without trusting an unchecked floating error or skipping any positive term.

## Exact normalized half-edge beta coefficient

The rapidity/IBP reduction of the full half-edge beta/log factor also evaluates its coefficient at each nonnegative Chebyshev mode. Use \(A,B\) for the planar endpoint arguments, \(H(t)=1-tA+\sqrt{(1-tA)^2-t^2B^2}\), \(H_*=H(1)\), \(\lambda_*=B/H_*\), and define
\[
 J_n(m)=\int_0^1 v^{2n}\sqrt{(1-v^2)(1-m v^2)}\,dv,\qquad m=\lambda_*^2.
\]
Then, for the arcsine beta law,
\[
 {\mathbb E}_{t\sim\mathrm{Beta}(1/2,1/2)}
 \frac{t^n}{H(t)^{n+1}}
 =\frac{2(n+1)}{\pi}\,H_*^{-n}\sqrt{\frac{2}{H_*}}\,J_n(\lambda_*^2).
\]
Indeed let \(L\) be the product of the two other Chebyshev parameters. The exact full elliptic beta/log formula is \((4/\pi)\sqrt{2/H_*}\int_0^1\sqrt{(1-v^2)(1-\lambda_*^2v^2)}/(1-L\lambda_*v^2)\,dv\). Its coefficient at \(L^n\) equals the positive beta expectation of \(2\lambda(t)^n/[(n+1)H(t)]\) from the original \(-\log(1-L\lambda)/(L\lambda)\). Use \(\lambda(t)=tB/H(t)\), cancel \(B^n\), and extend to B=0 by continuity (or evaluate the positive original single integral). All coefficient exchanges are justified by positivity or convergence for \(0\le L<1\). No independence of the three angular dots is asserted.

There is a fast **directed positive table** for \(J_n\). Rewrite the integrand as \(v^{2n}(1-v^2)\sqrt{1+(1-m)v^2/(1-v^2)}\); the last factor increases in \(v\), so on rational v bins use its left value against the **exact** polynomial mass of \(v^{2n}(1-v^2)\). No endpoint square-root singularity is sampled. The table is decreasing and concave in m analytically; chord interpolation of its directed lower endpoint values gives a valid lower at any upper enclosure of m. Then the pair computation needs just one endpoint \(H_*\) and one table read instead of 48 beta evaluations for every pair and every mode. The identity holds for all finite n, not just the few modes used below. This exact representation is independent of the first replay's conditional-mean quadrature.


The first exact-elliptic replay with direct left endpoints for the monotone v factor certifies 19.779602209076817 on the same 32/12/4 grid in 25.28 seconds. Its tiny loss relative to the conditional-mean replay comes from the directed v table, not a change of physical norm. A sharper table applies Jensen in each v cell with its exact positive polynomial mass and exact conditional mean. To see convexity, put \(z(v)=v^2/(1-v^2)\); then
\[
 \frac{d^2}{dv^2}\sqrt{1+\tau z(v)}\ge0
 \quad(0\le\tau\le1)
\]
because \(z''\ge0\) and \(2z z''-(z')^2=12v^4/(1-v^2)^4\ge0\). This also gives monotonicity at the rounded-down v mean. The weighted version uses 512 m cells and 1024 v cells. Its certified exact mode coefficients are obtained without quadrature over the beta variable; only the reusable positive moment table is directed below its exact moment.


Weighted-node elliptic replay `node ht_mixed_K5_directed_spectral_lower_exact_beta_weighted_20261221.cjs 32 12 4` passed in 26.473 seconds with mode lower coefficients \(0.000711836530369044,\ 0.000008579537298558788,\ 0.0000006838188866285693,\ 0.00000010757710113671201\), total \(0.0007212074636553655\), printed directed physical lower 19.7801697348226 (hence the conservative strict bound **P+Q > 19.7801697348225**). It is stronger and about twice as fast as the earlier 48 beta conditional-mean replay at the same site grid. No previous replay files were modified.

## Two classical elliptic seeds and a recurrence valid for every beta mode

Write \(F(v)=(1-v^2)(1-mv^2)\). Integrate the exact derivative of \(v^{2n+1}F(v)^{3/2}\), whose endpoints vanish, to get
\[
 (2n+1)J_n-(2n+4)(1+m)J_{n+1}+(2n+7)mJ_{n+2}=0,\qquad n\ge0.
\]
For \(0<m<1\), take the two seeds
\[
 J_0=\frac{(m-1)K(m)+(m+1)E(m)}{3m},\qquad
 J_1=\frac{(-m^2+3m-2)K(m)+2(m^2-m+1)E(m)}{15m^2}.
\]
To derive them without elliptic tables, define \(M_n=\int_0^1v^{2n}/\sqrt{F(v)}dv\); use \(M_0=K\), \(M_1=(K-E)/m\), \(J_n=M_n-(1+m)M_{n+1}+mM_{n+2}\), and the exact derivative of \(v^{2n+1}\sqrt{F(v)}\) giving \((2n+1)M_n-(2n+2)(1+m)M_{n+1}+(2n+3)mM_{n+2}=0\). The 2×2 rational channel matrix of the seeds in \((K,E)\) has determinant \((m-1)^2/(15m^2)\), nonzero throughout \(0<m<1\). At the endpoints use the defining positive integral: \(J_n(0)=B(n+1/2,3/2)/2\), \(J_n(1)=2/[(2n+1)(2n+3)]\). This classifies the **conditional beta-mode family** in two ordinary elliptic channels; it makes no claim about the remaining planar integration or arithmetic independence of its final values.
