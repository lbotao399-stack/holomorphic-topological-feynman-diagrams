# Sharp large-q asymptotic of a single identical-heavy one-edge graph

For integer \(q\ge3\), set \(N=2q-1\). Let \(G_q\) be the actual scalar period with three hubs \(0,1,z\), the sole fixed unit edge \(01\), and \(N\) identical leaves of position powers \((1,1,q-1)\), heavy at the moving hub \(z\), in dimension \(2q\). This is a single scalar graph, unlike the positive degree-lift mixture. The total power is \(1+N(q+1)=q(N+2)\); every proper induced cut has strictly smaller internal degree than \(q\) times its rank by the same cut bound as the degree-lift family. Let \(f_q=(2q-2)!\). Then
\[
 f_q G_q=
 \frac{\sqrt3 e^{4/3}}{N}\left(\frac2{q-1}\right)^N
 \left[1+\frac{53}{30N}+O(N^{-2})\right].
\]
The dominant shape is the right-isosceles \(z=(1+i)/2\), in contrast to the equilateral saddle for the multinomial mixture of all allowed stars.

## Purely positive representation and localization

The gamma-weighted single leaf is
\[
 S_q=\int_0^1\!du\int_0^1\!dt\,
       \frac{t^{q-2}}{(1-t)a+tC},
 \quad C=Au+B(1-u),\quad a=u(1-u),
\]
where \(A=|z|^2\), \(B=|1-z|^2\). This follows from the simplex coordinates \(\lambda_z=t,\lambda_0=(1-t)u,\lambda_1=(1-t)(1-u)\). The scalar convention absorbs the arm Gamma factors in \(S_q\); the graph denominator \(\Gamma(q)\) cancels the angular one. For \(z=x+iy\), \(y>0\),
\[
 f_qG_q=\frac{2^N}{\pi}\int_{y>0}(yS_q)^N\,\frac{dx\,dy}{y}.
\]
In particular the full relative scaling may be computed against \(y^{-1}dx\,dy=dx\,d\log y\).

Put \(L=\int_0^1du/C=(\log A-\log B)/(A-B)\), continuously interpreted at \(A=B\). By the logarithmic/geometric mean inequality \(L\le(AB)^{-1/2}\); equivalently if \(h=\frac12\log(A/B)\), then \(L=h/(\sqrt{AB}\sinh h)\). Since \(AB-y^2=(x^2-x+y^2)^2\), we have \(yL\le1\), uniquely saturated at \(A=B\), \(x^2-x+y^2=0\), that is \(z_*=(1+i)/2\). At \(0\) or \(1\) we have \(yL=O(r|\log r|)\), near the rest of the real axis it vanishes linearly, and at infinity \(yL=O(1/r)\). The pointwise bound \((q-1)S_q\le[(q-1)/(q-2)]L\) follows by dropping the nonnegative \((1-t)a\) term. Since the ratio to the power \(N\) is bounded uniformly as \(q\to\infty\), and \((yL)^2/y\) is integrable by the same puncture estimates, the complement of any fixed saddle neighborhood contributes exponentially little.

## Compact beta expansion and Gaussian normalization

Write \(k=L^{-1}\int C^{-1}(1-a/C)\,du\) and \(h=L^{-1}\int C^{-1}(1-a/C)^2\,du\). The beta averages of \(1,t'\) and \(t'^2\) with \(t'=1-t\) give, uniformly with derivatives in a compact saddle neighborhood,
\[
 (q-1)S_q
 =L\left[1+\frac{k}{q}+\frac{2h}{q(q+1)}+O(q^{-3})\right].
\]
For uniform remainder control, Taylor-expand \(1/(1-(1-a/C)t')\) on \(t'\le1/2\), where its denominator is uniformly bounded below, and use the preceding positive majorant on \(t>0\) in the remaining tail \(t<1/2\). The latter carries \(t^{q-3}\) and is exponentially small even after fixed local derivatives in \(A,B\). Thus with \(N=2q-1\),
\[
 \left((q-1)S_q/L\right)^N
 =e^{2k}\left[1+\frac{8h-2k^2-2k}{N}+O(N^{-2})\right].
\]
At the saddle \(C=1/2\), so \(k_*=2/3,\ h_*=7/15\), and the displayed correction is \(68/45\). The smooth leading amplitude is \(e^{2k}/y\), whose value is \(2e^{4/3}\) at the saddle.

Set \(\xi=x-1/2,\eta=y-1/2\), and \(m=(A+B)/2=1/2+\eta+\xi^2+\eta^2\). The exact local series for \(L\) is \(m^{-1}\sum_{j\ge0}(\xi/m)^{2j}/(2j+1)\). Expanding \(\log(yL)\) gives homogeneous terms
\[
 g_2=-2\xi^2/3-2\eta^2,\quad
 g_3=-4\xi^2\eta/3+4\eta^3,\quad
 g_4=-46\xi^4/45+20\xi^2\eta^2/3-6\eta^4.
\]
In particular the square root of the Hessian determinant is \(4/\sqrt3\), giving the leading prefactor \(\sqrt3 e^{4/3}/N\) after the factor \(1/\pi\). The amplitude divided by its saddle value is
\[
 1-\tfrac23\eta+\tfrac{28}{45}\xi^2+\tfrac89\eta^2+O((|\xi|+|\eta|)^3).
\]
This follows by expanding \(k=1-(6m)^{-1}-(2/45)\xi^2/m^3+O(\xi^4)\) jointly in \(\xi,\eta\) to the stated degree. The first relative term is the expectation of
\[
 g_4+\frac{g_3^2}{2}-\frac23\eta g_3+\frac{28}{45}\xi^2+\frac89\eta^2+\frac{68}{45}
\]
in the Gaussian with independent variances \(3/4,1/4\); it equals \(53/30\) by the exact Wick replay. Standard local Taylor expansion with cutoff \(|(\xi,\eta)|\le N^{-2/5}\) plus Gaussian domination controls the error: expand through relative half-order \(N^{-3/2}\), whose odd terms vanish, and bound the remainder by \(N^{-2}\) times integrable Gaussian-polynomial envelopes. The rest of the fixed neighborhood is superpolynomially small by the negative Hessian, and the external complement is exponentially small by the global argument.

The independent positive quadrature uses \(t=\exp[-v/(q-1)]\), so the leaf's rescaled beta measure is exactly \(e^{-v}dv\). It does not use the saddle formula. At \(q=256\) it gives normalized prefactor \(6.593731049440113\), tending to \(\sqrt3e^{4/3}=6.57082554063412\); the relative correction estimate at \(N=511\) is \(1.7813\), consistent with \(53/30\). Scripts [the positive position check](period_actual_moving_heavy_large_q_position.py) and [the exact Wick check](period_actual_moving_heavy_large_q_wick.py) are independent numerical and exact rational checks.


## Fixed powers on all three hub edges

The same calculation independently extends to fixed nonnegative integer hub powers \((a,b,c)\) on \(0z,1z,01\), omitting zero-power edges. Put \(\delta=a+b+c\) and \(N=2q-\delta\). For all sufficiently large \(q\) the position powers are balanced and the proper cuts remain strict: for a two-hub cut the internal hub power is below \(q\); an all-hub cut with only \(k<N\) leaves requires \(\delta+k<2q\). Let \(\Gamma_{\rm hub}\) be the product of \(\Gamma\) at the positive hub powers. The normalized asymptotic is
\[
 (2q-2)!G_q(a,b,c)=\frac{2^{a+b}\Gamma_{\rm hub}\sqrt{3}\,e^{4/3}}{N}
 \left(\frac{2}{q-1}\right)^N
 \left[1+\frac{103/30-11\delta/6+3(a-b)^2/2+c^2/2-c/3}{N}
 +O(N^{-2})\right].
\]
The dominant point remains \(z_*=(1+i)/2\). To check the correction, the smooth amplitude relative to the one-fixed-unit-edge case is proportional to \(y^{\delta-1}A^{-a}B^{-b}\). After normalization at the saddle its logarithm has linear term \(2(c-1)\eta+2(b-a)\xi\), and quadratic term \(-2(\delta-1)\eta^2+4(a-b)\xi\eta\). Replacing \(q=(N+1)/2\) by \(q=(N+\delta)/2\) adds \(-4(\delta-1)/3\) to the local beta correction. The quadratic amplitude, linear amplitudes, and the phase's cubic term then give precisely the displayed change from \(53/30\) by Gaussian Wick contraction. The positive tail localization still follows by extracting a fixed sufficiently high power of \(yL\); all extra factors have only fixed power behavior at the punctures, real line, and infinity.

The one-fixed-unit-edge positive position and exact Wick checks were independently cold-replayed.

The [five-configuration direct check](period_actual_moving_heavy_large_q_general_position.py) also tests the fixed hub-power formula.

## Equal heavy-arm counts in one actual graph


Let \(N=2q-\delta\) be a multiple of three and choose precisely \(N/3\) maximal heavy arms at each of the three hubs, with the same fixed hub powers \(a,b,c\), not a multinomial sum. The distinct local positive stars are \(S_{q,i}\), with limiting \((q-1)S_{q,i}\to L_i\) obtained by replacing \(C\) by the convex combination of the two squared distances incident at heavy hub \(i\). The opposite hub distance multiplies the \(u(1-u)\) term in each positive leaf. The rescaled whole integrand now uses
\[
 T(z)=\big[(yL_0)(yL_1)(yL_z)\big]^{1/3}.
\]
Write the three triangle angles as \(\theta_i\) and \(h_i\) as the logarithm of the ratio of the two side lengths incident at hub \(i\), with either sign convention. Then \(yL_i=\sin\theta_i\,(h_i/\sinh h_i)\), and hence \(T\le\sqrt3/2\) by concavity of \(\log\sin\), with unique maximum at the equilateral shape. The global bound \(S_{q,i}\le L_i/(q-2)\) and endpoint integrability localize the large-\(N\) integral: all three \(L_i=O(r^{-2}\log r)\) at infinity and grow at worst logarithmically at the fixed finite punctures. A sufficiently large fixed power of \(T\) therefore dominates the singular density, and the angle-bound function tends to zero at the angle-simplex boundary.

At the saddle all three squared distances are one, so each beta coefficient \(k_i=5/6\). The \(N/3\)-fold powers therefore produce \(e^{5/3}\). For centered angle offsets \(u_i=\theta_i-\pi/3\) with sum zero, one has \(\log(h/\sinh h)=-h^2/6+O(h^4)\) and \(\sum_i h_i^2=\sum_i u_i^2+O(|u|^3)\); the latter follows by writing side length ratios as sine ratios and differentiating \(\log\sin\theta\) at \(\pi/3\). Thus
\[
 \log(T/(\sqrt3/2))
 =-\frac5{18}\sum_i u_i^2+O(|u|^3).
\]
The angular \(2\times2\) Hessian has determinant \(25/27\). Combining the two-dimensional Gaussian factor with the density \(g\,2^{\delta-1}y^\delta/(\pi A^aB^b \sin\alpha\sin\beta\sin\gamma)\) in angular coordinates gives
\[
 f_q G_q^{\rm equal\,counts}
 \sim \frac{8g\,3^{\delta/2}e^{5/3}}{5N}
       \left(\frac{\sqrt3}{q-1}\right)^N .
\]
This graph has a strictly smaller exponential base than the all-heavy-at-one-hub graph, despite the same number of leaves and total hub power. The independent positive simplex quadrature [the independent positive quadrature](period_actual_balanced_heavies_large_q_position.py) for \(a=b=0,c=1\) gives prefactor \(14.7609242259\) at \(q=257\), approaching \(8\sqrt3e^{5/3}/5=14.6725212281\).

### Exponential rate for any convergent heavy fractions

For integer allocations \(N_i\) with \(N_i/N\to p_i\), the \(N\)-th root of the factorial- and Gamma-normalized integral after removing the scale \((2/(q-1))^N\) converges to
\[
 M(p)=\max_{y>0}\prod_i(yL_i(z))^{p_i}.
\]
The same uniform beta upper envelope and the positive lower bound in a neighborhood of a maximizing shape give the Laplace principle. Each \(yL_i\) vanishes at the fixed punctures, at infinity and along the other real points, so a sufficiently large fixed power controls the amplitude's endpoint factors uniformly also when some \(p_i=0\).

The equilateral point gives \(\sqrt3/2\) for every allocation. Its log first variation in centered angle offsets is \(\sum_i p_i u_i/\sqrt3\), so unequal weights strictly improve on that value. Conversely each \(yL_i\le1\) is maximized at its own right-isosceles shape, different for the three heavy hubs. A strict mixture of at least two hubs therefore cannot attain 1. The uniform allocation uniquely minimizes \(M\), and a single heavy hub is necessary and sufficient for \(M=1\). This is a rate theorem, not a uniqueness or prefactor theorem for a general mixture of fixed allocations.
