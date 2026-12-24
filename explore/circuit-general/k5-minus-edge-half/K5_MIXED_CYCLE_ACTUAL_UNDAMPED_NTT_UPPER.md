# Directed actual undamped upper for the canonical mixed K5 period

This certificate bounds the complete undamped positive physical \(P+Q\) with no retained cutoff, no strip extrapolation, and no asymptotic correction. It keeps a strictly stronger angular inequality than setting the elliptic factor to one. The resulting comparison integral reduces to two hyperbolic sites and uses exact modular circle correlation of outward-quantized angular masses.

## Exact inequality before quadrature

After the full transverse/beta integration, the conditional kernel is \(4\mathcal E/(H_{xy}H_{xu})\) with \(\mathcal E=(4/\pi)\sqrt{2/H_{yu}}\,J(m,n)\), \(n=e^{-h_{xy}-h_{xu}-h_{yu}}\), and \(0\le n\le\sqrt m\). The triangle inequality gives \(n\le e^{-2h_{xy}}\). Dropping only the factor \(\sqrt{1-mv^2}\le1\) in \(J\), and using its independent pointwise cap one, gives
\[
 J(m,n)\le \min\left(1,\int_0^1\frac{\sqrt{1-v^2}}{1-nv^2}dv\right)
 =\min\left(1,\frac{\pi}{2(1+\sqrt{1-n})}\right).
\]
The right hand side is increasing in n (ordinary beta/Stieltjes identity). Therefore after the previously proved directed Busemann transfers \(u\to x\) at \(A_3\), and \(y\to u\) at \(A_0\), the physical *variable* integral is bounded by
\[
 32\pi^{3/2}\int_{H^2\times H^2} w_x(w)w_y(w')
 \,z\,\min\!\left(1,\frac{\pi}{2(1+\sqrt{1-z^2})}\right)
 \,dA_H(w)dA_H(w'),\quad z=e^{-d_H(w,w')}.
\]
Indeed the transferred u site is a Y-profile, with total \(\pi/4\). Transfers leave x weights \((3/2,3/2,1)\) and y weights \((1,1,1)\) over the boundaries \((A_0,A_3,A_5)\); this is the canonical mixed-cycle target from the label audit. The physical full value adds \(4\sqrt\pi(1+\pi^2/6)\).

## Radial–azimuth enclosure, including the entire rim

Use hyperbolic center radius \(\rho\), hemisphere height \(R=\operatorname{sech}\rho\) and planar radius \(b=\tanh\rho\). The local site factors per unit hyperbolic area are
\[
 w_y=\frac{R^3}{4\pi (1-b^2\cos^2\theta)(1-b\sin\theta)},\qquad
 w_x=w_y\,\frac{R}{2\sqrt{1-b^2\cos^2\theta}} .
\]
Set \(c=47/48\), \(\rho_i=-i\log c,\ i=0,\ldots,220\). In each annulus take the central radius \((\rho_i+\rho_{i+1})/2\), represented exactly via the appropriate power of c and a square root. Their two density log-Lipschitz constants are \(4,3\) by Busemann transfer, so replacing both radii by their centers in the density costs overall at most \(c^{-7/2}\). The full radial mass factor is \(\cosh\rho_{i+1}-\cosh\rho_i\), with no Jacobian approximation. Split azimuth into 512 equal bins; bound each site factor from above by its separate two denominator minima over that angle bin at the central radius. The extrema of sine and absolute cosine occur at endpoints, since their coordinate-axis critical points are aligned to bin boundaries. Directed cosines and sines at every bin boundary are replayed by a positive half-angle construction and interval rotation.

For pair cells of radial indices i,j and circular angular index separation k, a lower hyperbolic cosh is
\[
 \cosh\big(\max(0,|i-j|-1)(-\log c)\big)
 +\sinh\rho_i\sinh\rho_j\,[1-\cos(\max(0,\min(k,512-k)-1)2\pi/512)].
\]
This follows immediately from the hyperbolic law of cosines written with the radial difference. Both kernel factors are increasing in z as z ranges from zero to one, so this cosh yields a directed upper for their product. No bound on a derivative of the coincident kernel is needed.

For the exterior annuli put \(\varepsilon=2c^{220}/(1+c^{440})\). Drop \(J\le1\) and use \(e^{-h}\le\min(R/R',R'/R)\). The y height marginal is exactly \(dR/(1+R^2)\), while the x marginal is at most \(dR/[2(1+R^2)]\). Integrating the union where one height is below \(\varepsilon\) against the ratio, using both directions and the larger height density upper, gives exterior physical upper
\[
 16\pi^{3/2}\,\varepsilon^2(1+\log(1/\varepsilon)).
\]
The replay only uses \(\log(1/\varepsilon)\le 220/47\). Thus no true physical angular or height endpoint is dropped.

## Exact circular correlation and numerical error model

At each central-radius annulus, round both directed positive azimuthal cell masses upward to integers after multiplying by \(10^8\). For each pair of annuli, calculate their circular correlation by two length-512 number-theoretic FFTs over prime fields \(998244353\) and \(1004535809\). Both moduli accept a primitive 512th root from generator 3. Fourier-space multiplication uses the reflected index for the second site. The complementary CRT uniquely recovers every nonnegative integer output because \(P_1P_2\) strictly exceeds the product of the two maximum integer mass row sums, checked on every replay. Consequently no numerically delicate signed Fourier cancellation is assigned an error. Multiply each exact correlation by its positive angular-radial kernel upper, add all terms with directed arithmetic, divide by \(10^{16}\) and multiply by the normalization and radial Lipschitz multiplier. All other operations use binary64 interval bounds wider than four ulps (also verified by comparing angular endpoint coincidences at exact axes); standard IEEE square root, no decimal transcendental functions, and no fast-math reassociation. The interval for pi can be certified by the ordinary rational Machin series, as in the previous angular checks.

Replay the accompanying C++ with g++ -O3 -std=c++17 -fno-fast-math. The output reports the compact and rim variable contributions and the final upper after adding the analytic constant.


## Sharpened replay: integrate annular Lipschitz variation and the elliptic factor

The final replay replaces a global \(c^{-7/2}\) radial density penalty by exact annular averaging separately for Lipschitz constants \(L=4,3\). If \(d=-\frac12\log c\) is a half-width and \(\bar\rho\) is any annular center, the ratio of the \(e^{L|\rho-\bar\rho|}\)-weighted annular mass to the ordinary annular mass equals
\[
 A_L=\frac{\int_0^d e^{Lt}\cosh t\,dt}{\sinh d}
 =\frac{1}{2\sinh d}\left[
   \frac{e^{(L+1)d}-1}{L+1}+\frac{e^{(L-1)d}-1}{L-1}\right].
\]
This follows by exact symmetry under \(\rho=\bar\rho\pm t\); all exponentials are integer powers of \(c^{-1/2}\) and evaluated by directed arithmetic. Replace the old radial factor by \(A_4A_3\).

Furthermore \(J(m,n)\le j(n):=J(n^2,n)\) because \(m\ge n^2\); \(j(n)\) is increasing since
\[
 \partial_n\log \frac{\sqrt{1-n^2v^2}}{1-nv^2}
 =\frac{v^2(1-n)}{(1-n^2v^2)(1-nv^2)}\ge0 .
\]
The v-integrand is nonincreasing for all \(0\le n\le1\) by the usual elliptic endpoint monotonicity (log-derivative compares \(2n/(1-nv^2)\) with \(1/(1-v^2)+n^2/(1-n^2v^2)\), and \(2n\le1+n^2\)). Thus at each of 1025 rational n values take a directed upper left Riemann sum with 128 bins including \(n=1\) separately as one. In each pair angle cell, round its upper \(e^{-2h_{xy}}\) up to the table. Take the minimum of this sharper tabulated upper and the earlier elementary Stieltjes bound. Both parameters and all grid endpoints are rationally certified; no signed elliptic expression, numerical derivative, or asymptotic is used.


The directed replay gives compact contribution below 5.897474054927, full rim below .191932656679, and total physical P+Q <24.841501000311. [Exact correlation and directed replay](k5_mixed_cycle_actual_undamped_ntt_upper_replay.cpp).
