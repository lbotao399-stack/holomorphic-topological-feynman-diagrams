# Rigorous whole-domain tail bound for the positive fixed K5 spectral sum

Canonical real fixed mixed K5 P+Q, label 2244343341. This is independent
of all deformed-tube calculations and does not change the certified
bracket by itself. It bounds the exact physical contribution of
all omitted spectral modes, not a cutoff of the shape variables.

The accepted exact transverse angular formula has nonnegative
resolvent coefficients:
\[
 J(m,n)=\sum_{k\ge0} n^k
 \int_0^1 v^{2k}\sqrt{(1-v^2)(1-mv^2)}\,dv .
\]
This is the same indexed positive mode sum as in the directed lower,
after the previously verified half-edge beta coefficient comparison.
In physical real triangles \(m=e^{-2h_{yu}}\), \(n=e^{-h_{xy}-h_{xu}-h_{yu}}\)
and \(n\le\sqrt m\). Thus the sum from k=N onward satisfies
\[
 J_{\ge N}(m,n)
 =n^N\int_0^1 v^{2N}
       \frac{\sqrt{(1-v^2)(1-mv^2)}}{1-nv^2}\,dv
 \le n^N/(2N+1).
\]
For the last inequality \((1-v^2)(1-mv^2)\le(1-\sqrt m\,v^2)^2\)
follows by expanding the difference, and the actual denominator is
no smaller. This is stronger than discarding the square-root
correlation and taking a beta O(N^-1/2) estimate.

Apply the accepted Busemann balancing transfers only to the moving
weights outside J. The three positive balanced site weights have
powers (9/8,9/8,1), (9/8,9/8,1), (5/4,5/4,1); their log-Lipschitz
constants are \(L_x=L_y=13/4,L_u=7/2\).
The remaining exponential in the tail bound has power of
\(e^{-h_{xy}}\) equal to N+1 and of each of the other two edges
equal to N. To bound its integral with these three balanced
weights, take geometric mean of three two-edge star factors and
apply Hölder. For equal Hölder weights, the x-star exponent
rates are \(3(N+1)/2\) on xy and \(3N/2\) on xu, the y-star is
its x-y swap, and the u-star has \(3N/2\) on both legs. Each star
integral is at most the diagonal triple site mass times the two
ball-volume Laplace factors, because \(w_i(y)\le
e^{L_i h(x,y)}w_i(x)\) at fixed central site x. The two exact
volume factors are
\[
 V(z)=\int_{\mathbb H^2}e^{-z h}dA=2\pi/(z^2-1),\quad z>1.
\]
The directed bound keeps the full site domain, including all ideal
sectors. There is no unproved suppression of a collision.

More generally assign Hölder weights a,a,1−2a to the x,y,u stars.
Take \(c=(N+1)/(2a)\) on their common xy edge, \(b\) on their
other edges, and \(d=(N-ab)/(1-2a)\) on both u-star legs. All
three pair exponents remain exact before Hölder. For any parameters
with the following adjusted rates greater than one, the upper is
\[
 \frac{128\sqrt\pi}{2N+1}\,\mathcal D\,
 [V(c-L_x)V(b-L_u)]^{2a}
 [V(d-L_x)]^{2(1-2a)} .
\]
The diagonal mass here is exact:
\(\mathcal D=(2/\pi)^2\,7/3840\).
Indeed the product diagonal profile has powers (D,D,c)=(7/2,7/2,3)
and extra ordinary-area factor (2/pi)^2. Feynman combine the
two finite-anchor powers in the upper-half-plane chart;
the x and z scalar beta integrations give
\[
 I(D,c)=2^{-2D}\frac{\Gamma(D+(c-1)/2)\Gamma(c/2)}
          {\sqrt\pi\,\Gamma(D)\Gamma(c)}
          B(D-c/2,c/2).
\]
For this D,c the gamma ratio reduces by recurrence and
\(B(2,3/2)=4/15\), yielding 7/3840. Thus squared pi factors from
the two radial volumes cancel the inverse squared pi of the
ordinary diagonal normalization. All remaining numerical powers
in the bounds below can be enclosed by exact rational root
bisection.

Exact rational replay ht_mixed_K5_global_spectral_tail_star_bound_20261221.py,
SHA-256 245189e6f1271215e7aa4813a0bd85ad0d7470a0d0fa85b3b218f82326473f41
(use sha256sum to verify against the final byte identity).
Its certified outward caps, before adding no other contribution:
* k>=4, equal weights: .010477274894122.
* k>=4, weights a=7/18 and b=33/5: .009203919655810.
* k>=5, equal: .001478625353203.
* k>=6: .000383492498220.
* k>=8: .000057275095439.
* k>=10: .000014693992037.
* k>=16: .000001006090115.

In particular the present roughly .39 enclosure width between
independent upper and lower cannot be due to the four-mode cutoff;
at most .009204 of it can come from the omitted modes of the actual
kernel. The finite-mode quadrature/Jensen loss and its separate
compact upper relaxation are where the remaining interval can lie.

The exact rational replay was rerun independently and reproduces every stated cap. This does not improve the existing full enclosure on its own.
