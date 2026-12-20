# Higher-dimensional parallel half-space UV kernels

This extends the [mixed half-space parallel family](HALFSPACE_PARALLEL_UV.md) in the number of holomorphic directions. In particular it gives an explicit nonzero normalized kernel on \(\mathbb C^2\times\mathbb R_{\ge0}\) at every loop order. It is not a computation of an assembled Chern–Simons amplitude.

## Family and exact factorization

In \(\mathbb C^{D-1}\times\mathbb R_{\ge0}\), \(D\ge2\), take \(P\) internally disjoint paths between two endpoints fixed in all directions. Put the distinguished length-\((D+1)\) path first and use length \(D\) for each of the other \(P-1\). The loop count is \(P-1\), the edge count \(PD+1\), and each path's fixed-vertex form has **degree \(D\)** in its scale variables (one relative row per direction). Thus all lower-face terms on an ordinary length-\(D\) branch vanish for dimension reasons already at finite cutoffs. The remaining product is the distinguished lower-face kernel times the ordinary full-volume path factors.

Order integrated vertices by path within each direction and use the edge order by path. The only overall product sign for this family is
\[
T_{D,P}=(-1)^{\binom D2(D-1)^2\binom{P-1}{2}} .
\]
To see this, before reordering to direction-major integration place each path's retained form after all integrated blocks. Moving a retained degree-\(D\) form past a later interior block gives \((-1)^{D^2(D-1)}=1\), because every later path is ordinary. Reordering the branch-major integrated block to the direction-major ordering exchanges the different-direction blocks of each pair of branches, giving \((-1)^{\binom D2\sum_{i<j}(n_i-1)(n_j-1)}\). Pairs with the distinguished branch give even powers \(D(D-1)\). Gaussian integrals and signed images decouple because both endpoint values are fixed in every direction.

All original current words factor among paths. For separated image data the previous [normal Fourier radial formulas](HALFSPACE_FOURIER_PATH_UV.md) apply on each path, with its own angular domain: the distinguished lower-face facets and the entire angular simplex for each ordinary volume. For the latter use \(\varepsilon/\min q\le s\le L/\max q\), and after both limits the radial integral runs from 0 to infinity. The Schwinger factor in each contributing radial term is \(s^{-3/2}\) times nonnegative powers of \(1/s\), giving convergence at infinity and the separated-endpoint Gaussian giving convergence at zero. The sign and finite-box factorization apply before those limits.

## Exact special sources, all \(D\) and \(P\)

Fix both holomorphic endpoint positions at zero, choose normal endpoint heights \(1,1/2\), and use uniform Neumann images. In every length-\(D\) branch put source \(1\) in holomorphic direction \(c\) at its interior vertex \(c\), for each \(1\le c\le D-1\), and zero normal momentum. In the length-\((D+1)\) branch put source \(1\) in direction \(c\) at interior vertex \(c+1\) and normal momentum \(\pi\) at vertex 1. All unspecified sources are zero.

For a standalone path with \(n\) edges the overall orientation sign on the angular holomorphic rows and radial real row written below is
\[
\sigma(n,D)=(-1)^{Dn+(\binom n2+n-1)\binom D2}.
\]
Indeed each directional relative-incidence sign is \((-1)^{n-1}\), each choice of a \(-J\,dt\) contributes \(-1\) per direction, and grouping edge-to-direction and then putting integrated slots first adds the displayed binomial factors. With holomorphic displacement zero the holomorphic factors are \(-dp_c\) (or \(-dp_{c+1}\)), and moving \(ds\) from the real factor past them cancels their \(D-1\) signs. The time volume in \((s,p)\) has orientation \((-1)^{n-1}ds\wedge d^{n-1}p\). Therefore each ordinary volume factor is
\[
V_D=\sigma(D,D)(-1)^{D-1}\,\frac{2\sqrt\pi}{(D-1)!}.
\]
Both real image displacements \(R=1/2,3/2\) are positive. Denote \(f_R(t)=e^{-2\pi R\sqrt{t(1-t)}}\cos(2\pi Rt)\). At infinite upper cutoff the distinguished factor is
\[
G_D=\sigma(D+1,D)(-1)^D\sqrt\pi\sum_{R=1/2,\,3/2}
\left[\int_0^1\frac{(1-t)^{D-2}}{(D-2)!}f_R(t)\,dt
      -\frac{1}{(D-1)!}\right].
\tag{1}
\]
The sign \((-1)^D\) comes from the inward Schwinger boundary relative to the angular outward boundary. The radial moment after averaging the signed normal momentum is \(\sqrt\pi/R\) times \(f_R(p_1)\), multiplied by \(R\) from the radial row. The one remaining angular integral is
\(\int_{\partial\Delta_D} f_R(p_1)\,dp_2\wedge\cdots\wedge dp_D\). Apply Stokes, slice at \(p_1=t\) (slice volume \((1-t)^{D-1}/(D-1)!\)), then integrate by parts to obtain (1). The derivative of \(f_R\) has only integrable square-root endpoint behavior. Because \(f_R(t)<1\) in the open interval, each bracket in (1) is strictly negative. Hence \(T_{D,P}\,G_D V_D^{P-1}\) is a **nonzero exact normalized kernel** for every \(D\ge2\) and every \(P\ge1\).

In this same source family, any holomorphic current word is a polynomial in the corresponding angular \(p_c\)'s (ordinary) or \(p_{c+1}\)'s (distinguished). The ordinary factors then use simplex monomial factorials. In the distinguished factor, the sliced angular polynomial gives a polynomial in \(t\) whose derivative multiplies \(f_R(t)\) after integration by parts. Thus arbitrary marked values in this source family reduce to polynomial moments of \(f_R\) and endpoint evaluations.

## Five-dimensional closed form

More generally all polynomial moments of \(f_R\) above are finite combinations of elementary functions and the sine integral. Let \(z=\pi R\) and write \(t=(2+w+w^{-1})/4\) on the counterclockwise upper unit arc \(w:1\to-1\). For a real polynomial \(W\),
\[
\int_0^1 W(t) f_R(t)\,dt
=-\tfrac14\,\Re\left[e^{iz}\int_{\rm arc}
 (1-w^{-2})W\!\left(\frac{2+w+w^{-1}}{4}\right)e^{izw}\,dw\right].
\]
The Laurent polynomial gives elementary recurrences for all powers of \(w\) except \(-1\), and the latter integral is \(i[\pi-2\operatorname{Si}(z)]\). This follows by deforming the arc to two real segments and a small upper semicircle around zero. For \(D=3\), the required weight is \(W(t)=1-t\). At \(z=\pi/2,3\pi/2\) the resulting value is
\[
J(z)=\frac{2/z^2+1-\sin(z)z^2[\pi-2\operatorname{Si}(z)]/2}{16}.
\]
The per-path signs give \(V_3=\sqrt\pi,\ T_{3,P}=1\); thus the exact normalized \(H=2,T=1\) value is
\[
(\sqrt\pi)^P\left[J(\pi/2)+J(3\pi/2)-1\right],
\quad J(\pi/2)=0.0823128103760817\ldots,\quad
J(3\pi/2)=0.0159761384311519\ldots .
\]
For \(D=2\), oddness of \(f_R\) around \(t=1/2\) instead leaves the elementary result in the prior note.

## Replay

Run: OPENBLAS_NUM_THREADS=1 python -B subject/foundations/defects/check_halfspace_higher_uv.py

The direct Gaussian/image-cofactor implementation checks all missing-time components at one loop for \(D=2,3,4\) without assuming path factorization. The closed sine-integral expression is checked against 45-digit direct angular integration.
