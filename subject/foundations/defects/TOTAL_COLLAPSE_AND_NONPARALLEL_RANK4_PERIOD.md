# Total-collapse support and an exact nonparallel rank-four homogeneous period

All statements concern the repository-normalized one-holomorphic/one-real Schwinger chain; all fixed positions are zero and antiholomorphic sources vanish. This gives a classification of the contributing **homogeneous** corners, an exact finite-box projective orientation, and a nonparallel graph with a nonzero globally integrated value and joint cutoff removal.

## Total collapse, not merely a pairwise corner

On each ordered time sector with the smallest t fixed to \(\varepsilon\), let \(r_i\in[0,1]\) be the ordered square-root time ratios, \(q=E-1\). The largest time there is \(S=\varepsilon/(\prod_i r_i)^2\). In the homogeneous ratio-chart theorem the zero-normal-momentum pullback is a bounded \(q\)-form on the closed cube, independent of S. Therefore the part with \(S>R\varepsilon\) has absolute bound
\[
C \operatorname{vol}\!\left\{\prod_i r_i<R^{-1/2}\right\}
=C R^{-1/2}\sum_{j=0}^{q-1}\frac{(\tfrac12\log R)^j}{j!},\qquad R\ge1.
\]
This follows using \(-\log r_i\) and the Gamma tail. The statement holds separately in each signed image channel and for each face that is covered by the sector charts. Thus the effective corner is total collapse: for any fixed positive surviving-time lower bound \(\eta\), the part with a time \(\ge\eta\) tends to zero as \(\varepsilon\to0\), and in the finer scaled sense the mass is tight in all \(t_i/\varepsilon\). A proper multi-edge corner with positive spectators cannot carry this homogeneous zero-mode mass. With fixed real Fourier momenta and **fixed upper \(L\)**, the same limiting mass is the zero-normal-momentum mass by the established \(L\)-dependent mean and damping bounds. This note does not infer a uniform joint \(L\to\infty\) result for nonzero Fourier momenta from those finite-L bounds.

At literal zero normal modes the top form is exactly radially basic: it is invariant under uniform time scaling and annihilated by the Euler vector \(E=\sum t_i\partial_{t_i}\). The finite-box combined inward lower chain equals its projective slice at any chosen \(t_j=1\) restricted by \(\max t/\min t\le L/\varepsilon\). Indeed every strictly positive ray meets the combined inward lower chain uniquely away from ties, at scale \(\varepsilon/\min t\). On each face, the radial vector points **inward** (its component on the fixed minimum coordinate is positive), so the map preserves the orientation defined by \(\iota_E(dt_1\wedge\cdots\wedge dt_E)\) on the projective slice and by inward normal first upstairs. Ties have lower dimension. The exactly bounded ratio-chart form on the finite union of cubes is absolutely integrable; hence this projective formula has joint cutoff removal whenever \(L/\varepsilon\to\infty\). In particular no compensating artificially assigned UV distribution is needed to interpret the total-collapse limit.

The smallest nonzero simple graph in this normalization has real rank two: rank one has no zero-normal-momentum Wick covariance term with odd real degree, while rank two with two D/D paths and central N already gives the homogeneous period \(-4\pi\lambda_1\lambda_2/3\) in the established parallel orientation. The following rank-four construction shows the same mechanism with an exact period on a genuinely different graph.

## Graph and exact split averaging

Use root r, junctions u,w, and three degree-two vertices x,y,z. In edge order take
\[
(b,a_1,d_1,a_2,d_2,c,e,a_3,d_3)
=(ru,rx,xu,ry,yu,rw,uw,rz,zw)
\]
with arrows as displayed. All nine edges are D. The degree sequence is \((5,4,3,2,2,2)\), unlike rank-four parallel junction \((5,5,2,2,2,2)\). Incoming/outgoing counts and D parities make all five real zero projections even, so the amplitude is not killed by a source at zero. Use holomorphic divergences \((\lambda_u,\lambda_w,\lambda_x,\lambda_y,\lambda_z)=(0,-3/2,1,1,1)\), and integrated ordering \((u,w,x,y,z)\) in each direction. Orient the projective slice by \(\iota_E\) of the displayed edge-time order and set \(t_e=1\).

Convolve the three D/D degree-two paths, with totals \(X,Y,Z\) and first-edge fractions \(s_1,s_2,s_3\). Choose the cycle basis \((a_1+d_1-b,\ a_2+d_2-b,\ a_3+d_3-c,\ b+e-c)\). In the holomorphic \(v\)-wedge the first three rows must fill the three split slots, with coefficients \(X\lambda_x,Y\lambda_y,Z\lambda_z\). The residual row is \(h=-J_b db+J_c dc-J_e de\). Its b,c coefficients on the slice are affine in the splits. The exact finite-box ratio region for each remaining time tuple is invariant under each \(s_i\leftrightarrow1-s_i\) (interchange the two original times of that path). Thus averaging h over the admissible splits uses their midpoint, **even before cutoff removal**; it does not require the split region to be a rectangular cube. This also holds after passing to the full projective slice, where the split volume is one.

Set \(P=1/b+1/X+1/Y,\ Q=1/c+1/Z,\ D=P+Q+PQ\). The effective midpoint divergences at u,w are \((\lambda_u+\frac12(\lambda_x+\lambda_y),\lambda_w+\frac12\lambda_z)=(1,-1)\). The resistor potential matrix on the slice is \(\left(\begin{smallmatrix}P+1&-1\\-1&Q+1\end{smallmatrix}\right)\) and its solution is \((Q/D,-P/D)\). Therefore
\[
h_b=Q/(bD)>0,\qquad h_c=P/(cD)>0.
\]
Also \(\det M=bcXYZD\) for \(M=CTC^T\) in the declared cycle basis (matrix tree identity or direct determinant), so the remaining hol prefactor is \(XYZ/\det M=1/(bcD)\).

## Real Gaussian and signed projective period

Switch the integrated vertices so that b,c and the three first-path edges are direct. The three convolved D pair sums at anchor zero are \(-2P_X(u),-2P_Y(u),-2P_Z(w)\) in closed-surrogate notation; b,c carry the direct forward forms \(P_b(-u),P_c(-w)\). On e=1 the remaining image \(\sigma\) has D weight \(\sigma\) and supplies \(D_1(u-\sigma w)(du-\sigma dw)\).

If h supplies db, b must be real spatial du and e supplies dw. The combined spatial/order sign in the base order \((b,X,Y,c,Z)\) is \(\sigma\), canceled by the image weight, and the time slots have numerator \(u^2 w^2\). If h supplies dc, c must be real spatial dw and e supplies du. The spatial/order sign and dc time-reordering sign are both negative, so their product is positive. The image sign therefore gives the difference of Gaussians times \(u^3 w\). Both moments are nonnegative with the same common orientation:
\[
\int u^2w^2(e^{-Pu^2-Qw^2-(u-w)^2}+e^{-Pu^2-Qw^2-(u+w)^2})\,du\,dw
=\frac{\pi[(P+1)(Q+1)+2]}{2D^{5/2}},
\]
\[
\int u^3w(e^{-Pu^2-Qw^2-(u-w)^2}-e^{-Pu^2-Qw^2-(u+w)^2})\,du\,dw
=\frac{3\pi(Q+1)}{2D^{5/2}} .
\]
The covariance inverse gives these identities with no analytic continuation. The four real time-slot half factors produce \(1/16\). After inserting h and the common factors, the absolute raw time density, before the overall real convolution/folding normalization, is
\[
\frac{\pi}{32}(bc)^{-5/2}(XYZ)^{-3/2}
\frac{PQ^2+4PQ+Q^2+3Q+3P}{(P+Q+PQ)^{9/2}}\,db\,dc\,dX\,dY\,dZ .
\]

Here is the common sign in the specified orientation. Hol complementary incidence sign is \(+1\) (the incidence minor joined with the time units at \(d_1,d_2,e,d_3\) and the complementary cycle minor both equal \(-1\)). Reordering edge-major to directions contributes \((-1)^4=+1\). In the real convolution, moving path interiors ahead of their earlier effective factors costs \((-1)^{1+2+5}=+1\), and the final u,w block reorder across three interiors is even. Thus the three convolution signs contribute \((-1)^3\), which cancels \((-1)^3\) from the D-folds, while the two forward central real signs multiply to plus. The real normalization is \(2^4\pi^{-5/2}\times(\sqrt\pi)^3\times 2^3=128/\pi\). The preceding base-order coefficients are positive in chart order \((s_1,s_2,s_3,b,X,Y,c,Z)\). In the original e=1 projective orientation the order is \((b,a_1,d_1,a_2,d_2,c,a_3,d_3)\); each \(da_i\wedge dd_i=X_i\,ds_i\wedge dX_i\), and moving the split slots first crosses \(1+2+4=7\) positions. Thus the indicated positivity has an overall **minus** in the required inward-projective orientation.

Finally invert the five remaining times. Grouping their conductances into P,Q produces Dirichlet masses \(2\pi/3\) and \(\pi/2\), with power \(P^{3/2}Q\). For each monomial \(P^iQ^j\) in the displayed numerator,
\[
\int_0^\infty\!\!\int_0^\infty
\frac{P^{3/2+i}Q^{1+j}}{(P+Q+PQ)^{9/2}}\,dQ\,dP
=\mathrm B(2+j,5/2-j)\,\mathrm B(i+j,2-i),
\]
by first setting \(Q=P y/(1+P)\). The five weighted values sum to \(4/3\). Hence the raw integral is \((\pi/32)(\pi^2/3)(4/3)=\pi^3/72\), and the actual projective period in the asserted orientation is
\[
\boxed{\displaystyle -\,\frac{16\pi^2}{9}}\;.
\]
Every intermediate real contribution after the symmetric split integration has the same sign; the computed integral is absolutely convergent. This is a globally integrated, jointly cutoff-removed, nonparallel **homogeneous zero-mode** example. It does not establish a fixed nonzero-frequency IR limit for arbitrary nonparallel graphs.
