# Pure first jets of the normalized physical onset slopes: both axes

Use t=1/r, y=1/g and the raw positive-source parameter xi.
The slope observable is the one-sided d(xi/r)/dg at each axis's
own zero-source entry. Put h=y+xi/r and
F(t,h,y)=R(h)+t[S_pure(h)+y² R''(h)/12]+O(t²).
At either simple limiting root z of R the moving axis has
y'(0)=−[S_pure(z)+z²R''(z)/12]/R'(z). The normalized onset gauge
slope is S_axis(t)=y²+2ty³K with K(0)=R''(z)/(12R'(z)).
Thus its first jet is exactly

    S_axis'(0) = -2 z S_pure(z)/R'(z).

This identity holds at both axes, independent of the sign of R'.
It is important that the axis position is moving: the covariance
term in the axis shift cancels the explicit covariance contribution
to the gauge slope.

The independent limiting check writes D=−zR'(z) as
Σ_(k<7)(7−k) A_k z^k using R(z)=0 and writes W=2z² S_pure(z).
On the lower bracket .003885<z<.003962, D<0. On each of 16 cells,
both −W+lo D and W−hi D have strictly positive directed affine
controls, with lo=−61/500000 and hi=−3/40000. These test
lo<W/D<hi without decorrelating numerator and denominator. The
upper checker has D>0 and independently gives 100<W/D<127.
Both replays include all 36 shared perturbations. The previously
derived lower response bound (−.00011,−.00008) is sharper; the
new independent pure-jet interval (−.000122,−.000075) is stated
as verified, not intersected with a point estimate.

| physical axis | first jet independently enclosed | adjacent physical normalized-slope gap |
| --- | --- | --- |
| lower branch, second entry | −.000122 < S_axis'(0) < −.000075 | 4e−7 < r(r+1)(S_(r+1)−S_r) < 1.6e−4, all r≥1 |
| upper branch, first entry | 100 < S_axis'(0) < 127 | 5 < r(r+1)(S_r−S_(r+1)) < 333, r≥16 only |

Hence the lower slope approaches z_lo² from below, the upper slope
z_hi² from above. These are normalized source slopes in the positive
physical g direction. An overall sign or positive scalar convention
for F cancels from S_pure/R' (a t-dependent scalar adds only a
multiple of R to the first jet, vanishing at z). However changing
the plotted observable or coordinate is not a harmless convention.
At each moving axis the normalized y-slope equals −1−2tyK; its
first jet is −2z K(0), negative on both axes, rather than the signed
physical gauge comparison above. For raw dxi/dg, multiplication by r
gives r z²+S_axis'(0)+O(1/r); its adjacent increase is eventually
positive on both axes, and should not be described as the normalized
slope decreasing on the upper axis. Neither assertion describes
the clipped value precisely on the side where the positive root is
absent.

Replay lower_axis_first_jet_cancellation.py and
upper_axis_first_jet_cancellation.py against axis_exterior_portable.json.
Standard library, with finite_gauge_portable.py and
axis_exterior_portable.py in the same directory.
