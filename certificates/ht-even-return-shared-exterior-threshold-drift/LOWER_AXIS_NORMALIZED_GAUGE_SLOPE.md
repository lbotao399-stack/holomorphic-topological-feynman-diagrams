# Uniform normalized lower response and its physical axis slope

Use the same shared exterior coefficient box as the three established
lower reciprocal-gauge response, curvature, and clipped expansion
certificates. No new coefficient computations. Write y=1/g, u=y²,
w=ξ/r, z=z_lo, κ=R''(z)/(12R'(z)), A=A_lo. The lower physical branch
is defined only for y<y_r; all axis derivatives are one-sided from
that branch. The algebraic endpoint y=0 denotes infinite gauge.

Exact derivative laws on this domain are

    w_y = -1 - 2y K/r,
    w_yy = (-2K-4u K_u)/r,
    w_g = -y² w_y,
    w_gg = y⁴ w_yy + 2y³ w_y.

Consequently both normalized and raw positive-source branches are
strictly increasing and strictly concave in finite g on their lower
physical branch. This is not a concavity theorem for the clipped
continuation: it has a positive jump in slope at axis entry. Raw
derivatives are exactly r times the normalized derivatives at a
fixed count. No covariance in another width or between counts is
being differentiated.

For r≥256 the previously checked inequalities
|K−κ|≤105/r, |K_u|<6274/r, and y≤.004 imply

    |w_y+1+2κy/r|≤.84/r²,
    |w_yy+2κ/r|<211/r²

uniformly up to the axis. At the axis set d=y_r−z. The virtual
root remainder (before physical clipping) gives
|d−A(y_r)/r|<.318/r² and |d|<.016/r. Indeed
|A|<.013801, and .013801+.318/256<.016.
Since A(y)=A(0)−κy², 0<κ<8.33, and z,y_r≤.004, we have

    |d−A(z)/r| < (.318+8.33*.008*.016)/r² < .3191/r².

Therefore the y-slope at entry differs from −1−2κz/r by
less than 2(.004*105+8.33*.016)/r² <1.107/r².

The one-sided normalized physical gauge slope at entry, S_r, is
y_r²+2y_r³K(r,y_r²)/r. It has the expansion

    |S_r−z²−(2z A(z)+2κ z³)/r| < .00284/r².

To verify, the first square error is bounded by
(.008*.3191+.016²)/r². For the cubic term use
|y_r³−z³|≤3(.004)² |d|; its error is at most
2((.004)³*105+8.33*3(.004)²*.016)/r². Their sum is
.00283503488/r². Every decimal in these inequalities is rational.
Using .003885<z<.003962, −.013801<A(z)<−.010807,
and 6.26<κ<8.33 gives

    -.00011 < 2z A(z)+2κ z³ < -.00008.

In particular S_r<z² for every r≥256, uniformly in the shared
exterior box, and approaches that positive limit from below. This
does not assert that successive S_r are monotone. The raw gauge
slope is r S_r, so tends to infinity linearly with r rather than to
the normalized limit z².

Dependencies: LOWER_RECIPROCAL_GAUGE_RESPONSE.md,
LOWER_RECIPROCAL_GAUGE_CURVATURE.md, LOWER_CLIPPED_EXPANSION_ALL_COUNTS.md.
