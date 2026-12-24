# Lower physical source response, uniformly to onset

Use the same shared triangular coefficient box as the upper response
and lower clipped expansion. Write t=1/r, y=1/g0, u=y^2, and
h=y+xi/r. Let h_r(u) be the lower virtual root in the inherited
certified tube on 0<=y<=1/250. Let y_r be its axis entry:
h_r(y_r^2)=y_r. The all-count phase and lower tube place this
entry inside the tube. Physical lower roots exist only for y<y_r
(including the algebraic infinite-gauge endpoint).

In the centered polynomial F(t,h,y), every monomial involving y has
even y power and a factor t. Put L=F_u/t, as a polynomial even
at t=0. The checker proves F_h>0 throughout the tubes and
0.85<K_r(u)<8.34, where K_r=L/F_h evaluated at h_r(u).
By implicit differentiation K_r=-r dh_r/du. Thus:
    
    xi(r,infinity)-xi(r,g0)-r*y = integral_0^{y^2} K_r(v) dv;
    xi(r,g0) = r*(y_r-y) + integral_{y^2}^{y_r^2} K_r(v) dv.

The two bounds on K_r multiply each integral's interval length.
In the second formula the error above r*(y_r-y) is strictly between
0.85*(y_r^2-y^2) and 8.34*(y_r^2-y^2) for y<y_r. This is uniform
relative control even arbitrarily close to the newborn root. Its
one-sided y-derivative is -r-2*y_r*K_r(y_r^2); this endpoint and all
negative virtual values are excluded from physical root counts.

At t=0, K is independent of u and equals
kappa_lo = R''(z_lo)/(12*R'(z_lo)): the second centered moment is
t/6 and the higher nonzero moments start at t^2. The signed
limiting coefficient A_lo is therefore A_lo(0)-kappa_lo*y^2.
The last t-cell also proves 6.26<kappa_lo<8.33. Along its continued
root h_t=-F_t/F_h; differentiating the quotient bounds |K_t|<105
for 0<=t<=1/256, uniformly in u. Thus replacing K_r by kappa_lo in
either integral costs at most 105/r times the integration length
for r>=256, including arbitrarily close to the axis. Formal
noninteger t enters only through polynomial continuation.

Replay: python lower_reciprocal_gauge_response.py axis_exterior_portable.json.
Uses the SHA-pinned portable input and finite_gauge_portable.py exact
rational Bernstein controls. Printed decimals are diagnostic only;
the tighter displayed last-cell curvature bounds follow from the
same rational intervals.
