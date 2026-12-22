# Large-gauge sharpness and the onset caveat

Fix a physical integer count r and a permitted shared exterior.
Let y=1/g, u=y^2, t=1/r, h=y+xi/r, and F(t,h,u)=0.
For either simple physical root near y=0, put K(u)=(F_u/t)/F_h
on that root. Here K'(u) is a total derivative along that fixed-r
root, not a partial derivative at fixed h. The pure root is
simple in both archived finite-count response checks. Thus h
and K are analytic in u near zero.

The identical normalization applies to upper and lower. Direct
implicit differentiation of the archived h and F definition gives

    h_u = -t K,
    xi_y = -r - 2y K,
    xi_yy = -2K - 4y^2 K',
    xi_g = r y^2 + 2y^3 K,
    xi_gg = -2r y^3 - 6y^4 K - 4y^6 K'.

In particular, writing K0=K(0), K1=K'(0), one obtains at fixed
r and exterior

    xi(infinity)-xi(g) = r/g + K0/g^2 + K1/(2g^4) + O(g^-6),
    xi_g = r/g^2 + 2K0/g^3 + 2K1/g^5 + O(g^-7),
    xi_gg = -2r/g^3 - 6K0/g^4 - 10K1/g^6 + O(g^-8),
    g^3 xi_gg/(2r) = -1 - 3K0/(rg) - 5K1/(rg^3) + O(g^-5).

The archive UPPER_RECIPROCAL_GAUGE_RESPONSE.md gives
.026<K0<.975 for every upper physical count. The separate
LOWER_RECIPROCAL_GAUGE_RESPONSE.md gives .85<K0<8.34 for
every lower physical count. The common normalized limit is
therefore -1 and both approach it from below for sufficiently
large finite g at fixed r and exterior. No alternative upper
normalization is needed. The limit establishes the sharp
leading coefficient at infinity for both; by itself it does
not give the global upper inequality g^3 xi_gg/(2r)<-1.

For the actual lower branch that stronger global inequality
does follow analytically: wherever it is positive, the
archived reciprocal-gauge certificate gives xi_yy<0 and
xi_y<-r. Thus

    xi_gg = y^4 xi_yy + 2y^3 xi_y < -2r y^3.

The lower normalized global upper bound -1 is sharp (its
supremum as g tends to infinity at any fixed r and exterior).
The all-count upper proof establishes strict xi_gg<0 on its
full physical domain, with the above sharp large-gauge
asymptote; no global upper bound by -1 is asserted here.

At either finite simple onset g_*=1/y_*, the physical branch
appears as g increases and has a strictly positive one-sided
slope. Indeed at its diagonal root h=y,

    xi_g(g_*+) = r y_*^2 (F_h+F_y)/F_h > 0,

where F_y is partial at fixed h. For the upper chart F_h<0
and the diagonal derivative F_h+F_y<0; for the lower branch
the formula also follows from xi_g=y_*^2(r+2y_*K)>0.
The curvature asserted here is ordinary on the positive
physical branch (with the checked one-sided limit). Setting
the source identically to zero for g<g_* gives a continuous
extension with a strictly upward jump in slope; that clipped
extension is not globally concave. This is not a sign change
of the physical curvature.

The statements use archived response bounds and direct
differentiation only, with no new graph calculation. The
O terms written above are at fixed r and exterior; they are
not asserted as uniform asymptotic constants across counts.
