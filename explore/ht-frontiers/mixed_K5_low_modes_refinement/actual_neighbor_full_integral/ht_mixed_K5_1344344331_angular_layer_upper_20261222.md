# Second radial layer: retaining the physical y-u angular attenuation

Use the same physical measure transfer and x-conditioned ordinary
damping of ht_mixed_K5_1344344331_radial_rearrangement_20261222.md.
Keep also the whole physical paired beta factor J(m,n), with
m=exp(-2h_yu), n=exp(-h_xy-h_xu-h_yu)≤m by triangle. Pointwise,
 J(m,n) ≤ J(m,m)
        = ∫_0^1 sqrt(1-w²)/sqrt(1-m w²) dw
        ≤ π/4+(1−π/4)m.
The last inequality is the endpoint secant of a convex function of m:
for each w<1 the displayed integrand is convex, and the integrals at
m=0 and m=1 are π/4 and 1 respectively. The entire exact mode sum is
used, not an asymptotic or a pressure on any individual signed term.

At fixed x, write the two remaining densities as W_y exp(-h_xy/2)
and W_u exp(-h_xu/2). Each is ≤L=1/(2√2 π) and has mass ≤
B_*=[π/(4√2)] A_*, where A_* is the outward bound from the earlier
rational replay. For each y use the layer principle a second time:
the integral of the u density against exp(-2h_yu) is at most that
of density L on the y-centered ball of mass B_*. If its radius is r,
D=B_*/(2πL), cosh r=1+D, s=exp(-r), this integral is exactly
2πL[(1−s)/2−(1−s³)/6]. Rational replay checks .529<D<.532, hence
s>.37, and the bracket is decreasing in s on [0,1].
Therefore the angular weighted x-conditioned product is at most
B_*²[π/4+(1−π/4)*.298]. Multiply the bound by the actual x-star
mass π/4 and external 128√π. This yields strict whole J/4 <21.4,
including every ideal region; no grids, unrelated subtractions,
or modifications of the three reference weights.

Replay: python3 ht_mixed_K5_1344344331_angular_layer_upper_20261222.py
