# Two-sided actual positive modezero with the same four physical moments

Canonical fixed real mixed K5 label 2244343341 only. This compact
conditional fixture is at the exact asymmetric retained pair
q_x=9/8, q_y=7/8, v_x=3/5, v_y=−3/5, both cos(theta_i)=4/5,
inside the unmasked original (32,32) radial ownership. Spare positive
longitudinal only, |theta|≤pi/4 and psi∈[3pi/8,7pi/16].
Split at theta=0; upper versus lower uses exactly these same two
true physical sign halves, not a replacement proxy cutoff.

On each sign half compute separately directed exact moments A and B
by the previously proved finite-psi t expansion and angular weight
moments. Bound R=A_density/B_density pointwise by a finite 16×16
directed geometric cover. On the positive longitudinal side, its
formula simplifies to
 R=c^(9/8) [c_x^(9/8)/c_y^(9/4)] (V_x/V_y)^(3/2) / j(m)^3,
where c=cos(theta), t=(sqrt(1+(c tan(psi))²)+c tan(psi))^(-1),
V_i is the exact quadratic-root transfer, and m=(qy t c c_y V_y)^2.
The ratio cover uses rigorous trig intervals, positive quadratic roots,
and conservative exact 1−m/4≤j(m)≤1. Pointwise R interval is then
converted to its positive affine secant of r^(2/3). Consequently
lower is the weighted affine combination of the two directed
moment lowers; upper is their directed Hölder product. Two signs add
positively. K_xy=(pi/4)e^(-h_xy) is included on both sides exactly
once; no retained mass or external 128sqrt(pi) is added here.

Ranges and results from stdlib EXIT0:
 θ≥0 R in [1.1782499078962223762975,1.8701397001948089518077],
        conditional L .0011099924116738219848,
                    U .0011164973025730111791.
 θ≤0 R in [.4226064918045296636867,1.2988901825483052565173],
        conditional L .0007972911950751109790,
                    U .0008186240915182587966.
Tying both signs to the same support gives
   .0019072836067489329639 < I < .0019351213940912699756.
The independently evaluated exact true series lies within
[.0019293610230116500854,.0019293978143701947149],
also enclosed by the earlier independently direct geometric
theta/psi fixture on this same physical support. The upper is
smaller than the unsplit exact-Hölder supplier interval, as expected.
This is an actual two-way method demo, not a sharper point evaluation
than the known direct true series or an interpolated whole modezero
result.

Run Python3 ht_mixed_K5_psi_slice_two_way_secant_Holder_20261221.py
SHA 6bcbf5eea608776c28d2f6de794325e3e14886e7c533375f0ffd0a93b60fb11e;
the input finite-psi fixture and exact helper chain are inherited
and hash-pinned by that source.

For a full-domain tolerance eps (geometry only), the three-site
boundary cutoff takes delta=O(eps) by the explicit linear tail.
Retained angular metric widths eta_x, eta_y=O(eps) because the
conditional product varies linearly Lipschitz; the spare width
eta_u=O(sqrt(eps)) because its round-free secant/Hölder gap is
quadratic. Thus per-site graded counts are O(eps^-3),
O(eps^-3), O(eps^-2), hence geometry-product count O(eps^-8),
with interval moment errors independently budgeted O(eps) in the
weighted sum. This is neither wall-clock complexity nor a uniform
bound for arbitrary graph labels/negative modes. The phase and
positive product used here are only this modezero variable sector.
