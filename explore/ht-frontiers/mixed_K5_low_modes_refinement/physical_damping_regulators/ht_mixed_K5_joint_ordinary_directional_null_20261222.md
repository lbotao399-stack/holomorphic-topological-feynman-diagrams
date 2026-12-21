# Exact joint ordinary null profile with both mixed logarithms matched

Here both actual ordinary cutoff traces, centered 3333333333 and
noncentered 3243333342, agree at EVERY scale with their respective
negative-unit-window native traces, even after adding the same
directional profile. Thus all their ordinary Abel logarithms
remain matched. The mixed leading and the specified mixed
1344344331−2334343332 difference log are also matched. No
larger set of mixed logarithms or equality of full germs is claimed.

## Exact physical symmetry, independent of site-profile asymmetry

In the fixed hyperbolic split chart the isometry exchanging opposing
anchors A0,A3 fixes A5, preserves all the LABELED moving pair
distances, and sends each axial s to −s. The centered ordinary
carrier is invariant under it. The noncentered actual tilt relative
to it is exp(s_u−s_x) or its inverse. Therefore for EVERY profile
depending on the labeled pair distances (even if asymmetric under
moving-site permutations), integration can replace the tilt by
cosh(s_u−s_x) using this simultaneous anchor reflection. No
moving-site exchange has been used for that replacement.
Now the centered carrier is fully S3-symmetric, and the noncentered
cosh carrier is invariant under precisely the needed x/u exchange.
Under x/u exchange the side ratios p,d exchange and q is fixed.
Thus a profile correction antisymmetric under p↔d integrates
to zero in both actual ordinary carriers exactly, at every cutoff.
The support depends only on the true perimeter and is preserved.

For the mixed difference, its centered spoke carrier is likewise
invariant under anchor reflection (the two opposing powers are
equal at each centered site). The two actual mixed tilts e^(Y/2)
and e^(3Y/2) may again be replaced by cosh values via this
reflection with an asymmetric distance profile. Hence the same
even difference factor applies to the mixed target calculation.

## Exact two-dimensional solution with positive retention

Write f(t)=(1−t)t² and introduce the antisymmetric test functions
 X=(d−p)/2, Y=(f(d)−f(p))/2.
For an antisymmetric correction, the two mixed direction
pairings are exactly E[g X], E[g Y], since they are the
antisymmetric projections of d and f(d) under the symmetric
tangent reference law. The exact rational Gram from that law is
 [ [2/165, 31/8580], [31/8580, 599/554268] ].
It is positive definite by exact determinant or by the nonconstant
secant slope of f on strict triangle directions.

Use the actual radial profile
 Ψδ=−1_[L≤δ]+1_[3δ<L≤6δ](αX+βY),
 α=−45377655347/61821372420, β=4894005883/1994237820.
These solve the Gram equations with RHS
 (−11/(48·31·3⁵), 203/(7150·127·3⁷)).
The factors come from the same exact mixed leading power five
and next mixed-difference power seven, respectively, with the
unit-window baseline. Thus the two specified mixed logarithms
are matched. Since 0≤p,d≤1/2 and 0≤f(t)≤1/8 on that range,
 |αX+βY|≤|α|/4+|β|/16
 =111074934587/329713986240<1/2.
The retained weight is everywhere >1/2. The exact symmetry
rather than truncating an ordinary moment is what now preserves
both true ordinary traces. The mixed masses themselves need not
be preserved.

Replay: python3 ht_mixed_K5_joint_ordinary_directional_null_20261222.py,
with the previous exact rational directional Gram helper beside it.
