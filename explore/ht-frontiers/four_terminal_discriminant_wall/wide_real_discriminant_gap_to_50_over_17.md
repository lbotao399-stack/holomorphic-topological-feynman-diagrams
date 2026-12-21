# Wide all-pin finite discriminant gap up to b = 50/17

For the corrected physical ordered separated four-terminal source, there is no finite real multiple root anywhere in
**5/2 ≤ b ≤ 50/17, 0 < t < 1.**
Together with the smaller positive-width wall, the connected full gap is 500/201 ≤ b ≤ 50/17. In particular the right-hand edge of the certified gap lies at b=2.941176…, below the distinct nearby finite cusp. Neither endpoint is claimed sharp and no topology beyond this gap follows.

The existing low-middle theorem (b∈[2,3], 0<t≤.60) and upper theorem (b≥2, .94≤t<1) leave .60≤t≤.94. On that compact chart, write F_s for the corrected physical normalized profile and G=e^{-ξ}F_s. The normalized ratio is above the sharp decreasing-density threshold; thus G′ is strictly decreasing if C≤0, or has at most one turn from increasing to decreasing if C>0. The latter follows from the one true sign change of the pushed density and the Laplace-transform variation bound for G″.

At the right fence ξ=5/2 both G′ and G″ are strictly negative in one full pin box, hence G′ remains negative thereafter. At the left fence ξ=−5/2 the replay checks everywhere at least one of the following alternatives:
1. G″>0 and G′<0. Then G′<0 at every smaller phase.
2. F_s<0 and either G″>0 or G′>0. The one-turn shape allows only local minima of G at smaller phase, and any such minimum is at most the negative value of G at the fence.
Strictness excludes all left/right finite multiple roots. In the central phase interval the replay instead tests the joint condition directly: on each box at least one of F_s, e^ξG′, or a rational linear combination 4F_s + u e^ξG′ has strict uniform sign. Therefore F_s=G′=0 is impossible, even where individual entry signs cannot be certified separately without many more subdivisions.

The exact corrected raw kernel is checked symbolically. Write z=1/b=37/100+3w/100, |w|≤1. The physical tilt and phase series are first truncated with exact arcsine/beta moments. The finite polynomial is then truncated at w degree 22 with an explicit complex Cauchy bound at |w|=20/3: in this disk |z|≤57/100 and the tilt series is bounded by 12; the phase series and differentiated versions are bounded by 13 after removing the explicit polynomial ξ factors. The total uniform scalar-and-derivative error is <7.324×10⁻¹⁰. The cone guard uses the sum of absolute combination coefficients times the individual error guard. The full exact run exits 0: 70 adaptive left boxes, 27 central boxes, and one box per right sign. These are exact box ranges, not point sampling.

The same global real-root count holds in the new gap: one simple when C>0, no real root when C≤0. For a fixed b in this interval the established all-ratio constant theorem gives one finite sign transition of C, from positive to negative as t increases. Within each open sign interval no root escapes phase infinity on compact pin subintervals, by the known uniform tail laws (nonvanishing C on the left and the strictly negative right tail). There are also no multiple roots by the proved gap. The counts are therefore constant in each sign interval, calibrated at t small by the low theorem and at t near 1 by the upper theorem. At C=0, any finite root would be simple and would persist toward the C<0 side, contradicting the already established zero count there.


See the [earlier wall and proof dependencies](POSITIVE_WIDTH_REAL_DISCRIMINANT_WALL.md) and [standalone exact middle replay](wide_real_discriminant_gap_replay.py).
