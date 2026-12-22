# N6 actual regular double tune, first physical ε^5/2

This is a separate low-count construction using fractional subclusters, sharpening the general double-delay threshold from N8 to N6. It does not rule out N4 double tuning.

Use four forward unmoved pins near +1 with weights (1/2,1/2,3/2,1/2): the first two are paths, the third a direct, the fourth a path. The one rear pin is the other direct of weight 3/2, at −1. Thus all five unmoved pins have their actual N6 arm labels, with no coincident-cluster approximation needed after the thin limit. The total forward shape is M=3.

## Exact weighted transverse moment tune

For forward reciprocals take
a=(1+u, −1+u, q+η, q−3η),
with the weights above and small η>0. At the virtual base u=q=η=0, the weighted reciprocal series is F(t)=(1−t²)^−1/2. For the first half-power coefficients n=0,1,2, the transverse moment indices in the exact Dirichlet Stieltjes reduction of [the Dirichlet–Stieltjes reduction](EVEN_FRACTIONAL_DELAY_N8_AND_4R.md) are 2k+2n−M=3,5,7. Denote the weighted coefficient by h_j.

The u and q first derivative generating columns are tF/(1−t²) and 2tF, respectively. Their h₃,h₅,h₇ rows are
(3/2,1), (15/8,3/4), (35/16,5/8).
The η first derivative vanishes by the weighted zero mean (3/2)η+(1/2)(−3η)=0. Its second coefficient is even, so it does not enter any odd row. Its cubic odd coefficient is −4t³F, since [(3/2)·1³+(1/2)·(−3)³]/3=−4. Thus the η³ column for h₃,h₅,h₇ is (−4,−2,−3/2). The first two u,q rows have determinant −3/4; the implicit-function theorem gives exact u(η),q(η) tuning h₃=h₅=0, with no terms through η² and
u(η)=−4η³/3+O(η⁴), q(η)=6η³+O(η⁴).
The remaining h₇ coefficient is (35/16)(−4/3)+(5/8)6−3/2=−2/3, so h₇=−2η³/3+O(η⁴)≠0.

For fixed sufficiently small η>0, all four reciprocals are distinct and nonzero: the weights .5,1.5 are on the positive side and .5,.5 on the negative side. Total positive shape is therefore 2, an integer. The exact Dirichlet Stieltjes transform's upper-boundary phase is real nonzero, so the transverse finite parts vanish precisely at those weighted h₃ and h₅ zeros and the next is nonzero. The 2×2 limiting Jacobian in u,q remains nonsingular after fixing η.

## Actual thin geometry and regular lift

Set the forward angles to 2τ/a_i and the rear angle to π. Work on a compact parameter disk around the fixed small-η limiting solution: all knots remain finite, distinct, nonzero and of the same signs. The exact C¹ limit of scaled analytic coefficients from the previous even-delay proofs applies, as follows. Use the forward total share Beta(3,3/2) and internal forward law Dir(1/2,1/2,3/2,1/2). In the local affine scalar slice chart, support pairs stay fixed because the slice stays away from knots near the transverse origin. The same positive-coefficient ratio comparison in [the regular-delay construction](EVEN_REGULAR_HALF_POWER_DELAY.md) bounds the analytic parameter dependence of fractional weights against its integrable reference density. For a uniform affine projection density bound, condition on the internal relative shares within the positive and negative forward groups. Their two effective knots stay uniformly separated because the knot signs and distances from zero are fixed, and the total positive share is Beta(2,1), with bounded density. Reweighting internal shares in the thin coordinate chart contributes a bounded analytic weight ratio. The exterior first-derivative argument uses the fixed original simplex with a smooth t cutoff; its tail has |x| comparable to τ^−1 as before. Thus scaled A₀,A₁,A₂ converge uniformly, with C¹ for the first two, to the exact transverse functionals.

The nonsingular limiting 2×2 derivative and strict nonzero third margin lift for small finite τ by the preconditioned contraction/implicit-function argument. The actual solution therefore has A₀=A₁=0 and A₂≠0 with rank two in the two angle parameters. The actual forward pins are already distinct (no splitting step is needed), the rear pin is unique, and the forward knots of both signs ensure no successive angular gap reaches π. Opposite to the rear is no forward pin, since the reciprocal knots are finite nonzero, and no other antipodal relation can occur for sufficiently small τ. The two direct pins are separated. Hence this is a physical nonantipodal interior configuration in the original signed tree, with a local regular codimension-two tuning locus and first restored nonanalytic power ε^5/2.

A separate [rank-three N6 construction](N6_TRIPLE_HALF_POWER_TUNE.md) is also available.
