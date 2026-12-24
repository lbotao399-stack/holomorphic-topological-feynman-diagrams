# The exact finite-part transition atlas on every physical fixed-q line

Use the corrected physical separated source and coordinates z=1/b, q=(1+z)t/(1+t). At fixed 0<q<1 the physical z interval is `max(0,2q−1)<z<1`. There are two exact q thresholds:
- q_inf, the unique zero of 16q²−24q+7+m(q) on (0,1/2), with exact bracket .4476058483<q_inf<.4476058558;
- q_C∈(.826114765,.826114767), the established normalized collision threshold solving 2q m(q)=1.
Here m(q) is the exact arcsine tilted mean of x, using weight (1−qx)^−1/2.

The complete fixed-q finite-part census is:
| q range | C=0 pins (simple reduced roots) | Sign of C in increasing z |
|---|---|---|
| 0<q≤q_inf | exactly one, d(q) | +,− |
| q_inf<q<q_C | exactly two, a(q)<d(q) | −,+,− |
| q_C≤q<1 | exactly one, d(q) | +,− |

Both branches are strict increasing analytic functions on their entire stated q domains; d is the lower t-constant curve and a is the upper t-constant curve. The pins at z=0 and z=2q−1 removed at the equalities are excluded physical boundaries. This classifies finite-part transitions, not finite-phase multiple roots or bounded real-phase zeros. The sign-selected far-negative escape is addressed by the separate established local separated-endpoint theorem; it is not needed for this finite-part census.

## Exact quartic in the physical z coordinate

Set P(q,z,m)=A_new+B_new m with
`A_new=(1−z)(16q²−12qz²−36qz−24q+7z³+21z²+21z+7)`,
`B_new=−24q²z³−40q²z²+16q²z+14qz⁴+46qz³+34qz²+2qz−7z⁴−20z³−18z²−4z+1`.
The replay verifies from the exact physical finite-part row `sign C=sign P`: the actual sign row −(A+Bm) is multiplied by the strictly positive `z³(1+z−q)²`. The exact signed finite-part rule identifies the zeros. The multiplicity used for the global count below is that of the explicit quartic.

For q≤1/2 use the degree-four Bernstein coefficients on z∈[0,1]. The first is `16q²−24q+7+m`, the three interiors are strictly positive, and the last is `−48(1−q)²m`. The first interior is the sum of nonnegative `(3/2)(2q−1)(4q−7)` and strictly positive `q(8q+1)m/2`. For the second interior, use m≤1 if its m coefficient is negative; then its lower bound (28q²−58q+30)/3 is positive on this interval; the other coefficient sign is immediate. For the third, use m≤5/8 here from m(0)=1/2 and m′≤1/4, giving strict positivity of `2(1−q)[7−2q−(8−7q)m]`. The derivative bound follows from the exact covariance expression m′=(1/2)Cov_q(x,x/(1−qx)), with independent ranges [0,1] and [0,1/(1−q)]. Therefore the first coefficient decreases strictly (derivative <−7), has the indicated unique q_inf crossing, and its exact rational bracket is from the portable positive-series replay.

For q>1/2 set `z=2q−1+2(1−q)y` and use the degree-four Bernstein coefficients on y∈[0,1]. The first has the sign of `2q m−1`. The next is `4q(1−q)²[3(2q−1)−(12q²−7q−2)m]`, always positive because 3(2q−1)−(12q²−7q−2)=(1−q)(12q−1)>0. The next two have signs of `9−(28q−13)m` and `7−2q−(17q−4)m`, respectively. The second cannot be nonpositive while the third is nonnegative: the relevant two m thresholds are strictly ordered in the opposite direction, by `9(17q−4)−(7−2q)(28q−13)=56q²−69q+55>0`. The last coefficient is strictly negative again. Hence after the positive second coefficient there is only one transition to negative; together with the first endpoint sign this gives the stated maximal counts by Bernstein/Descartes. At q_inf or q_C the first coefficient vanishes, and the positive next coefficient proves strict initial interior positivity without counting the excluded endpoint.

Existence follows from the endpoint signs whenever the initial sign is positive. Whenever the initial sign is negative, the intermediate pin z=7/10 is physical (since q<q_C<.85), and its C is strictly positive by the established compact all-pin finite-part strip at b=10/7. This creates both transitions. Thus all stated roots are simple, by saturation of the multiplicity bound. The same intermediate witness separates upper from lower t-crossing curves while both exist, and continuation identifies d on each remaining side. At the lower root C decreases in z and increases in q (the original lower t-crossing increases and t_q>0). At the upper root C increases in z and decreases in q. The implicit derivative dz/dq is therefore strictly positive on both entire branches.

## Endpoint geometry

As q↓0, d(q)=5/7+(17/378)q+O(q²), using m(0)=1/2, m′(0)=1/16 and the literal quartic derivatives checked by replay. The upper branch enters at a(q_inf+)=0. At this entrance P_z>0 by the next Bernstein coefficient and P_q<0 by the strict f derivative, so a(q) grows linearly and b=1/a diverges reciprocally. At q_C it exits at a(q_C−)=2q_C−1: the normalized first Bernstein coefficient grows strictly in q there, the next stays positive, and the y-coordinate decreases linearly to zero. These excluded endpoint facts follow by the exact endpoint signs plus uniqueness.

At the other extreme let ε=1−q and r=1−m(q). In the shrinking physical interval z=2q−1+2(1−q)y, the quartic divided by 4(1−q)² has limiting expression 4(6my²−11my+2m−6y²+7y−1). At (q,m)=(1,1) its sole root is y=1/4, its y derivative is −16 and m derivative −3/2. The analytic implicit equation and m→1 give
`d(q)=1−(3/2)ε+(3/16)ε r+O(ε[r²+ε]).`
No uniform assertion about actual bounded phase zeros, complex zeros, or a collided pin substitute follows from these finite-part equations.

Portable exact replay author EXIT0 in about 1.6 s.

The all-pin witness at b=10/7 is in the [published exact compact positive strip](../../../subject/foundations/nonlaman/mixed_four_terminal_all_ratio_constant_classification.md). A fresh independent cold run reproduced the exact Bernstein control implications, the rational bracket for q_inf, and both endpoint expansions. No bounded real-phase root count follows solely from this result.
