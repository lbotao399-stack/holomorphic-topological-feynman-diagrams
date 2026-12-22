# The below-barrier all-mode sign persists on an open unequal-gap set

Use the actual full weighted physical regular conditional integral over heights, with its unnormalized pin measure. Around the fixed balanced point
 (s_L,s_M,s_R)=(-h_0,0,h_0),   exp(h_0)=2993/2000=1.4965,
there is an open neighborhood in all three axial variables on which this integral is strictly negative. In particular both sides of the unequal-gap condition are represented. This is conditioned on the axial coordinates, not a claim about the full axial-integrated sign or a new whole endpoint. A quantitative radius is not needed for this local result.

## Exact regularized representation, also at a zero axial pin

For each edge e=(i,l) let d_e=|s_i-s_l|, b_i=tanh t_i, c_i=sqrt(1-b_i²), and set
 A_e=cosh d_e−b_i b_l,
 G_e=sqrt[A_e²−(1-b_i²)(1-b_l²)].
The actual Fermi geometry gives exp D_e=(A_e+G_e)/(c_i c_l); hence the outer ordinary factor n=exp(−L) is exactly
 n=Π_i(1-b_i²) / Π_e(A_e+G_e).
Extract that outer n (not n^k from the generating function separately). The original unnormalized pin factors ∏ db_i/(cosh s_i−b_i) turn into ∏ρ_(s_i)(b_i) db_i, times the nonsingular factor [Π_e(A_e+G_e)]^(−1), with
 ρ_s(b)=(1-b²)/(cosh s−b).
For |b|<1 the exact bound 0≤ρ_s(b)≤1+b≤2 holds; at s=0 one simply has ρ_0(b)=1+b. Thus this extraction removes the singular central pin, without making any claim that its isolated normalized probability law exists.

The remaining actual all-weighted-mode kernel at each mark is
 ∫₀¹ S(nw²) sqrt(1−w²) K_w(d;b_i,b_l) dw,
 S(z)=[1+26z+66z²+26z³+z⁴]/(1−z)^6,
 K_w²=(1−w²)A_e+(1+w²)G_e.
Here the same n is used for every mark and includes every true side. In a compact axial neighborhood with all three d_e bounded away from zero, A_e+G_e≥2(cosh d_e−1)>0 is uniform even at b_i=±1. Also n≤exp(−2 axial span)≤ν<1 uniformly, and the kernel/score combination is continuous and uniformly bounded on the closed cube of b's and the w interval. Each ρ_s is continuous as a function of s at every fixed |b|<1, dominated by 2; the corner (s,b)=(0,1) is immaterial for integration. Dominated convergence therefore proves joint continuity of the unnormalized physical conditional integral in all three axial variables throughout this neighborhood, including across one exactly zero pin. This is a same-owner statement: no hidden division by a divergent normalized pin mass and no omission of ideal heights.

At the displayed point the earlier explicit zero-center phase proof gives strict negative regular sign since 1.49635<1.4965<r_*. The latter inequality can be checked by r^5−r^4−r−1<0 at r=2993/2000. Therefore continuity of the actual integral gives an open neighborhood of strictly negative values. None of the axial gaps is zero, so small neighborhoods preserve the same ordering. Physical mode/pin labels remain unchanged.

## Positivity at some individual heights persists, and exact pin modulus

The same balanced point lies strictly below the sharp all-height pointwise barrier. At some sufficiently large but FINITE heights with middle and extremes of opposite sign, its exact regular integrand is strictly positive by the earlier sharp simultaneous-extreme construction. With those heights fixed, the kernel is continuous in the axial coordinates, so this positive pointwise configuration persists in a neighborhood. Intersect the two neighborhoods: strict negative full-height conditional averages coexist with strict positive individual-height configurations on an actual open set of unequal gaps. This does not assert a global sign or give a pointwise proof over the entire orbit.

For future quantitative estimates, the only apparent singular pin has an exact L1 difference
 ∫_(-1)^1 |ρ_s(b)−ρ_0(b)| db
 = (cosh s−1)[(cosh s+1) log((cosh s+1)/(cosh s−1))−2]
 = O(s² log(1/|s|)).
On compact nonzero-gap axial neighborhoods the remaining regularized kernel is uniformly locally Lipschitz in the axial coordinates, because G_e≥cosh d_e−1>0, n stays away from one and all generating derivatives are bounded. A full explicit numerical modulus would require additional constants and is not claimed. At fixed balanced h the integral is symmetric under m↔−m by swapping the two outer height labels. In the displayed regularized form the kernel then depends only on the fixed gaps, and the smooth outer pin factors have a canceling first-order term by this exchange. The central pin modulus consequently gives an O(m² log(1/|m|)) change along the balanced-center direction at m=0. No quadrature or publication.
