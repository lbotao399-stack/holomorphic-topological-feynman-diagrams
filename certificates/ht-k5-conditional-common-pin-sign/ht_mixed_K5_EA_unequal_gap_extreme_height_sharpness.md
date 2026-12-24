# Unequal axial gaps: sharp simultaneous saturation and the one-negative obstruction

Use the actual centered permutation E−A scores U_i and physical weights B_i, with sorted gaps 0<a≤b and opposite gaps d_1=b,d_2=a+b,d_3=a. The regular sign is the opposite of Σ B_i U_i. This note is conditional on axial positions and does not classify any complementary fully integrated period.

Restore the common cosine normalization K_i=B_i sqrt(c_1c_2c_3). For a pair with axial gap d and b_j=tanh t_j,b_l=tanh t_l, the exact positive beta integrand's squared factor is
 K_w²=(1−w²)A+(1+w²)G,
 A=cosh d−b_j b_l, G=sqrt[A²−(1−b_j²)(1−b_l²)].
Thus the uniform bounds from the balanced theorem apply at every individual gap: 2J_k(0)sinh(d/2) ≤ K_i ≤ 2J_k(0)cosh(d/2). For d>0 both inequalities are strict at every finite height tuple. The limits at b_j,b_l→±1 are the lower bound if the signs agree, the upper bound if they oppose, simultaneously for every beta variable and hence for every k.

## Both extremes negative: a sharp exact inequality

Suppose U_1<0, U_3<0 (always U_2>0). Then the ALL-height strictly negative regular sign holds exactly when
 H(a,b) = U_2 sinh((a+b)/2)+U_1 cosh(b/2)+U_3 cosh(a/2) ≥0.
Indeed the true E−A weighted score is bounded from below by the common positive multiplier times H. This uniform lower is sharp: take both axial extremes to positive transverse infinity and the middle to negative transverse infinity. The opposite side of the positive middle mark then uses equal endpoint signs and attains its lower bound, while both opposite sides of the negative extremes use opposite endpoint signs and simultaneously attain their upper bounds. All limiting beta ratios are exact; no optimized numeric height trial is involved. If H=0, finite-height strict inequalities still give positive E−A. If H<0, sufficiently far finite heights yield strictly positive regular orbit score, on an open set, not a positive full-height integrated sign.

Examples with unequal finite gaps p=exp(a/2),q=exp(b/2): at (11/10,9/8), H=−115909702955569/5246135009280000; at (6/5,5/4), H=17329/5760000. Both have negative extreme scores and the tests prove opposite pointwise behavior; the second also proves strictly negative conditional FULL-height regular integral. The optional standard-library scalar checker uses exact rational cosh/sinh evaluations for these examples.

## One negative: exact obstruction and a coupled safe bound

When U_1,U_2>0 and U_3<0, independent extrema would require the negative mark's opposite endpoint product b_1 b_2→−1, and both positive opposite products b_2 b_3→+1 and b_1 b_3→+1. This is impossible because their product is (b_1 b_2 b_3)^2≥0. Thus the same independent-extrema inequality is not a sharp criterion in this chamber.

A useful coupled sufficient replacement follows by splitting sign of b_1 b_2, while staying in the same exact physical owner. Set n=−U_3,
 L_d=sqrt(cosh d−1), H_d=sqrt(sinh d),
 Z=U_1 L_b+U_2 L_(a+b).
Divide K by sqrt(2)J_k(0) in the following comparisons.
 * If b_1 b_2≥0, the negative mark is at most sqrt(cosh a), so the true E−A score divided by its common positive factor is at least Z−n sqrt(cosh a).
 * If b_1 b_2≤0, at least one of b_2 b_3,b_1 b_3 is nonpositive. For its positive marker, G≥sinh d follows immediately from G²=(b_j−b_l)²+2(cosh d−1)(1−b_j b_l)+(cosh d−1)². Its kernel is at least H_d instead of L_d. Thus a valid lower is
 Z + min[U_1(H_b−L_b), U_2(H_(a+b)−L_(a+b))] − n sqrt(cosh a+1).
If both lower tests are positive, the original regular score is strictly negative at ALL heights and after full conditional height integration. They need not be sharp. At the exact example p=11/10,q=7/5, both tests are strictly positive (respective lower margins 1/10,3/100), while both the independent-extrema test and the preceding linked-kernel gap threshold fail. The checker directs all square roots using integer floors, without numerical quadrature.

The distinction is exact: simultaneous physical endpoint saturation holds in the both-negative chamber; in the one-negative chamber the edge-sign products obstruct it, and exploiting their compatibility can further improve sufficient geometry. No global sign, broad search, numerical endpoint or publication is asserted.
