# Two comparable vertex escapes: disjoint generic peaks and the antipodal resonance

Fix one labelled finite Poincare point x. Let y,z escape along fixed origin rays of angular separation delta, with radii r_y=1-c_y epsilon and r_z=1-c_z epsilon, where c_y,c_z>0 are fixed and epsilon tends to zero through positive values. Fix a finite integer k>=0. We use exactly the original folded A-E expression F from ONE_VERTEX_ESCAPE_CIRCLE_SIGN.md, with the same positive symmetric profile W=(P0P3)^(5/4) P5, the exact restoring mark sqrt(cosh t_i) f_k(D_i), and the same true sides and score. The displayed mean is unphased; the actual amplitude restores the prescribed positive physical constants, including the folded sqrt(2)/3 and the true common exp[-(k+1)L_true]. These are constant on each genuine common rotation circle, hence do not change the sign.

## Nonresonant separation

Assume delta is not 0, pi/2, pi, or 3pi/2 modulo 2 pi. Then the six alignments of y or z with one of the three anchor rays have disjoint small fixed angular arcs. At each such arc the other escaping site stays away from all three anchor rays. Expand into the original Poisson monomials with actual exponents, as in the single-escape proof. If the aligned site's total exponent is S and its aligned anchor exponent is p, the arc norm of its profile is O(epsilon^(S-2p+1)) when p>1/2, and O(epsilon^S (1+|log epsilon|)) at p=1/2. This uses |1-r exp(i phi)|^2 comparable to epsilon^2+phi^2 for fixed c_y,c_z and small arcs. The non-aligned escaping site's profile is O(epsilon^S_other) at its applicable total exponent.

At an axial alignment of z the possible leading exponents, including the actual true side factor, are as follows:

    marked x (finite): z unmarked p=2 gives epsilon^(1/2);
                       y unmarked away gives epsilon^(7/2);
                       f_k(D_yz) = O(epsilon^(-1));
                       product O(epsilon^3).

    marked y (non-aligned escape): z unmarked p=2 gives epsilon^(1/2);
                                   marked y away gives epsilon^3;
                                   f_k(D_xz)=O(epsilon^(-1/2));
                                   product O(epsilon^3).

    marked z (aligned escape): p<=3/2, S=3 give at best epsilon^1;
                              y unmarked away gives epsilon^(7/2);
                              f_k(D_xy)=O(epsilon^(-1/2));
                              product O(epsilon^4).

The true-side bounds follow directly from the triangle inequality through the origin and J_k(m)<=J_k(0). Any smaller p in the first two rows is subleading, including the logarithmic endpoint. At a single P5 alignment p=1 universally. The three rows then respectively give epsilon^(5/2+7/2-1)=epsilon^5, epsilon^(5/2+3-1/2)=epsilon^5, and epsilon^(2+7/2-1/2)=epsilon^5. The same table applies with y and z exchanged. Away from all six arcs, finite mark gives epsilon^(7-1)=epsilon^6, and either escaping mark gives epsilon^(13/2-1/2)=epsilon^6. Thus only the four axial p=2 peaks matter in the scaled epsilon^-3 mean.

At the positive axial alignment of z use local angle phi=(1-r_z) u. The actual surviving z factor is
    (P0 P3)^(5/4) P5 exp(3s_z/2)
      ~ [ (1-r_z)^(-1/2) / 4 ] (1+u^2)^(-2),
just as for a single escape. The other escaping site y has limiting axial coordinate b=atanh(cos delta'), where delta' is its signed angular separation from the actual aligned ray toward P3; b is finite. Indeed its pole-free origin angle satisfies |cos delta'|<1, and its Klein horizontal coordinate tends to cos delta'. The normalized Klein height tends to c_y epsilon and cosh t_y ~ |sin delta'|/(c_y epsilon). All three of its individual P anchor factors are asymptotic to positive constants times c_y epsilon, since no anchor is aligned. Therefore
    epsilon^-3 W_y sqrt(cosh t_y) -> K_y>0.
This combines exactly the profile and the appropriate restoring mark contribution, not an independent spherical carrier.

Let a and t_x be the finite site's axial and transverse coordinates at the alignment. At phi=0 the exact true-side identity holds:
    cosh D_zj = cosh t_j cosh(R_z-s_j), j=x,y,
where R_z=log[(1+r_z)/(1-r_z)]. By common-rotation invariance these true lengths stay fixed through the angular integration, including the marked f_k weights. With s_j bounded, this gives
    f_k(D_zj) ~ exp(R_z/2) J_k(0) sqrt(cosh t_j) exp(-s_j/2)
for both j, even though cosh t_y diverges. Consequently the two leading terms have the same positive profile coefficient as the old one-escape calculation after replacing W_y sqrt(cosh t_y) by epsilon^3 K_y. Their marked sum retains the bracket
    (1/4)[ 2 exp(-a-b) - 2 exp(-2a) - 2 exp(-2b) ] < 0.
It follows from the actual two original A-E coefficients at the positive axial pole, each with its own true-side factor exp(-s_j/2). All remaining constants, including J_k(0), W_x sqrt(cosh t_x), and K_y, are strictly positive.

After dividing the angular mass by epsilon^3, the rescaled p=2 terms are bounded on their full growing arc by C/(1+u^2)^2: the non-aligned profiles obey the same uniform powers used in the table, and the true f_k are angle independent. This allows dominated convergence. Thus this peak contributes a strictly negative limit to the scaled normalized mean. At a negative axial peak use the exact P0/P3 exchange and sign-reversed axial coordinates at its alignment; the same strict bracket applies with the appropriate finite profiles. At the two peaks of y exchange y,z. All four limits are strictly negative, and no other angular arc survives. The original phased circular mean is therefore eventually strictly negative at each fixed finite k under these exact hypotheses.

## Isolated resonant separation delta=pi

Here y,z point along opposite origin rays. At either double axial alignment one escapes toward the P3 pole and the other toward P0. There is still one finite point x. The simultaneous arc bound for the two profiles now uses total S=sum of the two escaping site exponents, and p_sum their aligned pole exponents, giving O(epsilon^(S-2 p_sum+1)) when p_sum>1/2. This is valid despite different c_y,c_z because both denominators are comparable to epsilon^2+phi^2 with finite positive constants.

If x is marked, S=7. Exactly one E exponential has p_sum=4 (exponent two at each aligned pole), coefficient -1/2 in the regular A-E direction. Its f_k opposite side joins the two antipodal escapes, so D_yz=R_y+R_z and f_k~2 J_k(0)/(sqrt(c_y c_z) epsilon). The angular profile mass with p_sum=4 is O(1), making the marked term O(epsilon^-1). The other E exponential and all A terms are subleading; for A the exponent difference of its two opposite sites is only +/-2, hence their aligned pole sum is at most 7/2 and their weighted arc mass is O(1). An escaping mark has total S=13/2 and p_sum<=7/2, because the mark's largest exponent is 3/2; its true side f_k=O(epsilon^-1/2), giving another O(1) total. When one site aligns with P5 the other is away from all anchor rays, and the single-arc powers above make those contributions subleading. Neither y nor z aligns with an anchor between these arcs.

The leading simultaneous peak can be read exactly. At phi=epsilon u, each aligned escape's leading positive profile of powers (hot=2, opposite=1/2, P5=1) is
    c_i^(7/2) epsilon^(-1/2) / [4(c_i^2+u^2)^2].
Consequently epsilon^2 F(epsilon u) tends to
    - J_k(0) sqrt(cosh t_x) W_x c_y^3 c_z^3
      / [16(c_y^2+u^2)^2 (c_z^2+u^2)^2],
with the finite physical profile at this alignment. This is integrable and strictly negative on the real rescaled arc. The same denominator comparisons give an integrable dominating bound on the full expanding interval; all other terms vanish after the scaled integration. The other overlapping axial arc has an identical strict sign, with its own finite profile. Thus epsilon times the normalized unphased mean has a strictly negative finite limit, and the original fixed-mode phased mean is eventually strictly negative here too.

Comparability of radial rates, fixed finite k and finite third vertex, and the specified angular separations are all used. No statement is made for the distinct right-angle resonances, the co-ray case, arbitrary double-rate schedules, or a whole Haar/graph sign. No numerical run or ledger debit was performed.
