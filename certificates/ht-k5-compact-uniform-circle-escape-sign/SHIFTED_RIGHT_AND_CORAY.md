# Exact and bounded-shifted right-angle and co-ray resonances

# The right-angle and co-ray comparable escape resonances

Keep one labelled finite point x fixed. Let y,z escape with Poincare radii 1-c_y epsilon and 1-c_z epsilon, each c_i fixed and positive, and with exactly fixed separation of their origin rays. Use the original common-rotation angle, actual centered product W_i=(P0 P3)^(5/4) P5, exact mark factors B_i=sqrt(cosh t_i) f_k(D_i), and regular A-E sign conventions of [generic and normalization notes](GENERIC_AND_NORMALIZATION.md). Here D_i is the genuine distance opposite mark i and f_k(D)=exp(D/2) J_k(exp(-2D)). The common positive true phase exp[-(k+1)L_true], folded normalization, and physical constants are omitted in the unphased mean below; these do not affect its sign. All assertions are at one fixed finite mode k.

For an aligned anchor along the small angle phi=epsilon u, set R_i(u)=sqrt(c_i^2+u^2). Its original normalized Poisson factor is asymptotic to c_i/[epsilon R_i(u)^2]. Any nonaligned anchor at that site gives its own usual O(epsilon) factor. On a fixed arc the aligned denominator is bounded below by a constant times epsilon^2+phi^2. A jointly aligned monomial with sum of escaping-site exponents S and sum of local pole exponents p has angular mass O(epsilon^(S-2p+1)) if p>1/2, with the standard logarithmic or bounded kernel modifications at p=1/2 or p<1/2. The marked D weight is treated separately. These bounds apply uniformly and do not identify the profiles of finite sites with unweighted angular averages.

## Right-angle separation

By exchanging the escaping labels it is enough to take the z ray pi/2 ahead of y. Over a complete common rotation there are two shared axial/P5 arcs: at one y aligns with P3 and z with P5, and at the other y aligns with P5 and z with P0. The other two arcs have a single axial alignment and the other escape at the opposite transverse, non-anchor direction. The two single arcs contribute O(epsilon^3) by the same exponent estimates as in the nonresonant proof; away from the four arcs every escaping site is nonaligned.

In a shared arc write A for the axial escape and B for the P5 escape. The finite-mark row has S=7 and p<=3 (axial unmarked exponent at most 2 and P5 exponent 1), so arc mass O(epsilon^2) times f_k(D_AB)=O(epsilon^-1) gives O(epsilon). The B-mark row has S=13/2 and p<=3; its arc mass O(epsilon^(3/2)) times f_k(D_Ax)=O(epsilon^-1/2) gives O(epsilon). In either row any smaller p is subleading. The A-mark row has p<=5/2 because its own axial hot exponent is at most 3/2. Its arc mass after f_k(D_Bx) is O(epsilon^2). All other monomials are subleading. These f bounds follow from J_k(exp(-2D))<=J_k(0) and the true triangle inequality through the origin.

At the positive axial alignment the finite site's Fermi data are a=s_x,t_x. On the rescaled arc B satisfies s_B->0 and cosh t_B~1/(c_B epsilon). Its actual centered profile times its square-root tilt factor obeys

    W_B sqrt(cosh t_B)
         ~ c_B^3 epsilon/[4^(5/4) (c_B^2+u^2)].

Indeed P0 and P3 at this site are each asymptotic to c_B epsilon/2, while P5 is c_B/[epsilon(c_B^2+u^2)]. The escaping positive axial tilt at A gives

    W_A exp(3s_A/2) exp(R_A^rad/2)
         ~ sqrt(2) c_A^3/[4 epsilon (c_A^2+u^2)^2],

where R_A^rad=log[(1+r_A)/(1-r_A)] is the true distance to the origin. Its original aligned product is P0^(1/2) P3^2 P5. For the two leading marks the true distance opposite each is evaluated at the actual alignment: if j=x or B, cosh D_Aj=cosh t_j cosh(R_A^rad-s_j). In particular s_B=0 exactly at that alignment and both true f_k weights have their own asymptotic exp(R_A^rad/2) sqrt(cosh t_j) exp(-s_j/2) J_k(0). This gives the same two-mark axial bracket as in the one-escape proof with b=0, not a comparison with a separately normalized beta.

Consequently the pointwise limit on the scaled arc is

    F(epsilon u) ->
      [sqrt(2) c_A^3 c_B^3 W_x sqrt(cosh t_x) J_k(0)
           /(4 * 4^(5/4))]
      * [(2 exp(-a)-2 exp(-2a)-2)/4]
      / [(c_A^2+u^2)^2 (c_B^2+u^2)].

It is strictly negative. The p=3 majorants make this rescaled integrand dominated by C/(1+u^2)^3 on the whole expanding arc; the omitted arc terms vanish in absolute integral after dividing the mean by epsilon. At the negative shared peak exchange P0,P3, using its own finite W_x,t_x and reversing a. Its coefficient has the same strict sign. Hence epsilon^(-1) times the normalized unphased circle mean has a strictly negative finite limit. The two P5-enhanced mixed peaks do not contribute opposing leading signs.

## Co-ray separation

Both y and z point along the same origin ray. Both original axial alignments are now shared, and their P5 alignment is shared too. The true side between the escapes is |R_y^rad-R_z^rad|, bounded with limit |log(c_z/c_y)|. In a shared axial arc the finite mark has S=7 and p_sum<=3, because its A terms have sum of the two escape axial tilts at most 1 in magnitude and in E that sum is zero. Its bounded f_k therefore gives O(epsilon^2). For either escaping mark, S=13/2 and p_sum<=3; the weighted arc is O(epsilon) since its opposite true leg to the finite vertex gives f=O(epsilon^-1/2). Only p_sum=3 survives at this order. In the shared P5 arc p_sum=2, making the finite-mark mass O(epsilon^4), the escaping-mark mass O(epsilon^3). Away from these arcs both escape profiles are nonaligned and subleading.

At a positive axial peak the exact shape variables give

    exp(s_j) ~ 2/[epsilon R_j(u)],
    cosh t_j ~ R_j(u)/c_j,
    W_j ~ c_j^(7/2) epsilon/[2 * 4^(5/4) R_j(u)^(5/2)], j=y,z.

Write a=s_x at the alignment. For mark y the leading actual A-E score is

    (1/4) exp(3(s_z-a)/2) (R_z/R_y - 2),

because the leading A exponent is s_y+s_z/2-3a/2 and the leading E exponent is 3(s_z-a)/2. For mark z exchange y,z. The original marked f_k(D_zx) at the y mark obeys

    f_k(D_zx) ~ sqrt(2/(c_z epsilon)) sqrt(cosh t_x) exp(-a/2) J_k(0),

using true leg cosh D_zx=cosh t_x cosh(R_z^rad-a) at alignment. Multiply its own sqrt(cosh t_y) and analogously for the other mark. Their actual marked co-leading sum makes the exact bracket

    2/(sqrt(R_y R_z)) [1 - R_y/R_z - R_z/R_y] < 0.

Keeping both actual original W_y W_z profiles, the scaled pointwise limit is equivalently

    F(epsilon u) ->
      W_x sqrt(cosh t_x) J_k(0) exp(-2a) (c_y c_z)^3
      * [1 - R_y/R_z - R_z/R_y] / [64 (R_y R_z)^3].

It is strictly negative rather than an unresolved difference of two separately bounded leading terms. The p_sum=3 rescaled monomial majorants give an integrable C/(1+u^2)^3 upper in absolute value, and all other contributions were subleading. At the other axial peak reverse a at its own finite orientation and exchange P0,P3; the same sign and domination hold. Thus epsilon^(-1) times the original unphased circular mean has a strictly negative finite limit for this co-ray family too. Equal rates c_y=c_z are interpreted by the continuous true beta at the coincident escape side; the asymptotic bracket remains strictly negative.

These results use exact resonance, fixed comparable rates, fixed finite marked mode, and one fixed finite third point. They are not uniform in a nearby angular separation scaling with epsilon, and do not prove a global signed circular-order or Haar-integral statement.

---

# Uniform near-right-angle and near-co-ray signed circle limits

Use the original common circle, centered profiles W=(P0P3)^(5/4)P5, and mark factors B_i=sqrt(cosh t_i) f_k(D_i) of [right-angle and co-ray resonances](SHIFTED_RIGHT_AND_CORAY.md). Fix one finite labelled point x, a finite integer k, and two fixed comparable constants c_y,c_z>0 for the escaping radii r_i=1-c_i epsilon. We describe the unphased normalized circular mean in regular A-E sign; the original positive common phase and physical normalization are reinstated without changing its sign. All limits below are uniform for |kappa|<=K with any fixed finite K.

Throughout, near a shared or shifted pole the original Poisson denominators yield, in an angle u scaled by epsilon, factors comparable below to epsilon^2[c_i^2+(u+shift)^2], with |shift|<=K. Nonaligned Poisson factors at that site are O(epsilon). Each original monomial still has S equal to its total escaping-site exponents and p_sum equal to its aligned exponents. Its common arc profile power is O(epsilon^(S-2 p_sum+1)) for these shared arcs, by the same shifted denominator estimate as in the near-antipodal case. Since all hot exponents are positive and the two shifts stay bounded, normalized leading p_sum=3 monomials have integrable rescaled majorant C/(1+u^2)^3. The true B weights are evaluated separately and retain the same marked dependence throughout a circle.

## Near-right-angle detuning

Set the relative ray angle to pi/2+kappa epsilon, with y at angle zero. In the first shifted double arc use phi=epsilon u, so y=A is at its own P3 alignment when u=0 and z=B is at P5 when u=-kappa. In the second use phi=pi/2-kappa epsilon+epsilon u, so z=A is centered at P0 and y=B at P5 with shift -kappa. The other two axial alignments remain single arcs (the other vertex is near the non-anchor transverse direction), disjoint from the two double arcs.

In each double arc the original finite-mark row has S=7, p_sum<=3, and f_k(D_AB)=O(epsilon^-1). Its total mass is O(epsilon). The P5-mark row has S=13/2, p_sum<=3, f_k(D_Ax)=O(epsilon^-1/2), giving O(epsilon). Both require p_sum=3 to survive at this order. The axial-mark row has p_sum<=5/2 and f_k(D_Bx)=O(epsilon^-1/2), giving O(epsilon^2). The true f bounds follow from the triangle inequality and J_k(m)<=J_k(0). The two single axial arcs are O(epsilon^3) by the pole-free other profile estimates, uniformly because that escape stays away from all anchors there. Between arcs the old pole-free powers apply.

At the actual axial alignment of A, the other B has s_B=O(epsilon) uniformly and cosh t_B~1/(c_B epsilon). The true geometrical cosine is cosh D_AB=cosh t_B cosh(R_A^rad-s_B), with R_A^rad=log[(1+r_A)/(1-r_A)]. Hence the original side f_k(D_AB) has its correct sqrt(cosh t_B) factor and the fixed positive J_k(0) limit; the difference in angle was not set to zero in the true energy or phase. The other true leg D_Ax uses the same exact formula with the fixed site's coordinates in that alignment. A bounded scaled u does not change either limiting fixed-site coordinate.

Write a,t_x,W_x for the limiting fixed site's data after exchanging P0 and P3 at a negative axial peak. In its centered arc the surviving original pieces have limits

    W_A exp(3s_A/2) exp(R_A^rad/2)
       ~ sqrt(2) c_A^3 epsilon^(-1) / [4(c_A^2+u^2)^2],
    W_B sqrt(cosh t_B)
       ~ c_B^3 epsilon / [4^(5/4)(c_B^2+(u+shift)^2)].

The old two-mark bracket is evaluated at s_B -> 0, with unchanged actual exponents and the true distance exponential ratios. Thus the signed local limit is

    F(phi) ->
      [sqrt(2) c_A^3 c_B^3 W_x sqrt(cosh t_x) J_k(0) / (4*4^(5/4))]
      * [2 exp(-a)-2 exp(-2a)-2]/4
      / [(c_A^2+u^2)^2(c_B^2+(u+shift)^2)].

The coefficient is strictly negative. These limits are uniform on each fixed bounded u interval and compact kappa interval by the rational Poisson formulas and true side limits just given. Combining the uniform integrable tails and the subleading arc powers proves uniform convergence of epsilon^(-1) times the normalized unphased mean to the sum of the two strictly negative shifted-profile integrals, each with its respective fixed-site data. Uniform strictness follows, for example, by restricting the positive kernel to u in [-1,1] and taking the lower bound 2/[(c_A^2+1)^2(c_B^2+(K+1)^2)]. The case near -pi/2 is the same by exchanging the two escape labels.

## Near-co-ray detuning

Set delta=kappa epsilon. The shared/shifted axial arcs use phi=epsilon u around P3 and phi=pi+epsilon u around P0, each centering y, with z's local denominator shifted by kappa. The shared/shifted P5 arc is away from them. Put

    R_y(u)=sqrt(c_y^2+u^2),
    R_z(u,kappa)=sqrt(c_z^2+(u+kappa)^2).

The actual opposite side at the finite mark stays bounded, not replaced by a coincident value: the true hyperbolic cosine law gives

    cosh D_yz = cosh(R_y^rad-R_z^rad)
                + sinh R_y^rad sinh R_z^rad (1-cos(kappa epsilon))
      -> cosh(log(c_z/c_y)) + kappa^2/(2 c_y c_z)

uniformly. Thus its f_k stays bounded and its axial arc is O(epsilon^2) since S=7,p_sum<=3. For either escaping mark S=13/2,p_sum<=3 and true leg f_k=O(epsilon^-1/2), so the leading axial arc is O(epsilon). Both escaping sites at the shifted P5 arc have aligned exponent one, giving O(epsilon^4) for the finite mark and O(epsilon^3) for escaping marks including the true side factors. Between arcs all profiles are nonaligned.

On the positive axial arc, for j=y,z use R_j above in

    exp(s_j) ~ 2/(epsilon R_j),  cosh t_j~R_j/c_j,
    W_j ~ c_j^(7/2) epsilon/[2*4^(5/4) R_j^(5/2)].

At mark y (opposite leg x,z) the true f factor is evaluated at z's own axial alignment, whose angle differs from y's by at most K epsilon. Therefore the limiting fixed-site data a=s_x,t_x are the same, and

    f_k(D_zx) ~ sqrt(2/(c_z epsilon)) sqrt(cosh t_x) exp(-a/2) J_k(0)
    
uniformly, with the analogous weight for the other mark. Their leading A-E axial brackets are (1/4)exp(3(s_z-a)/2)(R_z/R_y-2) and its exchanged counterpart. Summing them with the original restoring factors and positive common W's gives

    F(phi) ->
       W_x sqrt(cosh t_x) J_k(0) exp(-2a) (c_y c_z)^3
       * [1 - R_y/R_z - R_z/R_y] / [64 (R_y R_z)^3].

This is strictly negative for every u,kappa since R_y/R_z+R_z/R_y>=2. The same limit form holds at the other axial arc after reversing a in its own profile. Each rescaled p_sum=3 term obeys the uniform integrable majorant already given; subleading terms vanish after dividing the normalized mean by epsilon. Uniform convergence and strict separation from zero follow from the exact bracket and the bounded shifted denominators on [-1,1]. Exact overlap kappa=0 includes equal radial constants by positive beta continuity at the coincident opposite edge.

These limit statements also give eventual strict negativity after the original positive true phase is restored. They do not give a threshold uniform over arbitrary kappa, rates, fixed-site positions, or a growing mode, and do not imply a full Haar, graph, or global signed comparison. No runs or public action were made.
