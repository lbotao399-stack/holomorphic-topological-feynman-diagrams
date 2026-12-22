# The right-angle and co-ray comparable escape resonances

Keep one labelled finite point x fixed. Let y,z escape with Poincare radii 1-c_y epsilon and 1-c_z epsilon, each c_i fixed and positive, and with exactly fixed separation of their origin rays. Use the original common-rotation angle, actual centered product W_i=(P0 P3)^(5/4) P5, exact mark factors B_i=sqrt(cosh t_i) f_k(D_i), and regular A-E sign conventions of TWO_VERTEX_ESCAPE_CIRCLE_SIGN.md. Here D_i is the genuine distance opposite mark i and f_k(D)=exp(D/2) J_k(exp(-2D)). The common positive true phase exp[-(k+1)L_true], folded normalization, and physical constants are omitted in the unphased mean below; these do not affect its sign. All assertions are at one fixed finite mode k.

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

Together with the adjacent generic and antipodal results, this covers every fixed angular separation for comparable escape scales, a fixed finite third point, and a fixed finite mode. The estimates are not uniform for angle varying with the escape scale.
