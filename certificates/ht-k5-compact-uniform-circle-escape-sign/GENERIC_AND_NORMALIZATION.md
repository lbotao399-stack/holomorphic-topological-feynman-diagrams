# Original normalization, one-escape check, and compact generic angles

# A strict negative fixed-mode circle limit at a one-vertex escape

Fix two labelled finite points x,y in the Poincare disk, and let the third point z approach one ideal boundary point along an origin ray with Poincare radius r -> 1. For each r, rotate the entire labelled triangle by a common angle about the origin and average on the full circle with the original weights. At every fixed finite integer mode k>=0, the folded regular A-E circular mean is strictly negative for r sufficiently close to one. This is a statement about this one-vertex family and its actual angular weights, not arbitrary interior shapes, multiple escapes, or the whole Haar integral.

We may choose the reference angle so that z lies on the positive axial ray at angle zero. Write epsilon=1-r, R=log[(1+r)/(1-r)]. The prephase folded integrand used below is

    F_r(phi)= product_j [(P0 P3)^(5/4) P5]_j
             * sum_i sqrt(cosh t_i) f_k(D_i) [A_i-E_i],
    f_k(D)=exp(D/2) J_k(exp(-2D)),

where D_i is the true side opposite i, and A_i=cosh X_i cosh(s_j-s_l), E_i=cosh(3(s_j-s_l)/2) with X_i=s_i-(s_j+s_l)/2. The original folded amplitude differs by common positive factors, including sqrt(2)/3 and the true phase exp[-(k+1)L_true]. The phase is constant along each common rotation and does not affect the sign. The stated formula retains the original mark: restoring (P0P3) power one at the mark instead of 5/4 multiplies by sqrt(2) sqrt(cosh t_i). Every P5 remains in the original physical weight.

## Uniformly discard the subleading angular poles

Expand the four A and two E terms at a fixed mark into positive Poisson monomials with their original signed coefficients. The centered powers at site j become d_j=1 at the mark and d_j=5/4 otherwise. As before, an axial tilt exp(ell_j s_j) gives powers (d_j-ell_j/2,d_j+ell_j/2,1) for (P0,P3,P5).

For an escaping unmarked site the total exponent is S=7/2 and every single exponent p is at most 2. The opposite true side of this mark contains the escaping site, so f_k(D_i)=O(e^(R/2))=O(epsilon^(-1/2)), by J_k(m)<=J_k(0) and the triangle inequality with the other endpoint finite. For an escaping marked site the total is S=3, the largest exponent is 3/2, and f_k uses the fixed side joining x,y and is bounded.

Take fixed small disjoint angular arcs around the three possible alignments of z with one ideal anchor. On an arc around one pole, the non-aligned Poisson factors of z are O(epsilon), while the one aligned factor is bounded by C epsilon/(epsilon^2+phi^2), in the local arc coordinate phi. This follows from |1-r exp(i phi)|^2=epsilon^2+4r sin^2(phi/2). Every fixed-site factor is uniformly bounded under rotation. Thus the angular mass of this profile monomial on the arc is O(epsilon^(S-2p+1)) for p>1/2, O(epsilon^S (1+|log epsilon|)) for p=1/2, and O(epsilon^S) for p<1/2. Away from the aligned arcs the whole product is O(epsilon^S). These estimates include the original fixed site normalization constants; signed sums are bounded by the sum of these positive majorants. After multiplying the appropriate f_k bound, the only terms not forced to zero are the escaping unmarked exponent p=2 at either axial anchor. The third anchor exponent is one, so it has no surviving peak.

## Exact rescaled axial-peak coefficient

At the positive axial peak put phi=epsilon u. For fixed u, direct disk Poisson formulas give
    P0(z) ~ epsilon/4,
    P3(z) ~ epsilon^(-1)/(1+u^2),
    P5(z) ~ epsilon/2.
The surviving escaping product from the symmetric profile and the positive axial tilt is therefore
    (P0P3)^(5/4) P5 exp(3s_z/2)
      = P0^(1/2) P3^2 P5
      ~ epsilon^(-1/2) (1+u^2)^(-2)/4.

Write a=s_x, b=s_y, t_x,t_y for the finite Fermi coordinates at the positive alignment, and W_x,W_y for their exact fixed symmetric profiles (P0P3)^(5/4)P5 at that angle. For mark x, the surviving A-E tilt coefficient, after removing exp(3s_z/2), is
    (1/4) exp(-a-b/2) - (1/2) exp(-3b/2).
It comes from the exponents -X_x+(s_z-s_y) and +(3/2)(s_z-s_y), respectively. For mark y it is the same expression with a,b exchanged. The remaining factors at the finite sites converge to W_x W_y and their own marked sqrt(cosh t_x) or sqrt(cosh t_y), exactly as in the common folded carrier.

The true side opposite x joins y to the escaping z, and is unchanged by rotation. At alignment,
    cosh D_x=cosh t_y cosh(R-b).
Hence exp(D_x/2)/exp(R/2) -> sqrt(cosh t_y) exp(-b/2), and the original J_k(exp(-2D_x)) -> J_k(0)>0 by the positive beta integral. The opposite side for mark y is analogous. In particular both marks share the positive finite factor W_x W_y sqrt(cosh t_x cosh t_y) J_k(0), with their own differing exp(-b/2) or exp(-a/2) retained. Using exp(R/2)~sqrt(2/epsilon), their sum has the exact local limit

    epsilon F_r(epsilon u) -> C_+/(1+u^2)^2,

where
    C_+ = (sqrt(2)/4) W_x W_y sqrt(cosh t_x cosh t_y) J_k(0)
          * (1/4) [2 exp(-a-b) - 2 exp(-2a) - 2 exp(-2b)] < 0.

The sign is strict since exp(-2a)+exp(-2b)>=2 exp(-a-b). The signed coefficient includes the actual distinct true side J factors and the actual finite point powers, not a uniform angular score approximation.

For uniformity on the rescaled arc, extend the rescaled integrand by zero beyond the fixed original arc. The p=2 terms are each dominated by C/(1+u^2)^2 on the entire growing domain using the same lower bound on the anchor denominator and the uniform O(epsilon^-1/2) true-side estimate. This integrable majorant gives the pointwise-limit integral. The subleading terms have already been shown to vanish in absolute integral. Because the normalized orientation measure is dphi/(2 pi) and the integral of (1+u^2)^(-2) is pi/2, the positive axial arc contributes C_+/4 to the limiting unphased mean.

Reflect axial coordinates in the opposite axial arc, exchanging P0 and P3. The identical computation there gives C_-/4 with a,b replaced by their sign-reversed coordinates at that alignment and with their own positive finite profiles; the same bracket is strictly negative. The two axial arc limits sum and all remaining angular contributions vanish. This gives a strictly negative finite limit for the unphased mean, and reinstating the common positive actual phase proves negativity for each sufficiently large r. The necessary r threshold may depend on x,y and the fixed mode; no uniform threshold in k or any simultaneous escape is inferred.

---

# Two comparable vertex escapes: disjoint generic peaks and the antipodal resonance

Fix one labelled finite Poincare point x. Let y,z escape along fixed origin rays of angular separation delta, with radii r_y=1-c_y epsilon and r_z=1-c_z epsilon, where c_y,c_z>0 are fixed and epsilon tends to zero through positive values. Fix a finite integer k>=0. We use exactly the original folded A-E expression F from [generic and normalization notes](GENERIC_AND_NORMALIZATION.md), with the same positive symmetric profile W=(P0P3)^(5/4) P5, the exact restoring mark sqrt(cosh t_i) f_k(D_i), and the same true sides and score. The displayed mean is unphased; the actual amplitude restores the prescribed positive physical constants, including the folded sqrt(2)/3 and the true common exp[-(k+1)L_true]. These are constant on each genuine common rotation circle, hence do not change the sign.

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

---

# Uniform generic angular coefficient and compact all-angle sign closure

Fix the two positive comparable radial constants c_y,c_z, one finite labelled point x in the disk, and one finite integer mode k. The escaping Poincare radii are r_i=1-c_i epsilon. The relative origin-ray separation delta is allowed to vary around the full angle circle. Use the same actual normalized common-rotation mean Z in regular A-E sign, with original centered marked profiles, genuine beta weights and sides, and with the common positive true phase and physical normalization removed for the scale statements. The original phase can be restored without changing any sign.

## Compact generic set

For d>0 fix the compact angle set of those delta whose circle distance from {0,pi/2,pi,3pi/2} is at least d (if empty, there is nothing to prove). The six possible escape-alignment centers are the three anchor angles for y and those same three angles translated by -delta for z. The difference of any two distinct anchor angles belongs to this resonance set. Hence every pair of centers belonging to different escape sites is separated by at least d, and those belonging to the same escape site are separated by at least pi/2. Choose fixed arcs of radius d/4, decreasing d to at most pi/4 if necessary. These arcs remain disjoint uniformly in delta. On any one arc the other escape has angular distance at least 3d/4 from every anchor. With r>=1/2 the nonaligned disk factor satisfies
    |1-r exp(i theta)|^2 >= 2 sin^2(3d/8)
for that site relative to each anchor, while it is also bounded above by four. Thus each original nonaligned factor is comparable to epsilon with genuinely uniform positive constants. All axial coordinates of this other site remain uniformly bounded since the directions of the two axial anchors are excluded by the same margin.

The exact exponent table and the fixed c_i estimates of [generic and normalization notes](GENERIC_AND_NORMALIZATION.md) now hold uniformly: four surviving axial pole pairs of order epsilon^3, single P5 alignments of order at most epsilon^5, and all non-aligned complementary regions of order epsilon^6. Other hot exponents on an axial arc are at most 3/2, or come from the aligned mark and thereby have strictly smaller integrated powers. These estimates derive from the true phase-independent f_k bounds by the triangle inequality, not numerical observation. The original fixed-site profile over its whole rotation is bounded above and below by strictly positive constants. All entering side asymptotics are uniform as well; at the actual axial alignment cosh D_Aj=cosh t_j cosh(R_A^rad-s_j) exactly, so the ratio yielding the true beta f_k has a uniform limit for the bounded s_j, even though t_j of the other escape diverges.

For precision, at one axial alignment let theta be the limiting origin angle of the other escape j, with anchor angles gamma_0=pi, gamma_3=0, gamma_5=pi/2 and
    d_a(theta)=2(1-cos(theta-gamma_a)).
Its actual limiting scaled profile is the positive continuous function
    V_j(theta) = lim epsilon^(-3) W_j sqrt(cosh t_j)
        = c_j^3 sqrt(|sin theta|)
                 [d_0(theta)d_3(theta)]^(-5/4) d_5(theta)^(-1).
Indeed the Klein normalizing height is asymptotic to c_j epsilon, the original three Poisson factors are each asymptotic to c_j epsilon/d_a(theta), and cosh t_j is asymptotic to |sin theta|/(c_j epsilon). All these limits are uniform by the angle separation. Its limiting axial coordinate is atanh(cos theta). At a negative axial alignment reverse the axial coordinates where used in the score, but do not replace the actual marked profile by a symmetric substitute.

Let a,b be the actual limiting signed axial coordinates (with the just-mentioned reversal) of x and j at this alignment. The strict coefficient of the two surviving marks contains the original bracket
    2 exp(-a-b)-2 exp(-2a)-2 exp(-2b) <= -2 exp(-a-b) < 0,
times only the previously established positive original profile factor, positive beta J_k(0), and positive constants. The coefficient's absolute magnitude is therefore bounded below by a strictly positive constant uniform over the current angular set: a,b are uniformly bounded, V_j is positive continuous on the compact separated angles, and the fixed-site weights stay strictly positive. Each alignment can be indexed by its escape label and anchor, so the four leading coefficients are continuous functions of delta on the compact generic set.

After scaling each dominant axial arc by its own 1-r_i, the original marked profiles converge uniformly for bounded rescaled angle and for all delta in this compact set, using the uniform true side estimates above. The rational pole tail C/(1+u^2)^2 holds with the same C on each whole expanding rescaled arc; the uniform positive monomial power estimates already control all subleading arcs. First restrict to |u|<=T, use uniform convergence there, then let T increase to remove the uniformly integrable tail. This proves uniform convergence of epsilon^(-3) Z to the sum of the four strictly negative normalized axial contributions. The sum is bounded away from zero uniformly on the compact generic set.

## Close the angle circle

The frozen all-path theorems give, for this fixed data, four ordinary rectangular neighborhoods around 0, pi/2, pi and 3pi/2 in which Z is strictly negative for every sufficiently small epsilon and every detuning in the specified angular neighborhood. The co-ray and right-angle orders there are comparable to epsilon^3/(epsilon+|eta|)^2; the antipodal order is comparable to epsilon^3/(epsilon+|eta|)^4. These are actual neighborhoods in the two original parameters, not claims about a separately chosen threshold for each path.

Choose a positive d smaller than all four angular neighborhood widths. Their union covers every angle whose distance from the resonances is less than d. The closed complement is the compact generic set proved above. Take the minimum of the four small-epsilon thresholds and the generic compact set threshold. This gives, for the fixed c_y,c_z,x,k, a single epsilon_0>0 such that the original prephase circular mean is strictly negative for every angle delta and every 0<epsilon<epsilon_0. The generic compact and neighborhood comparabilities also give a (nonuniform in external data) constant C>0 with Z <= -C epsilon^3 throughout the angle circle at sufficiently small epsilon. Restoring the actual common positive true phase preserves uniform negativity but not a common magnitude scale of this form.

No uniformity is claimed in the fixed mode, finite-site position, or the pair of radial constants; in particular the rate ratio is not permitted to approach zero or infinity as epsilon tends to zero. This theorem is an eventual circle-mean sign for comparable two-site escapes, not a global interior circular-order or full Haar-integral sign. No numerical run or public write accompanies this note.
