# Intermediate antipodal and right-angle bridges

# An intermediate-detuning matched limit at the antipodal escape

Keep one finite labelled point x, one fixed finite integer k>=0, and two fixed positive comparable constants c_y,c_z for escaping Poincare radii r_i=1-c_i epsilon. The fixed point and mode do not change with epsilon. Let the two origin rays have separation delta=pi+eta, where eta->0 and epsilon/|eta|->0. Use the original normalized common rotation and original folded regular A-E integrand F of [shifted antipodal poles](SHIFTED_ANTIPODAL.md), with all three actual profiles, marked half-edge beta weights, and true sides. As there, remove only the common positive physical constants and the true phase from the displayed mean Z_k. This is an intermediate bridge rather than a conclusion about the full Haar integral.

Let
    C_alpha = J_k(0) W_x(alpha) sqrt(cosh t_x(alpha)) (c_y c_z)^3 / 16,
for alpha=0,pi, taking the two actual finite-point profiles at the reference y axial alignments. Then

    Z_k ~ - [(C_0+C_pi)/4] (c_y^(-3)+c_z^(-3)) epsilon^3/eta^4.

Here W_x(alpha)>0 and cosh t_x(alpha)>=1 at the fixed finite point, J_k(0)=pi Cat(k)/4^(k+1)>0, and c_y,c_z>0, so both C_alpha and the complete leading magnitude are strictly positive. In particular the coefficient is strictly negative; eta may approach zero with either sign, and no fixed power relationship between |eta| and epsilon is needed besides the stated separation of scales.

## Matched dominant monomial with actual true weight

In each fixed small arc around y's axial alignment, the z axial pole occurs at angle -eta in the local rotation coordinate phi. The two hot denominators are comparable to (c_y epsilon)^2+phi^2 and (c_z epsilon)^2+(phi+eta)^2, respectively. This follows from the exact |1-r exp(i phi)|^2 identity. The nonaligned anchors remain uniformly nonaligned inside these arcs. On any cores tending to the pole pair, the ratios of exact denominators to these quadratic models tend to one uniformly. The original true cosine law gives exp(D_yz)/exp(R_y^rad+R_z^rad)->1 as delta->pi, with no assumption delta exactly pi, so the actual f_k(D_yz)~2 J_k(0)/(sqrt(c_y c_z) epsilon).

The unique dominant monomial is the finite mark's negative E term with exponent two at each axial pole. In this monomial each escaping site has hot/cold/P5 exponents 2,1/2,1. Its hot part times the finite site's actual marked profile therefore gives the asymptotic integrand

    - C_alpha epsilon^6 /
      [((c_y epsilon)^2+phi^2)^2 ((c_z epsilon)^2+(phi+eta)^2)^2]

on the matched cores, with the exact same coefficient C_alpha as above. This includes the sign -1/2 and original f_k(D_yz), not an unsigned replacement.

Choose chi=sqrt(epsilon |eta|), so epsilon<<chi<<|eta| and the two cores |phi|<=chi and |phi+eta|<=chi are disjoint for small enough epsilon. On the first core the z denominator factor squared is asymptotic to eta^4 uniformly, while the integral of the y factor is asymptotic to pi/(2 c_y^3 epsilon^3): substitute phi=epsilon u and use chi/epsilon->infinity. The second core gives the corresponding c_z value. In the remaining part of the fixed arc, split according to the nearer pole. The farther pole is at distance at least |eta|/2, and the nearer one is at distance at least chi. The positive model denominator integral there is O(eta^-4 chi^-3), which is negligible relative to epsilon^-3 eta^-4. The exact original dominant monomial is bounded by a constant times that model on the fixed arc, by the original Poisson formulas. Thus neither the overlap between cores nor the rest of the arc is omitted. Normalize by dphi/(2 pi) to get the stated 1/4 factor, and repeat on the other axial arc with its own finite profile. More explicitly, the leading-core relative errors are bounded by O(chi/|eta| + (epsilon/|eta|)^2 + |eta| + epsilon + (epsilon/chi)^3). The first two terms control the distant model denominator; the next two control the angular Taylor error in each original Poisson denominator, the smooth finite profiles and the true side f factor; the final term truncates the integrable squared pole. For the actual true half-edge, the cosine law gives exp(D_yz)/exp(R_y^rad+R_z^rad)=1+O(eta^2+epsilon^2), and the fixed-mode beta near m=0 gives J_k(m)=J_k(0)+O(m). Thus no relative geometry error is absorbed into an unknown sign. The intervening-core remainder is also relatively O((epsilon/chi)^3).

## Subleading terms are small on the intermediate scale

For the other finite-mark monomials, the two escaping total exponents sum to S=7, and f_k=O(epsilon^-1). For escaping marks S=13/2 and the true opposite side f_k=O(epsilon^-1/2). In both cases their positive absolute prefactor is O(epsilon^6). At the axial pair, neither can have exponent two at both hot anchors: after swapping the labels if needed, their pole powers are bounded above by (2,3/2), since the finite-mark A tilt difference is at most two and a marked escaping site's own hot power is at most 3/2. Raising the powers to those bounds inside each fixed small arc supplies a valid nonnegative denominator majorant. Splitting by nearer pole and integrating the nearer factor over all real angles bounds the resulting two contributions by

    O(epsilon^6 (epsilon^-3 |eta|^-3 + epsilon^-2 |eta|^-4)).

The ratios to epsilon^3/eta^4 are O(|eta|+epsilon) and hence tend to zero. This direct estimate does not apply the bounded-kappa kernel outside its proved uniform domain.

At either P5 alignment the other escape remains uniformly away from all anchor rays as delta->pi; the same original single-arc exponents as in the exact antipodal case bound these terms by O(epsilon^5) in absolute integral. Away from all arcs the bound is O(epsilon^6). Both are negligible here as well. Combining the relative bounds with chi=sqrt(epsilon |eta|) gives a total relative O(sqrt(epsilon/|eta|)+|eta|+epsilon) for fixed finite input data. Thus the displayed signed leading term exhausts the normalized prephase circular mean in this restricted intermediate regime. Restoring its actual positive true phase preserves eventual negativity. There is no claim for another resonance, varying k, other escape-rate families, or a whole signed integral.

---

# All-path sign near antipodal and right-angle comparable escapes

Fix the two positive radial constants c_y,c_z, the finite third vertex x, and a fixed finite mode k. Write Z for the normalized prephase common-circle mean of the genuine folded regular A-E integrand in the preceding escape notes; the original common phase and physical constants are positive and can be restored without changing a sign. The statements below are uniform in a two-parameter neighborhood of their respective resonance for these fixed external data, not uniform in k, x, or the radial constants.

## Antipodal neighborhood by an exhaustive scale argument

At separation delta=pi+eta, the bounded-shift proof yields a continuous strictly negative limit for epsilon*Z when eta/epsilon stays in a compact interval. The intermediate proof supplies
    Z ~ -C epsilon^3/eta^4, C>0,
along every sequence with eta->0 and epsilon/|eta|->0. Both the finite profile constants and the true marked side beta are included in these limits.

These two results jointly imply there is tau>0 with Z<0 for every 0<epsilon<tau and |eta|<tau. Indeed, failure would give a sequence of nonnegative Z with both epsilon and eta tending to zero. Its absolute ratio |eta|/epsilon has either a bounded subsequence, in which further subsequences of the signed ratio converge and the bounded-shift uniform limit applies, or a subsequence tending to infinity, for which the intermediate leading sign applies. Either case is a contradiction. This proves a genuine rectangular neighborhood without assigning a universal numeric tau.

The same argument proves a two-sided order estimate there:
    0<C_1 <= -Z/[epsilon^3/(epsilon+|eta|)^4] <= C_2<infinity,
after possibly shrinking tau. On bounded ratios, normalized -Z approaches a continuous strictly positive function obtained from the bounded-shift limit times (1+|eta/epsilon|)^4 along each converging ratio subsequence. On diverging ratios it tends to the strictly positive intermediate limiting magnitude. If no common positive lower bound or finite upper bound existed near (0,0), a violating sequence would contradict one of these two subsequence limits.

## The intermediate right-angle bridge

Take delta=pi/2+eta, eta->0, epsilon/|eta|->0. The relevant fixed arcs each contain a nominal y or z axial pole and a nearby other-site P5 pole at distance |eta|. At the first use the actual axial-centered rotation coordinate phi about y's P3 alignment, and at the second use the actual axial-centered coordinate about z's P0 alignment. The other two single axial arcs remain away from the other escape's anchor alignments, hence cost O(epsilon^3), and the fully off-pole contribution is smaller. Absolute values of the local detuning only enter the estimates.

In each double arc, denote the axial escape A, the transverse/P5 escape B, and their radial constants c_A,c_B. Set h=|eta| and chi=sqrt(epsilon h). The two true axial/P5 poles are separated by h. Precisely two mark rows can lead: the finite mark, with total escaping exponent S=7 and hot pair exponents (2,1), and the B mark, with S=13/2 and the same hot exponents. Their true opposite f factors are respectively O(epsilon^-1) and O(epsilon^-1/2), so both have a net envelope prefactor O(epsilon^6) times the double-pole shape. The A mark and all other monomials have p_A<=3/2 and p_B=1, with the same net prefactor majorant. This follows from the original marked exponent list and the actual true-distance f estimates; there is no separately reweighted surrogate.

For the dominant powers (2,1), the axial core |phi|<=chi gives the main scale. The P5 denominator is asymptotically eta^2 uniformly there, while the integral of the axial denominator squared on its own core is asymptotic to pi/(2 c_A^3 epsilon^3). Outside the axial core, split according to the nearer pole. In the axial-nearer part the farther pole is >=h/2 and the nearer is >=chi, giving O(h^-2 chi^-3) for the positive denominator integral. In the P5-nearer part the axial distance is >=h/2, giving O(h^-4 epsilon^-1) by integrating the whole P5 pole. Compared with the main denominator scale epsilon^-3 h^-2 these are relatively O((epsilon/chi)^3+(epsilon/h)^2). The powers (3/2,1) bound all subleading double-arc terms after a harmless constant: analogous splitting gives their entire physical arc mass O(epsilon^4 h^-2+epsilon^5 h^-3), also negligible. The original denominators have the same model upper estimates on the fixed arcs because |1-r exp(i phi)|^2 is bounded below by a constant times (1-r)^2+phi^2.

For precise signed matching in the axial core, put phi=epsilon u. At the actual alignment of A, the other site B has s_B=O(eta) and cosh t_B asymptotic to 1/(c_B epsilon). The genuine true side satisfies cosh D_AB=cosh t_B cosh(R_A^rad-s_B) at this alignment, so its normalized f factor retains the true sqrt(cosh t_B) and J_k(0) as in the bounded right-angle proof. On the axial core the original factors obey
    W_B sqrt(cosh t_B) ~ c_B^3 epsilon^3/[4^(5/4) eta^2],
    W_A exp(3s_A/2) exp(R_A^rad/2)
      ~ (sqrt(2) c_A^3/4) epsilon^(-1)/(c_A^2+u^2)^2.
The first is uniform on the axial core because chi/h->0, and the other Poisson factors there are nonaligned. For the second, the exact original axial denominator is asymptotic to its model on the shrinking core. The fixed-site data and other factors converge uniformly on that core. After reversing the axial coordinate sign in the negative alignment if necessary, write a=s_x, t_x, W_x for the limiting actual fixed-site data. The two original leading marked A-E coefficients sum to the same bracket [2 exp(-a)-2 exp(-2a)-2]/4, strictly negative. Thus on the core the signed local leading term is
    (epsilon^2/eta^2) G_alpha / (c_A^2+u^2)^2,
with
    G_alpha =
      [sqrt(2) c_A^3 c_B^3 W_x sqrt(cosh t_x) J_k(0)
          /(4*4^(5/4))]
      * [2 exp(-a)-2 exp(-2a)-2]/4 < 0.
The formula asserts an asymptotic signed sum with nonzero limiting coefficient, not that each marked term has that sign. Relative geometric/profile errors on shrinking cores tend to zero as eta->0, chi/h->0, including the actual cosine-law true side and true beta asymptotics. A uniform integrable model permits extending the u integral to the line; the complementary mass estimates above supply the remaining scales. With the dphi/(2 pi) normalization each double arc therefore contributes
    (epsilon^3/eta^2) G_alpha/(4 c_A^3)
at leading order. Both signed constants are strictly negative. The two single arcs of order epsilon^3 are negligible against the factor eta^(-2). This proves a strictly negative complete leading term at order epsilon^3/eta^2 throughout the intermediate right-angle regime.

Joining this regime with the already established bounded shifted right-angle limits by the same exhaustive subsequence argument gives a rectangular fixed-parameter neighborhood of eventual strict negativity about pi/2. The unphased magnitude is bounded above and below by positive constants times
    epsilon^3/(epsilon+|eta|)^2.
Reflection exchanges the labels to give the analogous result about -pi/2. The positive true phase preserves every sign but changes the displayed magnitude scale; no claim of the same two-sided scale for the phased mean is intended.

These conclusions do not control varying comparable-rate constants as an additional uniform parameter, multiple finite vertices moving to boundary at other rates, a growing mode, other angular regimes, or the full Haar/graph integral.
