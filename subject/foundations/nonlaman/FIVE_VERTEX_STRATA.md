# Five-vertex two-loop mixed scalar position amplitudes

In the simple connected deficit-one family with two fixed terminal vertices there are 26 unordered terminal orbits. Seventeen vanish by exterior degree and the bow-tie also vanishes. For the other eight, the first nonzero source order is given exactly and compact all-source formulas are supplied here or in the linked notes. In particular see [the formerly missing low/low pendant formula](MIXED_PENDANT_ALL_SOURCES.md). This does not classify higher-loop graphs or evaluate every surviving Taylor coefficient to named constants.

The coupled and parallel K₂,₃ results are in [COUPLED_K23.md](COUPLED_K23.md), [COUPLED_K23_ALL_SOURCES.md](COUPLED_K23_ALL_SOURCES.md), and [EQUATOR.md](EQUATOR.md). Normalizations, Gaussian-first convention and heat orientation agree with [NONLAMAN.md](NONLAMAN.md).

## Five-vertex census, terminal-pair coverage

Among simple connected graphs at |V|=5, |E|=6 (two loops, deficit one), there are five unlabeled topologies and 26 orbits of *unordered* distinguished terminal pairs. Seventeen vanish directly, before scale integration. If terminals are adjacent, their common edge has no integrated-coordinate differentials. Every term containing its dt still has one exterior differential, so a position scalar is impossible. If any degree-one vertex is internal, both fibre differentials for it must come from its unique incident edge, leaving that edge without its dt. Neither rule requires a source restriction or convergence assertion.

Canonical edge lists from lexicographic edge-bitmask minimization under S_5, with the still-eligible terminal pairs (zero-based vertices):

| edges | pair orbits | after local exclusions |
| --- | ---: | --- |
| 01,02,03,04,12,13 | 7 | 14, 24 |
| 02,03,04,12,13,14 | 3 | 01, 23 |
| 01,02,04,12,13,23 | 7 | 14, 34 |
| 01,02,03,04,14,23 | 3 | 12 |
| 01,03,04,12,14,23 | 6 | 02, 24 |

The second row is K_{2,3}: 01 is the parallel-path result and 23 the coupled result. Fourth-row 12 is the bow-tie cross-terminal vanishing. Fifth-row 02 is equivalent to the fixed-terminal-factorized theta. The coupled and pendant cases are supplied below and in the linked exact calculations. The count is for simple graphs. A repeated bare edge contributes, after its time selection, the same angular one-form as its parallel copy up to scalar time factors, so their wedge vanishes. A self-loop vanishes because its edge displacement and differential are zero. This argument does not extend to arbitrary decorated edges. The count does not include arbitrary endpoint assignments to the oriented data, finite cutoff observables not scalar, or higher numbers of vertices.

## An additional coupled stratum: diamond with a pendant edge

Take a diamond with its two trivalent vertices x=(z,u) and y=(w,v). It consists of two length-two paths x→2→y and x→3→y, and the edge x→y. Add the edge y→0, with both x and the pendant tip 0 fixed. This is first-row terminal pair 14 in the five-vertex table; in the oriented presentation label x=1,y=0,r=4, and use edge order (1,2),(2,0),(1,3),(3,0),(1,0),(0,4). Use increasing holomorphic fibre order 0,2,3 followed by the corresponding real fibre order. Set λ_y=λ_0, define d=r_2λ_2+r_3λ_3 and c=λ_y+(1−r_2)λ_2+(1−r_3)λ_3. Then exactly

    A = [π^(3/2) λ_2 λ_3 u/(24R³)] ∫_(0,1)^3 dr_2 dr_3 ds
          exp[z(d+s c)] [\bar z+c(u²+s |z|²)],
    [λ_2λ_3] A = π^(3/2)u\bar z/(24R³).

At fixed positive times integrate the vertices 2 and 3 one by one, using the held-scale path coefficient rather than moving a conditionally convergent position integral. The path time factors have T_2^(−3/2) and T_3^(−3/2) and each gives −λ_i(u−v)/2 times its phase. The two remaining raw edge time factors have t^(−5/2), with paired position coefficient (u\bar w−v\bar z)/2. The sign from selecting the direct-edge time factors is minus (the first raw edge's residual 1-form crosses the second time); the block-to-holomorphic-first fibre permutation contributes another minus (three transpositions). The cyclic permutation putting y first among the three fibre vertex pairs has even sign. Therefore the raw scalar coefficient is positive λ_2λ_3 (u−v)² (u\bar w−v\bar z)/8.

Invert all four retained overall scales. The three inverse scales on x−y have exponents 1/2, 1/2, 3/2 in the gamma-measure convention, and group by their sum to exponent 5/2 with factor Γ(1/2)²Γ(3/2)/Γ(5/2)=2π/3. The inverse scale on y has exponent 3/2. Set grouped scales to σs and σ(1−s). After shifting y by sx the normalized centered Gaussian with holomorphic tilt c integrates the position polynomial to

    e^{z(d+s c)} σ^(−3/2) exp[−σs(1−s)R²]
      × {u\bar z(1−s)/σ + u c [(1−s)²u²+1/(2σ)]/σ}.

With scale measure σ³ s^(3/2)(1−s)^(1/2)dσds, the Γ(3/2) term removes the scale factors leaving \bar z+(1−s)u²c, and the Γ(1/2) term gives sR²c after using Γ(1/2)=2Γ(3/2). This is the compact all-source formula and proves convergence at fixed R>0. It has connected interior even after both terminals are removed.

Independent coefficient check: at λ_2λ_3 the absolute position integral converges after the two path eliminations and has shape

    (√π/32) ∫_R³ (u\bar w−v\bar z)(u−v)² / (|x−y|⁵ |y|³) d³y.

Use the Feynman parameter with powers 5/2 and 3/2 and total 4. When y=Y+s x and M²=s(1−s)R² the surviving isotropic term is 2(1−s)u\bar z ∫ V²/(|Y|²+M²)^4 d³Y, equal to 2(1−s)u\bar z π²/(24M³). The denominator-combining factor is 16/π, and the powers of s at the endpoints then cancel. The result is again π^(3/2)u\bar z/(24R³). This example accounts for the nonadjacent trivalent-terminal pendant configuration.

## Paw and theta input, including the bow-tie cancellation

## The paw at all source orders

Use the edge order of paw_t1p in nl_ht_graphs.py, with external vertex 0 at x=(z,u), root at zero, and internal labels 1 and 2. Write y=(w,v) for vertex 2 and λ_1,λ_2 for the sources at vertices 1,2. Put R²=z\bar z+u²>0 and c=λ_2+(1−r)λ_1. The exact Schwinger-ordered position amplitude is

    A_paw = πλ_1/(16R²) ∫_0^1 dr ∫_0^1 ds (1−s)^(−1/2)
            exp[z(rλ_1+s c)] [\bar z+2(1−s)u² c].

The substitution s=1−q² makes the integration square compact with polynomial density and exponent and constant measure 2 dr dq. In particular this formula is entire in each source at fixed R>0. It does not assert that integrating every position-space coefficient before the Gaussian heat parameters is absolutely convergent.

Derivation: first integrate vertex 1 with its two times held fixed as in the parallel-path calculation. For the path from x to y change to T,r with 0<r<1, so its time density is −λ_1(u−v)T^(−3/2)/2, times exp(−|x−y|²/T+λ_1(rz+(1−r)w)). The remaining two edges are from x to y and y to the root. Selecting their dt factors gives t_left^(−5/2) t_right^(−5/2) and remaining 2-form coefficient (u\bar w−v\bar z)/2. The net relative sign is minus: when choosing the time-first coefficients of the two direct edges, their middle 1-form crosses the second direct-edge time; the fibre orientation crosses one real and one holomorphic variable; the reordered time basis (01,12,02,23) differs from the native (01,02,12,23) by a transposition. These are three minus signs.

Invert the path scale and the two edge times; the two positive inverse scales on x−y have powers 1/2−1 and 3/2−1, so combine them using B(1/2,3/2)=π/2 into a single scale with power 2−1. The scale on y has power 3/2−1. This combination is a change of variables prior to the y Gaussian integration; neither of the individual position integrals has to be interchanged. Set the two scales to σs and σ(1−s). Shift y by sx, keeping the Gaussian and holomorphic source term. For the centered variables (W,V), the Gaussian only retains the pairings (u\bar W−V\bar z)((1−s)u−V), with normalized complex covariance E(\bar W exp(cW))=c/σ and real covariance E(V²)=1/(2σ). The normalized Gaussian contributes σ^(−3/2); the scale measure contributes σ^(5/2); the two pairings have a common σ^(−1), leaving a plain radial integral 1/[s(1−s)R²]. Its product with the source weights s(1−s)^(1/2) gives the displayed measure, including both exact constants and the relative coefficient 2. Expanding reproduces every published paw coefficient at degrees 1, 2, and 3.

## A two-connected two-loop theta

Use edge order (0,1),(0,2),(1,2),(2,4),(0,3),(3,4), with 0 fixed at x and 4 at zero. This is the theta with branch lengths 1,2,3. It separates at these fixed terminals into paw_t1p and one length-two path. The signs are positive for this factorization: the path's integrated holomorphic fibre coordinate crosses exactly the two old real fibre coordinates, and the two position scalar residual time blocks are even. Therefore

    A_θ(λ_1,λ_2,λ_3) = A_paw(λ_1,λ_2) A_path(λ_3),
    [λ_1λ_3] A_θ = −π^(3/2)u\bar z/(16 R³).

This is a nonzero two-connected topology and an all-source expression, not an evaluation at every choice of fixed endpoints. It still permits fixed-terminal factorization.

## Bow-tie through its first two possible source degrees

For the two triangles meeting at one integrated vertex, and the distinct fixed vertices lying one in each triangle, first integrate the unique non-shared interior vertex of each triangle. Each gives one length-two path factor, so terms have at least degree two in sources, with one factor of each of the two path sources. At degree two the remaining kernel, up to a common constant/sign irrelevant to vanishing, is

    (u\bar w−v\bar z)v(u−v) / (|x−y|⁴ |y|⁴).

It is odd under y→x−y. Degree three multiplies it by an arbitrary linear combination of z,w, so only the w insertion needs checking. With standard 1/(A²B²)=6∫_0¹ s(1−s)[sA+(1−s)B]^(−4) ds and y=Y+s x, it reduces to a multiple of ∫_0¹ (3s−4s²)/√(s(1−s)) ds = 0. In detail use ∫r² g(|Y|²)=(2/3)∫|Y|²g and ∫r²V²g=(2/15)∫|Y|⁴g for r=|Y_h|. With M²=s(1−s)R², the radial fourth moment at denominator power four is 5M² times the radial second moment; the latter is proportional to M^(−3). After simplification the projective integrand is 2∂_s[s√(s(1−s))] and the endpoints vanish. Both position integrals are absolutely convergent: at infinity the worst integrand magnitude is O(|y|^(−4)); at either finite endpoint it is O(dist^(−2)). No all-order bow-tie claim is made.

## Paw coefficient replay extension

Append this exact check to `verify_nonlaman.mjs`; it shares `assert` and `fact` from the standalone replay above, and independently evaluates polynomial moments on the square after $s=1-q^2$. It reproduces the old finite-order records against the closed all-source formula.

See `check_five_vertex_strata.js` for this control.

Additional line: `Bounded paw formula: 450 exact checks against published degrees 1–3.`

## Bow-tie all-source extension (Gaussian-first)

The previous finite-order vanishing extends to the Schwinger-ordered amplitude, without assigning an unregularized value to separately divergent high-degree position moments. The fixed-path Gaussian formula and inverse-scale grouping used for the paw apply independently to both sides. Each grouped inverse scale has exponent 2−1 (a path exponent 1/2−1 and a direct-edge exponent 3/2−1). At fixed path ratios the holomorphic source exponent is e^{c w+d z}, where c,d are linear combinations of the three vertex sources. Set the grouped inverse scales to σs and σ(1−s) and write (w,v)=(W,V)+s(z,u). The numerator is (u\bar W−V\bar z)[s(1−s)u²+(1−2s)uV−V²]. The normalized centered Gaussian integrates this, including e^{c W}, to

    −u\bar z(1−2s)/(2σ) + u c [s(1−s)u²−1/(2σ)]/σ.

The prefactor before the radial σ integral is e^{z(d+s c)} s(1−s) σ^(3/2), with exp[−σs(1−s)R²] also present. Use Γ(1/2)M^(−1) for σ^(−1/2) and Γ(3/2)M^(−3) for σ^(1/2), where M²=s(1−s)R². Since Γ(3/2)=Γ(1/2)/2, the coefficient multiplying c combines as s(1−s)(u²−R²)=−s(1−s)z\bar z. The remaining s-integrand, up to a constant independent of s, is therefore

    exp(z(d+s c)) [(1−2s)+2s(1−s)c z]/√(s(1−s))
    = 2 ∂_s [√(s(1−s)) exp(z(d+s c))].

Both boundary values vanish. The two displayed s terms are integrable and the separate Gaussian-radial contributions after the Gaussian step are integrable at both endpoints, even at finite complex formal source values. This proves exact all-source vanishing for these fixed terminals in the Gaussian-first position convention. It also makes clear why the earlier checks only needed the constant and linear terms of this derivative.


## Mixed terminals of theta: first nonzero term

Orient (x,V),(V,r),(U,V),(U,r),(x,w),(w,U), with x=(z,u) and r=0 fixed, U,V,w integrated in that order in holomorphic and real fibre lists. This is census fifth-row pair 24. The amplitude is divisible by λ_w since the scalar held-time x–w–U path coefficient is proportional to λ_w. For R>0,

    [λ_w] A = −π^(3/2) u\bar z²/(64R⁵).

Collapse x→w→U at held scale. Write x_i=(w_i,v_i) for U,V, A_2=u\bar w_2−\bar z v_2 and A_12=v_1\bar w_2−v_2\bar w_1. The held ratio integral at this source order is 1 and path coefficient is −λ_w(u−v_1)/2. In the four direct angular rows the first two depend only on differentials at V. Their V minor is A_2/2; the other U minor is −A_12/2. Changing columns from V_h,V_r,U_h,U_r to U_h,V_h,U_r,V_r supplies a minus, leaving +A_2 A_12/4. Moving the four times to the front has six transpositions; holomorphic w crosses two old real coordinates. Therefore the scalar before Gaussian integration is −λ_w (u−v_1)A_2 A_12/8.

Use the L,B,p,S of the coupled K2,3 note with inverse scale a_1 from the collapsed path, a_2,b_1,b_2,c from the direct edges. The initial scale weight is a_1^(−1/2)(a_2 b_1 b_2 c)^(1/2). With centered coordinates (W_i,V_i), A_12=p_1 A_2−p_2 A_1+V_1\bar W_2−V_2\bar W_1. The terms with lone antiholomorphic factors or odd real Gaussian moments vanish. The expectation of (u−v_1)A_2 A_12 is
    u\bar z²(1−p_1)(p_1 B_22−p_2 B_12)/2 = u\bar z²(1−p_1)a_1 det(B)/2.
After including a_1, reflection a_i↔b_i fixes the positive measure and maps p_1→1−p_1, so 1−p_1 is replaced by 1/2. The coefficient is −u\bar z² I/32, where
    I=∫(a_1a_2b_1b_2 c)^(1/2)(det L)^(−5/2)e^(−SR²) da_1da_2db_1db_2dc.

The earlier projective substitution gives I=Γ(5/2)R^(−5)∫ W√h ω(1−ω) Q_0^(−5/2). Integrate ω by differentiating the elementary M_0 in its quadratic coefficient, and use h=y² and the angle half-sum a and half-difference b. The a integration is
    ∫_b^(π−b) (sin² a−sin² b)/sin³(a) da
      =(2−sin² b)log cot(b/2)−cos b.
Hence I=(8/3)Γ(5/2)R^(−5) times the double integral
    ∫_0¹ dxdy y² [(2−x²)arctanh√(1−x²)−√(1−x²)]/[1−(1−y²)x²]².
The bracket is nonnegative by the preceding a integral. Its x^(2k) moments are 2π binom(2k,k)/[4^k(2k+1)(2k+3)] by integration by parts. With the inverse-square geometric series and ∫ y²(1−y²)^k dy=Y_(k+1)/[2(k+1)], this gives
    Σ 2π(k+1)/[(2k+1)²(2k+3)²] = π/4.
The identity follows by telescoping odd inverse squares. Consequently I=π^(3/2)/(2R⁵) and the displayed coefficient follows. This proves convergence after the joint Gaussian step, not absolute integrability in any arbitrarily reordered position integral. The prefactor and beta-series sum are exact.

### Replay extension

The unified replay supplies the exact arithmetic helpers. Ran in V8 with output: Mixed theta: 100 exact angular determinants and 100 exact telescoping coefficients.


See `check_five_vertex_strata.js` for this control.

## Mixed theta all-source compact formula

With the preceding orientation, let r' be the source interpolation ratio in the collapsed path, C_1=λ_U+(1−r')λ_w, C_2=λ_V, and d=r'λ_w. In projective variables (s_1,s_2,ω,h) of the earlier note put
    Δa_1=ωs_1, Δa_2=(1−ω)s_2, M_2=h(C_1+C_2)+(1−h)C_2/(1−ω),
    K=Δa_1 C_2−Δa_2 C_1,
    F_1=(1−p_1)\bar z² Δa_1,
    F_0=(1−p_1)\bar z C_1−M_2 \bar z Δa_2+\bar z h K+2u²(1−p_1)M_2 K,
    F_(−1)=−M_2 C_2.
Then the full Schwinger-ordered amplitude is
    −λ_w u/16 ∫_(0,1)^5 [√h (1−ω) W/s_1] exp[z(d+p_1 C_1+p_2 C_2)]
      { Γ(5/2)F_1/[R⁵ Q_0^(5/2)] + Γ(3/2)F_0/[R³ Q_0^(3/2)]
        + Γ(1/2)F_(−1)/[R Q_0^(1/2)] } dr' ds_1 ds_2 dω dh.

Derivation: hold the inverse scales a_i,b_i,c fixed as above and set μ_i=(B C)_i. After the holomorphic source tilt, the fluctuating antiholomorphic coordinates have no Wick partners in the polynomial, so set their centered parts to zero after Gaussian integration. The three affine factors are then D=(1−p_1)u−V_1, A_2=uμ_2−\bar z V_2 and A_12=u(p_1μ_2−p_2μ_1)+(p_2\bar z+μ_2)V_1−(p_1\bar z+μ_1)V_2. Centered real covariance is B/2. Use
    p_1 μ_2−p_2 μ_1=(a_1 C_2−a_2 C_1) det B,
    μ_1 B_22−μ_2 B_12=C_1 det B, μ_2 B_11−μ_1 B_12=C_2 det B,
and the same identities for p and a. The Gaussian expectation is exactly u det(B)/2 times
    (1−p_1)\bar z(\bar z a_1+C_1)−μ_2(\bar z a_2+C_2)
      +\bar z B_12(a_1 C_2−a_2 C_1)+2u²(1−p_1)μ_2(a_1 C_2−a_2 C_1).
In the scale variable ρ the three parts of the bracket have grades +1,0,−1 and become the F_i in the display. The determinant factor combined with the scale measure is ρ^(1/2)√h(1−ω)W/s_1, giving the three gamma integrals. The wedge prefactor −λ_w/8 times the Gaussian u/2 already gives the overall −λ_w u/16.

Convergence: the p_i lie between zero and one, hence the exponential is uniformly bounded for sources in compact complex sets. F_1 is the finite positive-density leading term already evaluated, up to its fixed external prefactor. In F_0 split the only pole of M_2 into its part proportional to 1/(1−ω). In its product with Δa_2 or the −Δa_2 C_1 part of K the pole cancels; the remainder of the pole is proportional to Δa_1 and is cancelled by (1−ω)/s_1 in the measure, since Δa_1=ω s_1. The latter part is therefore bounded by a constant times W Q_0^(−3/2), already integrable. For the bounded part of F_0 bound Q_0 below by ω u_1²+(1−ω)u_2²; integrating the retained factor (1−ω) gives 2/[u_2(u_1+u_2)²]. With W/s_1 this gives a bound proportional to u_1/[s_1(u_1+u_2)²], integrable near all s-corners (the hardest corner is 1/[√s_1(s_1+s_2)]). For F_(−1), (1−ω)M_2 is bounded, and ∫Q_0^(−1/2)dω≤2/(u_1+u_2), leaving an integrable bound proportional to u_1/s_1. This proves uniform absolute convergence after the joint Gaussian step, so the amplitude is entire in the sources. Its first source coefficient agrees with the exact value evaluated above.

### Replay extension

The unified replay runs this check after the rational helpers and the coupled Wick extension (which supplies neg and scale). It verifies the grouped tilted expectation by computing the singleton/pair partition expectation on the original three centered affine factors.


See `check_five_vertex_strata.js` for this control.

## Two more pendant-diamond strata from the solved paw

Let x=(z,u) and 0 be the fixed terminals, y=(w,v) the attachment vertex, and C,B the other two interior vertices. Suppose that x and y were adjacent in the diamond. Removing this edge leaves the paw, with C the triangle's remaining bivalent vertex, B the triangle's vertex incident to the pendant, and one of x,y the paw triangle terminal, the other its paw pendant tip. Order edges as the paw in its own native order (triangle terminal→C, triangle terminal→B, C→B, B→paw tip), then the removed edge and finally y→0. The holomorphic internal list for the full graph is y,B,C followed by the real list y,B,C. Either orientation of the removed edge gives the same closed two-form; use x→y.

Let ε=+1 if the paw triangle terminal is x and ε=−1 if it is y. Put r,t,s∈(0,1), define c_p=λ_B+(1−r)λ_C and h_p=rλ_C+t c_p. For ε=+1 set c=λ_y+λ_C+λ_B−h_p and d=h_p. For ε=−1 set c=λ_y+h_p and d=λ_C+λ_B−h_p. The all-source amplitude is

    A = −π^(3/2) λ_C u/(96R³) ∫_0¹ dr dt ds (1−t)^(−1/2)
          exp[z(d+s c)] { \bar z[ε c+2(1−t)c_p]
                       +2(1−t)c_p c(1−s)u²
                       +2s R² c[−ε c+(1−t)c_p] }.

The replacing variable t=1−q² makes this a compact cube integral of an entire source-dependent polynomial times an exponential. These are first-row pair 24 (ε=−1) and third-row pair 14 (ε=+1) in the census. The first nonzero homogeneous terms are, respectively,

    ε=−1: +π^(3/2)u\bar z λ_C(λ_y+λ_C/2)/(48R³),
    ε=+1: −π^(3/2)u\bar z λ_C(λ_y+λ_B+λ_C/2)/(48R³).

Proof: Use the paw's Gaussian-first derivation with its overall inverse scale retained. Its scalar integrand is represented by that same positive inverse scale with gamma-shape parameter one, and the numerator
    ε(\bar z−\bar w)+2(1−t)c_p(u−v)².
The paw's suppressed time scale is explicitly retained until regrouping; the representation is not obtained by interchanging an unregularized position integration. Including the translated paw sources and the y source gives phase e^{z d+w c} in both cases. Both remaining direct edges must contribute dt. The raw area numerator is A_*=u\bar w−v\bar z with factor 1/2 and one minus from placing their two time factors first. Bringing y's holomorphic coordinate past the two prior real paw coordinates gives a positive sign, and permuting both holomorphic and real triples into y,B,C gives positive total sign. Thus the orientation is overall minus.

The inverse scales on x−y have exponents 1 (paw) and 3/2 (direct), so group by their sum with beta factor 2/3; the scale on y has exponent 3/2. They become σs, σ(1−s). At fixed scales do the normalized y Gaussian, centered with y=sx+Y. The raw expectation of A_* times [\bar z−\bar w] is u c[(1−s)\bar z−c/σ]/σ; the expectation of A_* times (u−v)² is u{c[(1−s)²u²+1/(2σ)]+(1−s)\bar z}/σ. The base Gaussian gives σ^(−3/2)exp[−σs(1−s)R²], and the scale measure supplies σ³ s^(3/2)(1−s)^(1/2). Its radial gamma integrals (Γ(3/2), Γ(1/2)) give the three terms in the compact bracket and the overall numerical prefactor. The lowest coefficient is read by averaging the remaining linear bracket over r,t,s: ⟨r⟩=1/2 and ⟨t⟩=2/3 for normalized measure (1−t)^(−1/2)dt. This gives exactly the two leading polynomials displayed above. The bounded representation proves convergence for all source coefficients in the joint Gaussian convention; it does not require absolute convergence of all separate position expansions before the heat integrations.

## Final terminal stratum: pendant on the low/low diamond

Orient edges (x,A),(A,y),(x,B),(B,y),(A,B),(y,0), write x=(z,u), and take the old fixed endpoints x and 0 with the fibre order A,B,y holomorphically, then A,B,y really. The vertices x and y are the two nonadjacent degree-two diamond vertices before appending the pendant y–0. For R>0, at first order in the attachment source and zero other sources,

    [λ_y] A = +π^(3/2) u\bar z²/(32R⁵).

This is the remaining third-row pair 34 in the simple 5v/6e census. It is computed directly by joint Gaussian heat integration. It is not inferred by transferring an independently regularized excision/Stokes answer.

At held inverse times let L_D be the grounded diamond Laplacian on A,B with both diamond terminals fixed, B_D=L_D^−1, S_D>0 its effective conductance between x,y, and let b_6 be the pendant conductance. Write f,g for the harmonic voltages at A,B on the diamond alone if x=1,y=0. In the full network let p be the harmonic voltage from x=1 to the root 0, and q the full inverse reduced Laplacian applied to a unit source at y. Then
    p_y=S_D/(S_D+b_6), k=1−p_y,
    q_y=1/(S_D+b_6),   q_i=q_y(1−f_i), p_i=p_y+k f_i   (i=A,B).
On all five diamond edges the voltage drops q_e and p_e are proportional with q_e=κ p_e, κ=−q_y/k; the pendant deviation q_6−κ p_6 is q_y/k=1/b_6. The mean antiholomorphic coordinates are p_i\bar z+λ_y q_i, the mean real coordinates are p_i u. Centered antiholomorphic variables can be dropped in the scalar angular determinant since no holomorphic partner remains.

Select all six time differentials. For each edge the raw 1-form after its time factor has coefficient (v_e/2)d\bar w_e−\bar w_e dv_e. Their reordering to global dt first gives (−1)^15=−. In the angular 6×6 determinant, add u/(2\bar z) of each corresponding real column to the holomorphic column to remove mean p from the latter. The remaining hol entries are the centered real edge fluctuations divided by 2, minus (uλ_y/2\bar z) q_e. Another first-order column operation removes κ p_e from the latter. Thus the only nonzero source substitution into the hol columns lies in the pendant row, on hol column y. Terms where the source only changes the Gaussian scalar phase or a real column have three centered real factors and vanish by odd parity. This also makes the source-free scalar zero. These column manipulations are at z≠0; continuity of the resulting homogeneous coefficient gives the extension at z=0.

The pendant entry is −u/(2b_6\bar z) and its cofactor sign is − in row 6, column 3. Add the two other real columns to the y-real column (determinant unchanged). Taking (k\bar z)^3/4 out of the five remaining columns gives the determinant
    [ A    0    1−f       0      1−f ]
    [ A−Y  0     −f       0       0  ]
    [ 0    B     0       1−g     1−g ]
    [ 0    B−Y   0        −g      0  ]
    [ A−B  B−A  −(f−g)    f−g     0  ]
where A,B,Y now denote centered real fluctuations. Its determinant is [(1−f)B−(1−g)A][gA−fB+(f−g)Y]. Conditional on Y, write A=(1−f)Y+ξ_A and B=(1−g)Y+ξ_B with covariance B_D/2. The Y terms cancel in both factors. Since (1−f,1−g)=B_D(b_1,b_2)^t on the two diamond branches, the remaining Gaussian contraction is −det(B_D)(b_1 f+b_2 g)/2=−det(B_D) S_D/2. Together with the pendant cofactor, dt sign and determinant normalization this gives the prefactor +u\bar z²/16 times S_D det(B_D)k³/b_6 before all scalar time integrals.

The full determinant prefactor is [(det L_D)(S_D+b_6)]^(−3/2) and the effective exponential is exp[−S_Db_6 R²/(S_D+b_6)]. All edge inverse scale measures are their square roots. Integrate b_6 by s=b_6/(S_D+b_6). Explicitly S_D b_6^(5/2)(S_D+b_6)^(−9/2) db_6 = s^(5/2)ds. The remaining diamond integral is exactly I of the mixed-theta coefficient with R replaced by √s R, so it equals π^(3/2)/(2s^(5/2)R⁵). The s powers cancel, proving the coefficient and absolute convergence of this post-Gaussian Schwinger integral, without a position-space rearrangement.

### Exact replay extension

The unified replay supplies the exact arithmetic helpers. Its determinant checks use integer f,g divided by a common t; this multiplies the three real columns by t and the two displayed factors by t², leaving the extra factor t in the determinant check. Independently checks the pendant cofactor and contraction with the conditioned 2×2 Gaussian.


See `check_five_vertex_strata.js` for this control.

## Independent simple five-vertex orbit census

Standalone Node/V8 code; checks connectivity, 120 permutations, graph canonical representatives, terminal pair automorphism orbits and the 17 elementary vanishing cases. Ran in V8 with the displayed summary.

See `check_five_vertex_strata.js` for this control.

## Combined replay

Run `node subject/foundations/nonlaman/check_five_vertex_strata.js`.
