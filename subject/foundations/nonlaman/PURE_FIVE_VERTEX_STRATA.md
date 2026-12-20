# Complete pure-holomorphic five-vertex scalar position census

Take two fixed separated terminals, bare propagators, every edge time differential, the Gaussian-first convention, and (H,T)=(2,0). The underlying [five-vertex census](FIVE_VERTEX_STRATA.md#five-vertex-census-terminal-pair-coverage) has five simple topologies and 26 unordered terminal-pair orbits. The 17 local zeros in that census vanish also here, by the same exterior degree count. For the nine other orbits the formulas below and [the coupled K2,3 calculation](PURE_HOL_COUPLED_K23.md) give entire compact all-source representations with nonzero witnesses. In particular the pure bow-tie differs from the mixed one.

Canonical surviving pairs, to be translated to the exact orientations specified at each formula:

| Edges | Pairs | Formula |
| --- | --- | --- |
| 01,02,03,04,12,13 | 14,24 | Pendant diamond, then adjacent-old-terminal pendant |
| 02,03,04,12,13,14 | 01,23 | Parallel paths, then the coupled terminal choice |
| 01,02,04,12,13,23 | 14,34 | Other adjacent-old-terminal pendant, then low/low pendant |
| 01,02,03,04,14,23 | 12 | Bow-tie |
| 01,03,04,12,14,23 | 02,24 | Factorized theta, then coupled mixed-valence theta |

These are scalar fixed-position graph amplitudes, not local collision kernels or a complete evaluation of every coefficient to elementary constants. A repeated bare edge gives the same angular one-form at both copies after the two time differentials are taken and vanishes in the wedge; a self-loop has zero edge differential. No such vanishing is claimed for decorated multigraphs.

Write z for the two-component terminal displacement, \(R^2=z\cdot\bar z>0\), and \([v,w]=v_1w_2-v_2w_1\). The fibres are grouped by complex component. For chart quantities \(p_i,Q_0,W,s_i,\omega,h\), use [the coupled calculation](PURE_HOL_COUPLED_K23.md).

## One path, K_{2,3} with trivalent terminals, and factorizable theta

For the length-two path in edge order x→A→r with internal source λ, the selected two-edge coefficient is [\bar z,\bar w_A] after moving both dt factors first. The holomorphic Gaussian mean is \bar w_A=p\bar z+(t_0t_1/(t_0+t_1))λ. Put T=t_0+t_1, p=t_1/T and integrate with d t_0 d t_1=T dT dp. The exact scalar path amplitude is

    A_path(λ) = [\bar z,λ]/R² × (exp(λ·z)−1)/(λ·z),

with its entire extension at λ·z=0. The radial factor is ∫T^(−2)e^(−R²/T)dT=1/R². For m parallel paths ordered in their individual directed edge blocks, the only grouping sign is (−1)^{m(m−1)/2}. In particular the two-loop K_{2,3} with its trivalent vertices fixed has exact all-source coefficient

    −R^(−6) ∏_{j=1}^3 [\bar z,λ_j](exp(λ_j·z)−1)/(λ_j·z).

For the paw use native order (0,1),(0,2),(1,2),(2,r), with x=0, a triangle vertex fixed, r the pendant tip fixed, λ_1 the source in the length-two side of the triangle, and λ_2 the triangle attachment source. Put C=λ_2+(1-p)λ_1. The exact compact formula is

    A_paw = 1/2 ∫_0¹ dp ds exp[z·(pλ_1+s C)]
       { [\bar z,C][\bar z,λ_1]/R⁴ − s [\bar z,C][C,λ_1]/R² }.

Indeed take the held-width path self-contraction through vertex 1 first, and combine its inverse width with that of the direct edge on the same displacement. The gamma shape parameters 1 and 2 combine to 3 with beta factor 1/2; the remaining tail edge has shape 2. The path's orientation sign after grouping components is −, and the permutation from path-block to native time order is another −. After combining widths the Gaussian at the attachment vertex has shifted antiholomorphic mean s\bar z+C/σ. The two alternating determinants evaluate to [\bar z,C]/σ and (1−s)[\bar z,λ_1]−[C,λ_1]/σ. The Γ(2) and Γ(1) radial integrals cancel every endpoint scale weight, leaving the displayed bounded cube formula.

The theta with branch lengths 1,2,3 and fixed pair that separates it into paw and length-two path has amplitude A_paw A_path(λ_3) in the paw-first edge order. The additional fibre permutation is even. This also gives a nonzero all-source pure holomorphic theta stratum.

## Further pure-holomorphic strata

### Mixed-terminal theta

Use the mixed-terminal theta orientation (x,V),(V,r),(U,V),(U,r),(x,w),(w,U) and internal fibres U,V,w by complex component. Collapse x→w→U at held scale; use the pure-holomorphic path formula. The four remaining angular rows factor into the V pair and U pair, giving [\bar z,\bar w_V][\bar w_U,\bar w_V] in time-first order (the two minus signs from that mixed-sector determinant are now paired). With λ_w=αν, λ_V=βν, λ_U=0, z·ν=0, write D=[\bar z,ν]. At degree αβ², the two determinants yield β² D² B_22 (p_1 B_22−p_2 B_12)=β²D² B_22 a_1 det(B), respectively. The path's factor yields αD(1−p_1). Thus the exact first degree-three witness is

    [αβ²] A = D³/R⁶ ∫_(0,1)^4 W² h ω²(1−ω)²
                [h+(1−h)/(2ω(1−ω))] Q_0^(−3) ds_1 ds_2 dω dh.

All scales are positive, the integral is strictly positive and finite; for finiteness use the same ω endpoint bounds as in the coupled K2,3 compact formula with W² and retain the factor ω or 1−ω in the smallest endpoint power. To see the prefactor directly, the a_1 inverse scale of the collapsed path initially lacks the factor a_1, restored by the Gaussian determinant. The a_i↔b_i reflection averages 1−p_1 to 1/2 (all edge weights are now symmetric), and the U↔V interchange averages ρB_22 to h+(1−h)/(2ω(1−ω)). The c and extra det(B) factors contribute h/ρ; the B_22 gives one more inverse ρ. The radial Γ(3)=2 cancels the first 1/2. The displayed definite integral is not evaluated to elementary constants here.

### Pendant diamond with both diamond trivalent vertices as old terminals

Use the oriented edge order and group conventions from [the mixed pendant-diamond example](FIVE_VERTEX_STRATA.md#an-additional-coupled-stratum-diamond-with-a-pendant-edge) (x fixed, y attachment, 0 ultimate root). Collapse the two side paths through vertices 2,3. Write C=λ_y+(1−r_2)λ_2+(1−r_3)λ_3, d=r_2λ_2+r_3λ_3, D_i=[\bar z,λ_i] and E_i=[C,λ_i]. The all-source compact cube formula is

    A = −1/6 ∫_0¹ dr_2 dr_3 ds e^{z·(d+s C)}[\bar z,C]
          {2D_2 D_3/R⁶ − s(D_2 E_3+D_3 E_2)/R⁴ + s² E_2 E_3/R²}.

The sign is the odd grouping permutation of the three complete fibre pairs. The three inverse scales on x−y have shapes 1,1,2, so the combined shape is 4 with beta factor 1/6. The tail has shape 2. In the tilted Gaussian, the two side path numerators are (1−s)D_i−E_i/σ and the exterior angular determinant is [\bar z,C]/σ. The radial powers are σ²,σ,1. Their Γ(3),Γ(2),Γ(1) leave respectively the relative factors 2,s,s² and remove all remaining endpoint powers. This proves convergence in the simultaneous Gaussian convention.

## Remaining simple terminal strata in the pure holomorphic sector

### Bow-tie cross-terminal is nonzero

Take one two-edge side path and the direct edge for each of the triangles x→y and y→0, with the side path interior sources λ_A,λ_B and common vertex source λ_y. Order the two path blocks first, then the direct edges x→y and y→0, with internal fibre vertices A,B,y by complex component. Set d=r_Aλ_A, C=λ_y+(1−r_A)λ_A+r_Bλ_B, D_i=[\bar z,λ_i], E_i=[C,λ_i] and D_C=[\bar z,C]. Then the exact compact cube formula is

    A = −1/4 ∫ dr_A dr_B ds exp[z·(d+s C)] D_C
        { 2D_A D_B/R⁶ + [(1−s)D_A E_B−s D_B E_A]/R⁴
          −s(1−s)E_A E_B/R² }.

Each collapsed side path contributes inverse shape 1, combining with its direct edge of shape 2 to shape 3 and beta factor 1/2. The normalized outer Gaussian has antiholomorphic mean s\bar z+C/σ, so the side angular numerators are (1−s)D_A−E_A/σ and sD_B+E_B/σ, and the remaining exterior angular factor is D_C/σ. The pure fibre pair grouping contributes one minus sign. The radial scale measure leaves powers σ²,σ,1 for the three terms; their gamma integrals give the coefficients and retain only the smooth endpoint factor s(1−s) in the last term. For λ_A=αν, λ_B=βν, λ_y=γν, z·ν=0, this specializes exactly to −[\bar z,ν]^3 αβ(γ+α/2+β/2)/(2R⁶), in contrast to all-source bow-tie vanishing in the mixed (1,1) convention.

### Adjacent old diamond terminals with a pendant

Use the orientation and ε assignment of [the two mixed pendant strata](FIVE_VERTEX_STRATA.md#two-more-pendant-diamond-strata-from-the-solved-paw): paw native order, then restored x→y, then y→0. The paw internal labels are C_vertex,B and y is attachment; use c_p=λ_B+(1−r)λ_C, h_p=rλ_C+t c_p, and use c=λ_y+λ_C+λ_B−h_p,d=h_p for ε=+1 (paw triangle terminal x), or c=λ_y+h_p,d=λ_C+λ_B−h_p for ε=−1 (paw triangle terminal y). Write D(v)=[\bar z,v], E(v)=[c,v]. In exact form

    A = ∫ dr dt ds exp[z·(d+s c)] D(c)
       × { (1/12)[ 2D(c_p)D(λ_C)/R⁶
                     −s(D(c_p)E(λ_C)+D(λ_C)E(c_p))/R⁴
                     +s² E(c_p) E(λ_C)/R²]
          −(ε t/4)[c_p,λ_C][D(c_p)/R⁴−s E(c_p)/R²] }.

Keep the radial scale underlying the pure-holomorphic paw formula: its R_L^−4 term has inverse gamma shape 2 and two angular numerators; its R_L^−2 term has shape 1 and one angular numerator. The restored x→y edge has shape 2, and grouping gives beta factors 1/6 or 1/2. The outer radial shape is 2. The paw already used component-grouped fibres; bringing the new y first-component differential past the two old second-component differentials has even sign, so the remaining time-first pair factor is the positive path determinant. The paw argument is ε(x−y), so the term with two angular numerators has no orientation factor and the one-numerator term retains ε. The same shifted anti-mean argument as for the paw proves the displayed compact formula, with no endpoint divergence. For λ_C=αν, λ_y=βν, λ_B=0 and z·ν=0, exponent and all E and [c_p,λ_C] factors specialize, and the leading term [α²β] is [\bar z,ν]^3/(12R⁶) in both orientations.

### Nonadjacent low/low diamond plus a pendant

Use (x,A),(A,y),(x,B),(B,y),(A,B),(y,0), with A,B,y grouped by complex component; source λ_y=αν, λ_A=βν, λ_B=0, and z·ν=0. Put D=[\bar z,ν]. Then

    [αβ²]A = −2 D³/R⁶ ∫ W² ω(1−ω)^3 s_2(1−s_2) h(1−h)/Q_0^4
                                              ds_1 ds_2 dω dh.

This is a strictly nonzero finite period. Use the exact angular determinant factored in the mixed appendix with v replaced by the second antiholomorphic component and \bar w by the first; all three holomorphic-column 1/2 factors are absent. Choose \bar z to lie on the first component. Conditional on y, all first-component means inside diamond are harmonic, while the orthogonal second-component shifts are μ=B_D(λ_A,λ_B)^t. The two factors L_*, K_* reduce to the product Z² D_μ E_μ in the notation of the mixed appendix, with D_μ=−a_2 β det B_D and E_μ=b_2 β det B_D. The outer determinant is D C/τ and supplies α at this coefficient. Hence the positive magnitude before scale reduction is
    D³ ∫ (a_1a_2b_1b_2 c b_6) a_2 b_2 det(L_D)^−4 b_6²/(S_D+b_6)^5
          exp[−R² S_D b_6/(S_D+b_6)] da_1 da_2 db_1 db_2 dc db_6.
(The negative sign is the negative D_μ E_μ.) The pendant change b_6=S_D s/(1−s) leaves S_D^−1 s³ds; the diamond radial Γ(3) integral supplies 2/s³. The remaining angular factors are exactly those displayed. Since (1−ω)s_2(1−s_2)≤Q_0, convergence reduces to the coupled θ Q_0^−3 estimate. The full compact formula is given below; an elementary value of the leading definite integral is not claimed.

In particular, in pure (2,0) as in mixed (1,1), all 26 unordered simple five-vertex terminal orbits now have a verified exact zero or an explicit finite nonzero leading-source witness. Their detailed amplitudes and many vanishing orders differ: mixed bow-tie vanishes but pure bow-tie does not; both coupled K_{2,3} terminal choices discussed earlier have nonzero but qualitatively different period families.

## All-source refinements for the two remaining pure-holomorphic strata

### Mixed-terminal theta

Keep the theta orientation above, C_1=λ_U+(1−r')λ_w, C_2=λ_V and d=r'λ_w, with collapsed ratio r'. Put L=1−h and use
    m_1=h(C_1+C_2)+L C_1/ω, m_2=h(C_1+C_2)+L C_2/(1−ω),
    K=ωs_1 C_2−(1−ω)s_2 C_1,
    f_0=(1−p_1)[\bar z,λ_w], f_1=−[m_1,λ_w],
    g_0=[\bar z,K], g_1=[C_1,C_2], d_2=[\bar z,m_2].
The exact compact five-cube formula is
    A=∫ dr' ds_1 ds_2 dω dh exp[z·(d+p_1C_1+p_2C_2)]
       [ω(1−ω)²W² h/s_1] d_2
       {2 f_0 g_0/(R⁶ Q_0³)+(f_0 g_1+f_1 g_0)/(R⁴ Q_0²)
                                 +f_1 g_1/(R² Q_0)}.

This follows before scale integration since [\bar w_U,\bar w_V]
has the two terms ρ^−1[\bar z,p_1m_2−p_2m_1]+ρ^−2[m_1,m_2], with p_1m_2−p_2m_1 = L K/[ω(1−ω)] and [m_1,m_2]=L [C_1,C_2]/[ω(1−ω)]. The other direct numerator is d_2/ρ and the collapsed numerator f_0+f_1/ρ. Moving inverse power from a_1 to c in the basic pure coupled measure adds c/a_1=h(1−ω)/(L s_1), giving the displayed scale and radial factors.

For absolute convergence, C_i and p_i are bounded on compact complex source sets. m_2 has at worst its simple pole at ω=1 and m_1 at ω=0. The resulting Q_0^−1 terms are bounded using Q_0≥(1−ω)A_2, A_i=s_i(1−s_i), and W²/s_1=(1−s_1)A_2. For Q_0^−2 the only worse cases after cancellation of the terms proportional to s_1 in K are bounded by C (1−ω)^2 A_2 s_2 /Q_0² or C ω(1−ω) A_2/Q_0² near s_1=0. First integrate in 0<s_1<1/2, using
    ∫ [ω s_1/2+(1−ω)A_2]^−2 ds_1
        ≤ min{C/[ω(1−ω)A_2], C/[(1−ω)^2 A_2²]}.
The ω integral is at most logarithmic in A_2 (and hence integrable in s_2). For Q_0^−3 the s_1 factor in K again yields the earlier coupled estimate. Its other term has bound C ω(1−ω)^2 A_2 s_2 h /Q_0³. If |s_1−s_2|≥1/4, use hω(1−ω)≤16Q_0 and the same Q_0^−2 estimate, now with only one retained (1−ω); the above minimum still gives at worst a logarithm. If s_1≥1/4, there is no extra 1/s_1 singularity and the coupled estimate applies. In the remaining region δ small and s_1<1/4 implies s_2<1/2 and s_2≤2A_2, so one absorbs (1−ω)A_2≤Q_0 and applies the Q_0^−2 bound. This proves compact uniform convergence and entire source dependence. Its first nonzero coefficient was evaluated as a convergent definite integral in the preceding theta section.

### Low/low diamond plus a pendant

Keep the pendant orientation and let λ=(λ_A,λ_B), f=(f_1,f_2) be the diamond harmonic fractions for endpoints x=1,y=0, d=f·λ and C=(1−f)·λ+λ_y. Define
    K_a=ωs_1 λ_B−(1−ω)s_2 λ_A,
    K_b=(1−ω)(1−s_2)λ_A−ω(1−s_1)λ_B, Δ_λ=[λ_A,λ_B],
    P_i=[\bar z,K_i], Q_i=Δ_λ−(1−s)[C,K_i]/Q_0, i=a,b.
Here s=b_tail/(S_D+b_tail) is independent of s_1,s_2. The exact five-cube formula is
    A=∫ ds ds_1 ds_2 dω dh exp[z·(d+(1−s)C)] [\bar z,C]
         × [ω(1−ω)W²h(1−h)/Q_0]
         {2 P_a P_b/(Q_0³ R⁶) + (P_a Q_b+Q_a P_b)/(Q_0² R⁴)
                              +Q_a Q_b/(Q_0 R²)}.

Indeed, with Z the y-relative antiholomorphic terminal difference, the determinant factored in [the mixed pendant formula](MIXED_PENDANT_ALL_SOURCES.md) gives pure scalar numerator [\bar z,\bar w_y] L_*K_*. At the conditional antiholomorphic means the two factors are −([Z,E_μ]+[μ_A,μ_B]) and −([Z,D_μ]+[μ_A,μ_B]), with μ=B_D λ, D_μ=f_1 μ_B−f_2 μ_A and E_μ=(1−f_2)μ_A−(1−f_1)μ_B. The two source combinations are D_μ=L K_a/[ρ ω(1−ω)], E_μ=L K_b/[ρ ω(1−ω)], while [μ_A,μ_B]=L Δ_λ/[ρ² ω(1−ω)], L=1−h. After the outer Gaussian Z=s\bar z−(1−s)C/(ρQ_0) and [\bar z,\bar w_y]=(1−s)[\bar z,C]/(ρQ_0). The pendant measure b_tail db_tail times its Gaussian determinant factor τ^−2 is s/(1−s)ds; thus all explicit s and 1−s scale singularities cancel on radial integration. The three remaining Γ factors are Γ(3), Γ(2), Γ(1), respectively, yielding the displayed formula.

For convergence the phase and linear source factors are locally bounded. In the strongest denominator Q_0^−4, the product |K_a K_b| is bounded by a constant times ωA_1+(1−ω)A_2+ω(1−ω)(s_1−s_2)², because same-branch terms supply A_i=s_i(1−s_i) and cross-branch terms are bounded by A_1+A_2+(s_1−s_2)². The first two contributions absorb one Q_0, and in the third absorb hω(1−ω)(s_1−s_2)²≤Q_0 using the outside h. Terms with just one K_i have denominator at worst Q_0³ and retain ω(1−ω), while terms with no K_i have at worst Q_0². All reduce to the same finite coupled integrals. This proves entire source dependence and is consistent with the strict leading witness above. Neither this formula nor the theta one has all remaining projective integrals evaluated in elementary constants.


## Replay

Run `node subject/foundations/nonlaman/check_pure_five_vertex_strata.js` for 400 exact angular determinant orientation checks: 100 each for a path, coupled K2,3, mixed-valence theta, and low/low pendant. The analytic estimates establish convergence independent of these finite controls.
