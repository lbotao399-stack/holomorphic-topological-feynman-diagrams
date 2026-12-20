# Final pendant-diamond all-source formula

Keep the orientation and conventions of [the low/low leading calculation](FIVE_VERTEX_STRATA.md#final-terminal-stratum-pendant-on-the-lowlow-diamond): (x,A),(A,y),(x,B),(B,y),(A,B),(y,0), with terminals x and 0 and integrated fibres A,B,y in that order in each direction. Before doing the joint Gaussian, put X=u−v_y, Z=\bar z−\bar w_y, and let a,b be the y-relative real coordinates at A,B and a*,b* the y-relative antiholomorphic coordinates. Put

    L_*=(Z−a*)b−(Z−b*)a+(a*−b*)X, K_*=b* a−a* b.

The exact raw angular determinant with the times moved to the front is (\bar z v_y−u\bar w_y)L_*K_*/8. To see this, the previously factored cofactor with the tail holomorphic column deleted is Z L_* K_*/4. Swapping real and anti variables gives the cofactor of the tail real column, −X L_*K_*/8: the old real columns arise from scaled new holomorphic columns and the old holomorphic columns from scaled new real columns, giving the factor −1/2 in this complementary determinant. Combining the tail entries and moving the six dt factors to the front gives the asserted form. The standalone exact determinant controls below verify this identity without expansion via the intermediate cofactors.

On the diamond set λ=(λ_A,λ_B), f=(f_1,f_2) as above, μ=B_D λ, d=f⋅λ, C=(1−f)⋅λ+λ_y, and put
    D_μ=f_1 μ_2−f_2 μ_1, E_μ=(1−f_2)μ_1−(1−f_1)μ_2.
Conditional on y and after the holomorphic tilt, a=f_1 X+ξ_A, b=f_2 X+ξ_B, a*=f_1 Z+μ_1, b*=f_2 Z+μ_2, since the centered antiholomorphic variables in this polynomial have no Wick partners. The real covariance of ξ is B_D/2. Thus the conditional expectation of L_*K_* is X²D_μE_μ+V(Z), where

    V(Z)=−det(B_D)[ S_D Z²+Z(b⋅μ−f⋅λ)−λ⋅μ ]/2,

and in the inner product b=(b_1,b_2) here denotes the two diamond conductances adjacent to y. For example a*,b* form the vector B_D(a_cond Z+λ) with a_cond=(a_1,a_2), and (Z−a*,Z−b*)=B_D(b Z−λ), which gives the displayed contraction. The scalar phase is exp(z d+w_y C).

Use a_i=ρ Δa_i, b_i=ρ Δb_i, c=ρ Δc with Δa_i=(ωs_1,(1−ω)s_2)_i and Δb_i=(ω(1−s_1),(1−ω)(1−s_2))_i. Use the earlier h-chart for the cross scale c, let L=1−h, and put the pendant scale b_6=S_D s/(1−s) (here s is independent of s_1,s_2). Then S_D=ρQ_0, τ=S_D+b_6=ρQ_0/(1−s), and y has means v_y=(1−s)u and \bar w_y=(1−s)\bar z+C/τ. Write

    Z_ρ=s\bar z−C(1−s)/(ρQ_0),
    H(ρ)=D_μE_μ [s\bar z+C(s²u²+(1−s)/(2ρQ_0))]+C V(Z_ρ),
    K_j=[ρ^(−j)] H(ρ), j=1,2,3.

Only these three grades occur. These formulas are finite algebraic operations on the four projective variables (s_1,s_2,ω,h) and s, with B_D and μ evaluated at the scaled times. They follow from
    E[(\bar z v_y−u\bar w_y) X²]
       =−u [s\bar z+C(s²u²+1/(2τ))]/τ,
    E[\bar z v_y−u\bar w_y]=−u C/τ,
after the outer y Gaussian. The full exact amplitude is the following compact five-dimensional integral:

    A = −u/8 ∫_(0,1)^5 [ω²(1−ω)² W√(hs)/(L Q_0)]
          exp{z[d+(1−s)C]}
          ∑_{j=1}^3 Γ(7/2−j) K_j/(s Q_0 R²)^(7/2−j)
            ds_1 ds_2 dω dh ds.

The invariant determinant prefactor factorizes as (det L_D)^−3/2 τ^−3/2; the pendant scale measure b_6^(1/2) db_6 with τ^−3/2 becomes s^(1/2)/(1−s) ds, and expectation contributes (1−s)/(ρQ_0), so the 1−s pole cancels. The remaining diamond scale measure and determinant are ρ^(7/2) ω²(1−ω)² W√h/L, giving the displayed radial integrals. For λ only on y, the first nonzero coefficient reduces to the independently evaluated leading result in the census note.

For convergence the phase is bounded uniformly on compact complex source sets because f_i are harmonic fractions in [0,1]. K_1 and K_2 vanish in s to orders at least 2 and 1 respectively, and K_3 is bounded in s away from angular endpoints; hence the displayed s powers cancel at zero. In the covariance terms, det(B_D)=L/[ρ²ω(1−ω)] cancels the outside L denominator, retains a factor ω(1−ω), and the strongest possible angular denominator is Q_0^(5/2). All products b⋅μ−f⋅λ are uniformly bounded; in λ⋅μ terms the possible single poles at ω=0,1 are cancelled by ω(1−ω) and occur only with Q_0^(−3/2). For D_μE_μ, the two determinants remove all inverse ω factors: D_μ=det(B_D)(a_1λ_B−a_2λ_A) and E_μ=det(B_D)(b_2λ_A−b_1λ_B). Their remaining numerator is a product of linear a,b combinations divided by ρ², hence bounded by a constant times
    ω s_1(1−s_1)+(1−ω)s_2(1−s_2)+ω(1−ω).
The first two terms are bounded by Q_0, and the third retains the needed ω(1−ω) for a Q_0^(−5/2) denominator. Use the earlier elementary ω moments: W∫Q_0^(−3/2)≤2/L_0 and W∫ω(1−ω)Q_0^(−5/2)≤4/(3L_0³), with L_0=√[s_1(1−s_1)]+√[s_2(1−s_2)]. Both are locally integrable at all two-dimensional s corners. These bounds prove uniform absolute convergence after joint Gaussian integration, and entire dependence on the sources. They do not assert absolute termwise position-space convolution prior to the heat integrations.

Run `node subject/foundations/nonlaman/check_five_vertex_strata.js` for 100 additional exact full angular determinant comparisons. Together with the census and the other linked formulas this gives a compact all-source representation for every surviving bare mixed simple five-vertex stratum, not an elementary evaluation at every source order.
