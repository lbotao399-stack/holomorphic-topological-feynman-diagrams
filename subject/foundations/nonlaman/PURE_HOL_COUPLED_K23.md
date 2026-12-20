# Non-Laman deficit-one position amplitudes in type (H,T)=(2,0)

This extends the two-loop mixed-sector example in [COUPLED_K23.md](COUPLED_K23.md) to the pure-holomorphic scalar sector. In this note only the stated graph, degree and terminal configuration are evaluated.

Notation: z and \bar z are the two-component terminal separation and its conjugate, R²=z·\bar z>0, and [v,w]=v_1 w_2−v_2 w_1. The closed propagator at a selected dt edge gives the time-first angular factor t^(−3) exp(−|z_e|²/t)(\bar z_e^2 d\bar z_e^1−\bar z_e^1 d\bar z_e^2). Use the originally stated normalized complex Gaussian measure and order all internal differentials of component one first, then all of component two. Angles and their signs below are for the specified edge orders.

## A general source threshold

There are m=|V|−2 integrated vertices and N=2m edges in the scalar deficit-one sector. Align \bar z along the first component. Once all N dt factors are selected the coefficient is a determinant on 2m internal differential columns. A Gaussian only has mixed holomorphic–antiholomorphic covariance, and the angular factors involve only antiholomorphic variables, so substituting the shifted antiholomorphic means is exact. At zero sources those means are voltage multiples of the fixed \bar z. Consequently each of the m component-one columns of the angular determinant requires a source in the orthogonal second component. All terms with total source degree less than m are zero before integration. For five-vertex two-loop graphs m=3. Parallel-edge, self-loop, adjacent-fixed-terminal and internal-leaf degree eliminations from the (1,1) case apply verbatim.

## One path, K_{2,3} with trivalent terminals

For the length-two path in edge order x→A→r with internal source λ, the selected two-edge coefficient is [\bar z,\bar w_A] after moving both dt factors first. The holomorphic Gaussian mean is \bar w_A=p\bar z+(t_0t_1/(t_0+t_1))λ. Put T=t_0+t_1, p=t_1/T and integrate with d t_0 d t_1=T dT dp. The exact scalar path amplitude is

    A_path(λ) = [\bar z,λ]/R² × (exp(λ·z)−1)/(λ·z),

with its entire extension at λ·z=0. The radial factor is ∫T^(−2)e^(−R²/T)dT=1/R². For m parallel paths ordered in their individual directed edge blocks, the only grouping sign is (−1)^{m(m−1)/2}. In particular the two-loop K_{2,3} with its trivalent vertices fixed has exact all-source coefficient

    −R^(−6) ∏_{j=1}^3 [\bar z,λ_j](exp(λ_j·z)−1)/(λ_j·z).

## Coupled K_{2,3}, degree-two terminals

Use order (x,U),(U,r),(x,V),(V,r),(U,w),(w,V), fibre vertices U,V,w component-grouped. Collapse the path via the internal degree-two vertex w at held width. For U,V use the coupled matrix and scale chart of [the mixed calculation](COUPLED_K23_ALL_SOURCES.md). In particular p_1=s_1−h(1−ω)(s_1−s_2), p_2=s_2+hω(s_1−s_2), Q_0=ωs_1(1−s_1)+(1−ω)s_2(1−s_2)+hω(1−ω)(s_1−s_2)^2, and W=√[s_1(1−s_1)s_2(1−s_2)]. Let C_1=λ_U+r λ_w, C_2=λ_V+(1−r)λ_w with path ratio r∈(0,1). Write m_i=ρ(BC)_i (each m_i is a two-vector), d_i=[\bar z,m_i], and d_w=[\bar z,λ_w]. With no Wick contractions on the antiholomorphic numerator, the amplitude is exactly

    A = −∫_(0,1)^5 dr ds_1 ds_2 dω dh
         ω²(1−ω)² W² e^{z·(p_1 C_1+p_2 C_2)} d_1d_2
       × { 2(p_1−p_2)d_w/(R⁶ Q_0³)+ [m_1−m_2,λ_w]/(R⁴ Q_0²) }.

The w path numerator is [\bar w_U−\bar w_V,λ_w] at the shifted means. The sign is − for grouping the fibres of the two outer angular path blocks and the w path. Four direct inverse scales have shape 2, and the collapsed inverse width shape 1. Including det(L)^−2 and the scale Jacobian leaves ρ⁴ ω²(1−ω)² W²; the two outer alternating numerators contribute ρ^−2, and the source part of the w path gives one more ρ^−1. Radial integration gives Γ(3)=2 and Γ(2)=1, respectively.

Uniform absolute convergence after this Gaussian step: p_i are bounded, each m_i has at most one pole at its own angular endpoint (ω=0 for i=1, ω=1 for i=2), and the outer ω²(1−ω)² compensates those poles, with one extra endpoint factor in the Q_0^−3 term. To bound that term near ω=0, put A_i=s_i(1−s_i), use Q_0≥ω A_1+(1−ω)A_2, and bound ∫_0^(1/2) ω Q_0^−3 by C/(A_1² A_2) for A_1≥A_2, and C/A_2³ otherwise. Multiplication by W²=A_1 A_2 makes the combined s integrals finite in both regions. The ω=1 case is symmetric. For Q_0^−2, use ∫ [ω A_1+(1−ω)A_2]^−2 dω=1/(A_1A_2). Thus the displayed formula is entire in all sources at fixed R>0. Its cubic terms all vanish by swapping both s_i→1−s_i: all coefficients except p_1−p_2 are fixed at this degree, so the sole possible cubic term is odd.

For an explicit strictly nonzero quartic, fix ν with z·ν=0, put λ_w=αν, λ_U=βν+γ\bar z and λ_V=−βν−γ\bar z. With D=[\bar z,ν], the exact coefficient is

    [αβ²γ]A = D³/R⁴ ∫_(0,1)^4 ds_1 ds_2 dω dh W²
       [ (1−h)^3/Q_0²
         +2(1−h)^4 ω(1−ω)(s_1−s_2)²/Q_0³ ].

Both terms are nonnegative and the first is strictly positive. The first arises from the longitudinal source shift in the collapsed path, the second from the exponent, and their signs agree after the path-orientation factor. Integrating the second term by parts in h rewrites the coefficient as D³/R⁴(1−3U), where U=∫ W²(1−h)^3 Q_0^−2. This reduction follows since ∂_h Q_0=ω(1−ω)(s_1−s_2)² and ∫_0¹[ω A_1+(1−ω) A_2]^−2 dω=1/(A_1A_2). Monotone expansion about h=1 or the same uniform bounds justify the integrations.

## Closed ζ(3) value of the coupled quartic

The U integral in the previous section is exactly 46/105−(6/35)ζ(3). Thus under the same source specialization and orientation,

    [αβ²γ] A = [\bar z,ν]^3/R⁴ × (18ζ(3)−11)/35.

Derivation. Write p=ωs_1+(1−ω)s_2, L=1−h; then Q_0=p(1−p)−Lω(1−ω)(s_1−s_2)². By symmetry restrict s_2<p<s_1 and multiply by 2. Put s_1=p+(1−p)a, s_2=p−p b. The integrable domain becomes the four-unit cube and ω(1−ω)(s_1−s_2)²=p(1−p)ab. If m=(1−p)a+pb, the exact numerator identity is
    [p+(1−p)a][1−p+pb] = m+p(1−p)(1−a)(1−b).
Changing variables with dω=dp/(s_1−s_2) and ds_1 ds_2=p(1−p)da db therefore splits U=U_1+U_2:
    U_1=2∫ da db dL L³(1−a)(1−b)/(1−L ab)²,
    U_2=2∫ da db dL dp L³(1−a)²(1−b)² p(1−p)/[(1−L ab)² m].
Both are positive, so sum and integral interchanges below use monotone convergence initially. U_1 becomes 2∑_{k≥0}1/[(k+4)(k+1)(k+2)²]=65/36−ζ(2) by partial fractions.

In U_2 restrict b≤a by a↔b,p↔1−p symmetry, then set a=s,b=st. Define J_n=∫_0¹ dt dp t^n p(1−p)/(1−p+pt). Expand (1−st)² as a finite polynomial and expand (1−L s²t)^−2; the former has three terms, so rearrangement is valid by separate convergence. The s beta integrals give U_2=∑_{n≥0} C_n J_n with
    C_n=Σ_(j=0..min(2,n)) 8(−1)^j binom(2,j)(n−j+1)/
         [(n−j+4)(2n−j+1)(2n−j+2)(2n−j+3)].
One has C_0=1/3, J_0=1/4, and for n≥1, integrating first p gives (1−t²+2t ln t)/[2(1−t)³], then two integrations by parts give
    J_n=n/2+3/4+1/(2n)−[n(n+1)/2] T_n,  T_n=Σ_(m≥n) 1/m².
At n=1 the boundary term compensates the missing t^(n−2) term; the same formula holds. Therefore put D_n=n(n+1)C_n/2 and write
    U_2=1/12 +Σ_(n≥1) D_n[(1/2)(1/n+1/(n+1))−T_(n+1)].
The residues of D_n at the following shifted denominators are exact (the rational formula is valid including n=1):
    a          4        3      2      3/2       1/2       −1/2
    c_a       24/35   −6/5    2/5   −3/20     29/70      −3/20
    D_n=Σ_a c_a/(n+a).

For checking the sums, define g(a)=Σ_(n≥1)(1/n−1/(n+a)); g(j)=H_j for nonnegative integer j, g(−1/2)=−2ln 2, and g(a+1)−g(a)=1/(1+a). The rational term R=Σ D_n(1/n+1/(n+1))/2 is −1/12 by ∑[(n+a)(n+b)]^−1=[g(b)−g(a)]/(b−a). To reduce the T terms to integer and half-integer base shifts use
    Δ(a)=Σ_(n≥1) [1/(n+a+1)−1/(n+a)] T_(n+1)
         =−(ζ(2)−1)/(1+a)+Σ_(m≥2)1/[m²(m+a)].
For a=0, the last sum is ζ(3)−1; otherwise it is (ζ(2)−1)/a−[g(a)−1+(1+a)^−1]/a². With the residues above the total contribution of all these shifts is
    1723/1260−(43/35)ζ(2)−(4/35)ζ(3)+(32/35)ln 2.
The base terms combine to (4/35)S with
    S=Σ_(n≥1)(1/(n−1/2)−1/n) T_(n+1)
     =2Σ_(m≥1)(H_(2m−2)−H_(m−1))/m²
     =(5/2)ζ(3)+2ζ(2)−8ln 2.
The last step uses the classical Euler evaluations Σ H_m/m²=2ζ(3) and Σ (−1)^(m−1)H_m/m²=5ζ(3)/8 (see [Evaluating Infinite Series Involving Harmonic Numbers by Integration, Theorem 2](https://www.mdpi.com/2227-7390/12/4/589)), hence Σ H_(2m)/m²=11ζ(3)/4. Also Σ 1/[m²(2m−1)]=4ln2−ζ(2). This proves U_2=−1723/1260+ζ(2)−6ζ(3)/35. In U=U_1+U_2 both ζ(2) and ln2 cancel, giving the stated ζ(3) coefficient.

## Reproduction

Run `node subject/foundations/nonlaman/check_purehol_nonlaman.js`. It integrates a separately reduced two-dimensional representation of U_2 using the exact p and L primitives and checks agreement against the closed value, rather than summing the same rational Euler series. The partial fractions and the exact Euler identities above establish the result; the independent numerical control does not.

At z=(1,0), ν=(0,1), R=1 the oriented normalized coefficient is (18ζ(3)−11)/35 itself. Apéry's theorem makes it irrational. This example is a nonlocal position kernel; it proves no new irrationality theorem for zeta values and no priority claim.
