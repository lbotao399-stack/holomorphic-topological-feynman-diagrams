# A genuinely coupled two-loop position coefficient

This packet uses the normalization and heat conventions of [the deficit-one calculations](NONLAMAN.md). The two fixed terminals lie on the degree-two side, unlike the parallel-path benchmark in [EQUATOR.md](EQUATOR.md). The analytic evaluation is for the displayed directional coefficient and not the full multivariate amplitude.

## A coupled K_{2,3} position calculation

Take external 0 at x=(z,u) and external 4 at the origin. Internal U and V are the two degree-three vertices; w is the third degree-two vertex. Orient edges in order (0,U),(U,4),(0,V),(V,4),(U,w),(w,V), and order the internal fibre coordinates as holomorphic U,V,w, then real U,V,w. The induced interior graph is U–w–V: removing the fixed terminals does not split it. Only the internal path through w can be eliminated before the final joint integral.

Let the five positive inverse times after the first elimination be a_i from external 0 to i, b_i from i to external 4 (i=1 for U, 2 for V), and c for the eliminated path. Define

    L = [[a_1+b_1+c,−c],[−c,a_2+b_2+c]], B=L^(−1),
    p=B(a_1,a_2)^t,
    S=a_1+a_2−(a_1,a_2)p > 0.

S is the positive Schur complement for distinct terminals. Let λ_w=α, λ_U=β, λ_V=−β. Then the first mixed coefficient is the following exact integral, with all five integrations on (0,∞):

    [αβ] A = (u\bar z/16) ∫
      (a_1a_2b_1b_2)^(1/2)c^(−1/2) (det L)^(−3/2) e^(−SR²)
      [ |z|²(p_1−p_2)² B_12 + 2(B_11−B_12)(B_22−B_12) ]
      da_1 da_2 db_1 db_2 dc.

In particular the coefficient is nonzero for u z≠0 and is a positive real multiple of u\bar z in this orientation. This example is different from the exactly factored case with external terminals on the other bipartition.

Derivation: absorb the w fibre and its two edge times as in the path calculation, retaining its path overall time and source ratio. Write x_i=(w_i,v_i) for the remaining variables, D=v_1−v_2, A_i=u\bar w_i−\bar z v_i. Selecting the remaining four time factors and the two outer fibres gives a product of the two path coefficients −A_i/2 times their t^(−5/2) factors. The eliminated path contributes −αD/2 times its T^(−3/2) factor and an interpolating holomorphic phase; its ratio dependence disappears at first order in α. The fibre-order permutation from blockwise to holomorphic-first has sign − (three transpositions). Thus the combined polynomial factor is +α D A_1 A_2/8. Inverse scales give the measure in the display. The source derivative β acts by insertion w_1−w_2.

For the centered Gaussian, the real covariance is B/2 and the paired complex covariance is B. Both real and complex positional means are p_i times the respective external coordinate. Thus E(A_i)=0, E(D)=u(p_1−p_2), E(w_1−w_2)=z(p_1−p_2). The centred Wick terms give, independently of the common determinant and exponential,
    E[D A_1 A_2 (w_1−w_2)]
      = (u\bar z/2)[|z|²(p_1−p_2)² B_12
                       +2(B_11−B_12)(B_22−B_12)].
Indeed the no-crossing mean term uses E(A_1 A_2)=\bar z²B_12/2; the two cross terms pair D with one A and the holomorphic insertion with the other A. Cov(D,w_1−w_2)=0 by real/complex separation. Multiplying the normalization 1/8 proves the coefficient.

Positivity is immediate from B_12=c/det L>0, B_11−B_12=(a_2+b_2)/det L>0, and B_22−B_12=(a_1+b_1)/det L>0. For absolute convergence of the coefficient, perform the time integrals of the absolute coefficient at fixed positions after the w elimination. The resulting factor |D|/|x_1−x_2| is bounded by 1. Each outer path contributes at most C dist^(−2) near either terminal, because its numerator vanishes linearly there, and O(|x_i|^(−5)) at infinity. Multiplication by |w_1−w_2| preserves integrability on each three-dimensional fibre. Thus Fubini for this coefficient is justified including the positive Schwinger integral.

## Exact evaluation of the leading coupled period

Let η=|z|²/R². In the preceding coupled formula put τ_i=a_i+b_i, s_i=a_i/τ_i, ρ=τ_1+τ_2, ω=τ_1/ρ, and c=h τ_1τ_2/[(1−h)ρ]. Then

    det L = τ_1τ_2/(1−h), B_12=h/ρ,
    (B_11−B_12)(B_22−B_12)=(1−h)²/(τ_1τ_2),
    p_1−p_2=(1−h)(s_1−s_2),
    S=ρ [ω s_1(1−s_1)+(1−ω)s_2(1−s_2)+h ω(1−ω)(s_1−s_2)²].

For clarity, call the bracket in S the polynomial Q_0 and put δ=s_1−s_2. The scale integral ρ yields Γ(3/2)R^(−3) for the product of the two differences of B entries, and Γ(5/2)R^(−5) for the term with B_12. Including all Jacobians gives

    [αβ] A = u\bar z/(16R³) ∫ W (1−h)² [
       2Γ(3/2)/(√h Q_0^(3/2))
       + η Γ(5/2) √h ω(1−ω)δ²/Q_0^(5/2)
    ] ds_1 ds_2 dω dh,

where W=√[s_1(1−s_1)s_2(1−s_2)], and each variable lies in (0,1).

Put u_i=√[s_i(1−s_i)] for this paragraph only, and write L_0=u_1+u_2. Completing the elementary quadratic integral gives

    ∫_0^1 Q_0^(−3/2) dω = 2L_0/[u_1u_2 (L_0²+hδ²)].

For example differentiate Q_0'/√Q_0 and factor the quadratic discriminant as [hδ²+(u_1+u_2)²][hδ²+(u_1−u_2)²]; the second factor cancels. The degenerate constant-quadratic case follows by continuity. Differentiate the identity in h to perform the other ω integral, and its Γ(5/2) factor combines with 2/3 to give Γ(3/2). Substitute h=y². The result is

    [αβ] A = √π u\bar z/(8R³) ∫ ds_1 ds_2 dy
       L_0 (1−y²)² [2/(L_0²+y²δ²) + η y²δ²/(L_0²+y²δ²)²].

Now set s_i=(1+cos θ_i)/2, and use the half-sum a=(θ_1+θ_2)/2 and half-difference b=(θ_1−θ_2)/2: L_0=sin(a)cos(b), δ=−sin(a)sin(b). The Jacobian is (sin² a−sin² b)/2. Integrate over a between |b| and π−|b|, use b-reflection symmetry, and set x=sin b for b≥0. The a integral is 2 cos b−2 sin² b log cot(b/2). Equivalently,

    [αβ] A = √π u\bar z/(4R³) ∫_0^1 dx ∫_0^1 dy
       F(x) (1−y²)² [2/Q + η y² x²/Q²],
    F(x)=√(1−x²)−x² arctanh(√(1−x²)),
    Q=1−(1−y²)x².

F(x)≥0, as also follows from the preceding a integral. Expand Q^(−1) and Q^(−2); monotone convergence applies to both terms separately. Integrating the second term of F by parts, with derivative [arctanh √(1−x²)]' = −1/[x√(1−x²)], gives

    ∫_0^1 x^(2k) F(x) dx = π binom(2k,k)/[4^k (2k+2)(2k+3)].

Also ∫_0^1 (1−y²)^n dy = 4^n(n!)²/(2n+1)! and ∫_0^1 y²(1−y²)^(k+1) dy equals 1/[2(k+2)] times the n=k+2 moment. Therefore the double integral divided by π is the positive series

    ∑_{k≥0} [(4k+8)+ηk]/[(2k+1)(2k+3)²(2k+5)].

For odd m=2k+3≥3, the two denominator sums, with numerators m and 1 respectively, are 1/12 and 1/3−π²/32. The former follows from 1/[m(m²−4)]=(1/8)[1/(m−2)+1/(m+2)−2/m]; the latter uses 1/[m²(m²−4)]=(1/4)[1/(m²−4)−1/m²], with Σ_{m odd ≥3}1/(m²−4)=1/3 and Σ_{m odd ≥3}1/m²=π²/8−1. This evaluates the coupled coefficient exactly:

    [αβ] A = [π^(3/2) u\bar z/(4R³)]
              [5/6 − π²/16 + η(3π²/64 − 11/24)].

As a rigorous truncation control, uniformly for 0≤η≤1 the series tail beyond k=K≥1 is nonnegative and at most 13/(32K²), by bounding the denominator below by 16k^4 and the numerator above by 13k. Positivity of each summand also proves that no cancellation in the closed form can make the displayed source coefficient vanish when u z≠0.


## Replay

Run `node subject/foundations/nonlaman/check_coupled.js` from the repository root. The coupled controls are the exact 100-term Wick comparison and the five independent double quadratures with an exact positive-series tail bound. The remaining output reproduces complementary orientation and finite-order controls. The numerical check is not the analytic proof.
