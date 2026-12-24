# Arbitrary hub/tip pairs: no higher primitive channel, and exact two-tip-pair period

For h,p≥0 take the cross-arm configuration with direct hub edge, two distinguished 2-edge arms through x,w, 2h+1 other hub paths through a_j, and 2p+1 tip paths from x to w through b_j. Use oriented edge order [y,x,y−x,w,y−w,(a_j,y−a_j)_j,(b_j−x,w−b_j)_j] and relative block order (y,x,w,a_j,b_j). Then L=4+2h+2p, E=2L+1, and this is critical H=T=1. The centered witness is
     
    F = Π_j (z_(a_j)−z_y/2) · Π_j (z_(b_j)−(z_x+z_w)/2) · z_y (z_x−z_w).
     
As before, each arm reversal forces oddness in its centered coordinate; the real/holo/edge swap signs for the two hub and tip switches are unchanged because the counts on each side remain odd. The only remaining core quadratic sector is z_y(z_x−z_w). The exact witness coefficient is
     
    (−1)^(h+p+1) i · [2π^(17/2+4(h+p))/((2h+3)(2h+5))] · 4π S_(h,p)
     
with S_(h,p)>0 and S_(h,p) ∈ Q+Qπ² for every h,p. This is a universal period-space bound for this family with the stated normalization, not an assertion that every individual period has both coordinates nonzero. An exact finite rational residue algorithm for each coefficient follows. In particular for h=0,p=2:
     
    S_(0,2)=5π²/924,
    full eight-loop oriented period = **−2iπ^(39/2)/693**.
     
Thus the first pure tip pair gave only a rational normalized channel, while two tip pairs yield only the π² channel. No new master function is required for any number of hub/tip pairs. Claims apply to the exterior Leibniz graph sum, not arbitrary weights.

## Uniform reduction and general finite Wick coefficients

Short-arm integration gives the earlier scalar and thus extra bounded powers (u_y/|y|)^(2h) and (u_q/|q|)^(2p), q=x−w. All cutoff removal estimates carry unchanged: bounded angular powers cost no new coordinate singularity, and each extra internally differentiated short arm has its own O(R^−1) estimate. The extra pairs contribute π^(4(h+p)) magnitude after combining their primitive, arm and real conversion factors, and phase sign (−1)^(h+p), relative to the base cross-arm. The hub angular base moment is 2/[(2h+3)(2h+5)].

Use the same tilted Gaussian as the single-tip calculation, with real scalar q variance σ, mean κy, cross-covariances A_q=α/D, B_q=−β/D, c=2tαβ/D, and linear form ℓ=(u_y bar z−bar z_y u)/2. For n=2p+1 set M_k(v,σ)=E U^k for U a one-dimensional real Gaussian of mean v and variance σ. Conditional Wick/Gaussian differentiation gives
     
    E[ℓ(x)ℓ(w)u_q^n z_q]
      = c(bar z_y²/4) κ z_y M_n
        + A_q B_q[(n(n−1)/4)bar z_y² κ z_y M_(n−2)
                    − n bar z_y u_y M_(n−1)] ,
     
where the M's use mean κu_y and variance σ; the term with n−2 is omitted when n=1. This follows by the Gaussian integration by parts identity covariance times Ef plus A_q B_q E[(ℓ·∇)^2f], with f=u^n z. Expand M_k with coefficients binom(k,2j)(2j−1)!!, using (−1)!!=1.

For clarity explicit rational coefficients for the final compact master are given next. Let
     
    Q=E[u_y^(2h+2)|z_y|²]=2/[(2h+3)(2h+5)]
     
on the unit sphere, E[u^r|z|²]=2/[(r+1)(r+3)] and E[u^r|z|⁴]=8/[(r+1)(r+3)(r+5)] for even r≥0. For j=0,...,p set R_j=2h+2p+2−2j and
     
    U_j = n binom(2p,2j)(2j−1)!! (2h+1)/(R_j−1)
              · E[u^(R_j)|z|²]/Q,
    V_j = (1/2) binom(2p+1,2j)(2j−1)!! · E[u^(R_j)|z|⁴]/Q .
     
The positive U_j combines the terms of opposite sign in the displayed Wick identity: the angular ratio E[u^(R−2)|z|⁴]/E[u^R|z|²]=4/(R−1), and the adjacent binomial ratio in the negative term is (2p−2j)/(2p), leaving the factor (2h+1)/(R_j−1). At p=0 interpret the absent negative term as zero; the formula still holds. The two coefficient families are
     
    D_(0,j)=U_j · [Γ(1/2)/Γ(p+1/2)] · 2^(−j) · Γ(p−j+3/2)/Γ(3/2),
    D_(1,j)=V_j · [Γ(1/2)/Γ(p+1/2)] · 2^(−j) · Γ(p−j+5/2)/Γ(3/2).
     
All are positive and rational. The extra Laplace density for 1/|q|^(2p+1) contributes Γ(1/2)t^p/Γ(p+1/2); common inverse-time scale integration supplies the last gamma ratios. To check the powers explicitly, writing D=1+τK, z=τK/D, B=τδ²/D and common scale s₀, the U branch includes t^p σ^j κ^(2p−2j)=2^(−j) s₀^(p−j) z^j B^(p−j)(1−z)^(p−j). The V branch includes one further tD and κ², giving the same expression times s₀ B. In the compact rational variables r,s, let W=r²s²; then B=W/(1−W), z=(1−r²)s²/(1−W) and 1−z=(1−s²)/(1−W). The usual Jacobians cancel the further powers exactly, and yield the master
     
    S_(h,p) = ∫₀¹∫₀¹ [(1−r)/(1+r)] · 1/(1−r²s²)^(p+2)
         · Σ_(e=0,1) Σ_(j=0)^p D_(e,j)
            (1−r²)^j r^(2(p−j+e)) s^(2(p+e))
            (1−s²)^(p−j+2) ds dr .
     
Every term is nonnegative and the earlier integrability and cutoff bounds justify the operations. This agrees with the previously evaluated cases p=0 and p=1.

## Finite residue algorithm and proof no higher channel

Expand the denominator as Σ_(n≥0) binom(n+p+1,p+1) (rs)^(2n), and expand (1−r²)^j in its finite binomial. Then the s integral at fixed n in a term (e,j) is
     
    2^(p−j+2) (p−j+2)! /
      Π_(k=0)^(p−j+2) [2(n+p+e)+1+2k].
     
Define I_N=∫₀¹ r^(2N)(1−r)/(1+r)dr. For the binomial term indexed by ell∈[0,j], put N=n+p−j+e+ell. The shift of each denominator from 2N+1 is nonnegative, between j−ell and p+2−ell. Extending the resulting coefficient formula to all N≥0 inserts no spurious initial terms: a negative substituted n is at worst −p−1, and binom(n+p+1,p+1) then vanishes identically as a polynomial. There are thus no finite early corrections containing stray log 2 terms.

The coefficient of I_N is a rational function of x=2N+1 with only simple possible poles x=−2k, 0≤k≤p+2. It is O(N^−2): for fixed (e,j) the ell sum is a j-th finite difference in n of a single rational function whose polynomial part has degree at most j−2 by numerator/denominator counts. The finite difference kills that polynomial and is O(N^−2) (for j=0 the original size is already N^−2). Hence its partial fractions are Σ_k R_k/(x+2k) with rational residues summing to zero. Absolute convergence of each residue times I_N follows from I_N=O(N^−2). One explicit algorithm is to sum, over (e,j,ell), the residue of the above rational function after the substitution n=N−p+j−e−ell, by evaluating its remaining factors at N=−k−1/2 and dividing by the other linear denominator factors. This uses only rational arithmetic.

Let U_k(r)=[atanh(r)−Σ_(q=0)^(k−1)r^(2q+1)/(2q+1)]/r^(2k+1), with the empty sum at k=0. Summing N reduces the master to ∫ (1−r)/(1+r) Σ_k R_k U_k(r) dr, which can be written as R₀(U₀−U₁)+Σ_(k≥2)R_k(U_k−U₁). The first integral is 3/2−π²/8. Every integral of U_k−U₁ with k≥2 is rational. To see this rigorously, telescope differences U_j−U_(j−1), j≥2. The atanh coefficient after multiplying by (1−r)/(1+r) is exactly (1−r)^2 r^(−2j−1). Its antiderivative F is rational (no r^−1 term) and choose F(1)=0. Integrating by parts leaves rational terms with possible denominators r powers and (1±r). The +1 pole cancels by F(1)=0 and the (1−r) factor. At −1 the rational subtraction from U_j−U_(j−1) has residue −2/(2j−1), since the subtracted truncated-series difference is 1/(2j−1) there. The integration-by-parts term −F/(1−r²) has opposite residue because F(−1)=−4/(2j−1). Thus only Laurent powers of r remain. There is no logarithmic divergence at zero (the original combined integral is convergent and the atanh boundary has Laurent expansion with no log), so finite parts are rational. This proves the exact channel bound, with π² coefficient always precisely −R₀/8.

## Two pure tip pairs checked exactly

For h=0,p=2 the vectors D_(0,j) are [25/21,30/7,5], and D_(1,j)=[25/33,50/21,15/7]. Exact residue extraction gives
     
    (R₀,R₁,R₂,R₃,R₄)=(-10/231, 40/33, -90/77, 0, 0).
     
The U₂−U₁ integral is −1/18, so the rational terms cancel:
     
    S=(-10/231)(3/2−π²/8)+(−90/77)(−1/18)=5π²/924.
     
The exact integer/rational residue replay cross_arm_two_tip_pairs_exact_residue_check.js independently confirms the five residues and numerically checks the positive sum against 5π²/924. This is an exact eight-loop contact and explains that the pure rational result for one tip pair was accidental within the larger family. No odd zeta constants or deeper primitive functions are needed by these contact coefficients, and no statement is made about unrelated topologies or weighted diagram operators.