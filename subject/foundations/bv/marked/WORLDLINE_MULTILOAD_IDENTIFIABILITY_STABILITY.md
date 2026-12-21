# Exact four-load replay and explicit perturbation criterion

## Exact example with no numerical Gaussian normalization
Take N=4,l=0 (m=5). Use the normalized period near t=0, so its coefficient ratios are relative to its leading t² coefficient. For standard Gaussian Z, the needed moments G_k=E Z^(4+2k) are odd double factorials, and G₁/G₀=5, G₂/G₀=35, G₃/G₀=315. Consider exact measured ratios
T₁=−25/3,   T₂=1085/18,   T₃=−2575/6
and exact first branch t*=−1/10. The leading coefficient 3√6/(2π²) means product 24 by the general formula given in the previous identifiability note. This product could equivalently be supplied as a fixed geometric mean 24^(1/4).

Dividing by the Gaussian ratios gives P₁=−5/3,P₂=31/18,P₃=−515/378. The logarithm of h(z)=∫₀¹ exp(zv²)dv has initial coefficients c₁=1/3,c₂=2/45,c₃=8/2835. Thus from the branch p₁=10, consistently with −6P₁, and
p₂=90(P₂−P₁²/2)=30,
p₃=−2835(P₃−P₁P₂+P₁³/3)=100.
Newton identities give the four elementary symmetric coefficients 10,35,50,24. The monic load polynomial is X⁴−10X³+35X²−50X+24=(X−1)(X−2)(X−3)(X−4), recovering exactly the relative loads {1,2,3,4}. All moment divisions are exact integer ratios and no quadrature is used.

## Uniform gap stability for polynomial reconstruction
Let the true positive loads be pairwise distinct, in [α,A] with α>0 and pairwise gap at least δ>0. Suppose the reconstructed elementary coefficients are real and their errors are Δe_k, 1≤k≤N. Choose 0<ρ≤min(α/2,δ/3), and set
E_poly = Σ_(k=1)^N |Δe_k|(A+ρ)^(N−k).
An explicit sufficient condition is E_poly<ρ(δ−ρ)^(N−1). Indeed on the complex circle |z−a_i|=ρ, the true monic polynomial has |P(z)|≥ρ(δ−ρ)^(N−1), whereas the coefficient perturbation is bounded by E_poly. Rouché gives one perturbed root counted with multiplicity in each disjoint disk. Because coefficients are real, conjugation and uniqueness force each root to be real; α−ρ>0 makes it positive. At the reconstructed root inside disk i, |P(z_i)|=|z_i−a_i|∏_(j≠i)|z_i−a_j|≤E_poly, proving the labelled uniform displacement bound E_poly/(δ−ρ)^(N−1). This does not apply when the true minimal gap tends to zero without strengthening error control.

## Explicit propagation from measured coefficient errors
Let r=N−1 and use normalized P_j after dividing the measured relative ratios by the known G_j/G₀. Put η=2 log(5/4)/(NA), so Aη<1. On truncated polynomials through degree r, use weighted norm ||∑ f_j z^j||_η=Σ |f_j|η^j; it is submultiplicative for multiplication modulo z^(r+1). The true P(z)=∏ h(−a_i z/2) obeys ||P−1||_η≤exp(NAη/2)−1=1/4 (all coefficient absolute values are bounded by the corresponding positive exponential series). If E=Σ_(j=1)^r |ΔP_j|η^j≤1/4, the straight path between true and perturbed truncated series has nonconstant norm at most 1/2. The inverse has norm at most 2 by its geometric series, so integrating d/ds log(P+sΔP)=(P+sΔP)^(−1)ΔP yields
|Δp_k|≤2E (2/η)^k/|c_k|,   1≤k≤r.
If p₁ is instead read from the branch t* and its perturbation ṫ*, its exact error is |ṫ*−t*|/(|ṫ*||t*|), and one may insert −p₁/6 as the reconstructed P₁ before applying the bound.

The 3-adic nonvanishing proof is not an Archimedean conditioning estimate. A conservative explicit lower bound follows separately: let L_k=lcm(3,5,...,2k+1). In the log multinomial formula for c_k, k!/[∏(j!)^(m_j)∏m_j!] is an integer (counts set partitions into specified block sizes), and ∏(2j+1)^(m_j) divides L_k^k. Thus c_k belongs to (k! L_k^k)^(-1)Z, and since it is nonzero, |c_k|≥1/(k! L_k^k). The propagation estimate can use exact c_k or this conservative bound, with no assertion of good high-order conditioning.

Finally Newton coefficient errors can be bounded without solving the roots first. In the same truncated norm let S(z)=Σ_(k=1)^r (−1)^(k−1)p_k z^k/k, with ||S||_η≤N Σ_(k=1)^r (Aη)^k/k, and B=Σ |Δp_k|η^k/k. Since Σ e_k z^k=exp S modulo z^(r+1), submultiplicativity gives
Σ_(k=1)^r |Δe_k| η^k ≤ exp(||S||_η)(exp(B)−1).
Combine these bounds, plus the separate measured or fixed error in the product e_N, with the strict E_poly inequality above to certify recovery of N real positive roots and their uniform displacement. These are sufficient estimates, deliberately conservative, not claims about optimal noisy inversion or numerical arithmetic of the periods.
