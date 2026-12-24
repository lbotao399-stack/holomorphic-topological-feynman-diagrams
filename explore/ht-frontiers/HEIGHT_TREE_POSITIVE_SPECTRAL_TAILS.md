# General positive large-spectral tail of the one-height tree

Use the signed cut normalization of [the exact terminal parity rule](HEIGHT_TREE_TERMINAL_PARITY_AND_TOP_FORMS.md) (keep all radial gamma factors). The Q-density near zero is ρ(q)=A q^(N/2−1)+O(q^(N/2)) with
A=Σ_{i=x,y} ∏_{j≠i} Γ(α_j)L_ij^−α_j / Γ(N/2)>0.
Indeed, on each vertex chart t_j=r ξ_j/L_ij, Q=r+O(r²) uniformly on the closed angular simplex. The other-share Dirichlet shapes sum to N/2 at a direct vertex and N/2+1 at the others. The angular inverse and Dirichlet integral prove this asymptotic. No density away from the corners is assumed below.

## Odd N=2k+1≥5

For Wick index j=0,…,k, put n=k−j. The spectral term is (1+σ)^n ψ_j^(n)(σq) where ψ_j(t)=t^−1/2 P_j(t)/(1+t)^(k+1/2); this follows because its pre-derivative q-power is exactly q^−n. At infinity ψ_j has an integer Laurent expansion whose polynomial part has degree at most n−1. Thus ψ_j^(n)=O(t^−n−1). Near zero this derivative is O(t^(n−3/2)) when n≥1, otherwise O(t^−1/2). For j≥1, on a fixed q≥δ the term is O(σ^−1); inside q<δ, the t=σq scaling gives σ^−j−1/2 times an integrated bound growing at most T^(j−1/2) up to T=σδ, also yielding O(σ^−1).

For j=0 the polynomial is −t^(2k−1). Its ψ is −t^(k−2)(1+1/t)^−(k+1/2). Subtract from its negative the degree-(k−2) Taylor polynomial at x=1/t (after multiplication by t^(k−2)); call the remainder φ. Its kth derivative equals −ψ₀^(k), and φ^(a)=O(t^−1−a) at infinity for a≤k; at zero, φ is a polynomial plus O(t^(2k−3/2)). The corner rescaling and domination give
lim √σ C_N(σ)=−A∫₀∞ t^(k−1/2) φ^(k)dt
= (−1)^(k+1) A Γ(k+1/2)/Γ(1/2) ∫₀∞ t^−1/2 φ(t)dt.
All k boundary terms vanish with the stated endpoint powers (at zero the least positive exponent is 1/2). Taylor's integral remainder has sign (−1)^(k−1), and
|φ(t)|= [(k+1/2)_(k−1)/(k−2)!] t^−1 ∫₀¹ (1−u)^(k−2)(1+u/t)^−(2k−1/2)du.
The t and u integrals give B(1/2,2k−1) and B(1/2,k−1). Thus the sign is positive, and cancelling gamma factors and using duplication gives **A·4^(k−1)(k−1)!**. This includes N7=32A.

## Even N=2k≥4

Write n=k−j, m=2n−1, r=n+1/2. In the h→v=hq integral each monomial v^l in P_j has l=m or m−1. Then v=e z²/(1−z²), e=ℓq, gives a coefficient proportional to e^(l−n) times an integral in z of P(u)/[1−(1−e)u]^k, u=z², P=u^l(1−u)^(j+m−l). For s=−e>0, extraction of the atanh master coefficient and its discontinuity determines a one-variable kernel D_j(s), with the prefactor (1+σ)^(n−1) outside. At t=s→∞, the coefficient of d^a (a≤k−1), d=1−(1+t)u, is O(t^−l): evaluating the ath polynomial derivative at u=1/(1+t), divided by (1+t)^a, proves this even when a>l. Hence D_j(t)=O(t^−n−1/2) after the outside e^(l−n) and the master factor (1+t)^−1/2. At t→0 the same coefficient is bounded and l−n≥−1, giving D_j(t)=O(t^−1) at worst. For j≥1 the fixed q≥δ region is O(σ^−3/2), and the small-q region rescales to σ^−j−1 times an integrated bound growing at most T^(j−1/2), so it is O(σ^−3/2) also.

For j=0, P₀(v)=−v^(2k−2). Let ψ(v)=v^(2k−5/2)(1+v)^−k. Integrate the highest generalized Stieltjes power by parts k times; no Euclidean boundary terms survive since the products have decay v^−2 at infinity and the kth primitive transfer only tests derivatives ≤k−1 at zero, where they vanish. The upper-minus-lower density is
D(t)=−1/√π ∫₀ᵗ (t−v)^−1/2 ψ^(k)(v)dv.
The factor is Γ(1/2) from the transfer times 1/π from the negative-axis jump of the square-root kernel. D(t)=O(t^(k−2)) at zero by this Abel formula and O(t^−k−1/2) at infinity by the preceding rational-master bound. The corner scaling and dominated convergence give lim σ C_N(σ)=A∫₀∞ t^(k−1)D(t)dt (the fixed q≥δ contribution is O(σ^−3/2)).

For 2−k<Re s<1/2, Fubini and then k integrations by parts give the Mellin transform
∫₀∞ t^(s−1)D(t)dt
=−B(1/2,1/2−s)(−1)^k Γ(s+1/2) B(s+k−2,2−s) / [√π Γ(s−k+1/2)]
=(s−1)Γ(k+1/2−s)Γ(s+k−2)/Γ(k).
For the first equality, the t-integral at fixed v is v^(s−1/2)B(1/2,1/2−s); the last v-integral after transferring derivatives is B(s+k−2,2−s). Boundary terms vanish in this strip; the equality extends to Re s∈(2−k,k+1/2) by the kernel bounds. At s=k this proves the strictly positive constant **A (k−1)√π Γ(2k−2)/Γ(k)**.

## Explicit N8 cross-check

k=4, and the top transformed polynomial P(u)=(1−u)u⁶ equals (t+d)(1−d)^6/(1+t)^7 on e=−t<0. The first four coefficients are [t,1−6t,15t−6,15−20t], weighted in the atanh extraction by [5/16,3/8,1/2,1]. Their sum is (198−231t)/16. Thus the actual top density is D₈(t)=Γ(9/2)t²(231t−198)/[16(1+t)^(15/2)]. Its moment ∫t³D₈=Γ(9/2)[231 B(7,1/2)−198 B(6,3/2)]/16=60√π, which independently checks the general sign and coefficient. For N6 the general coefficient is 6√π A, equal to 16A times the separately stripped factor 3√π/8 in [the six-terminal spectral sign calculation](SIX_TERMINAL_HEIGHT_TREE_SPECTRAL_SIGNS.md).

The asymptotes apply to these actual normalized signed height cuts for all distinct-circle geometries, not to their sign at every intermediate spectral parameter, absolute-period rank or any broader graph family.
