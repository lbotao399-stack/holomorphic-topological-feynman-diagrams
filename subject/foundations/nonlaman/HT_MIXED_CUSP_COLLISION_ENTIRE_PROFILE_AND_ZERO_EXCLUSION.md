# Collision endpoint c↓b: exact renormalized source profile, order four, and two crossover scales

Take the physical family a=1,b=2,c=1/τ>2 and the actual normalized matched source coefficient H(τ,ξ). Let ε=1−2τ, and approach ε↓0. The renormalized profile Ĥ(ε,ξ)=ε^(3/2)H(τ,ξ) extends analytically in ε in a neighborhood of 0 and remains entire in ξ. Its limit has **exact minimal scalar source order four**. This statement is about the renormalized limit of the separated-pin middle-threshold coefficient, not the monodromy of the graph defined directly with coincident pins.

## Entire limit and values at zero source

From the finite rectangular jet, U_j(ε,x)=ε V_j(r=1−x,τ) are analytic in ε uniformly for x∈[0,1]: after removing 2τ−1 the denominators only have powers of 1+2τ−3τx, which is at least 1/2 at ε=0. The common normalized arcsine weights in Ĥ are U_j √L/√(1−τ), L=1+3τ(1−x)/(1−τ). At ε=0, L=4−3x, and the exact U_j are
U_0=3x²(x−1)(105x²−240x+128)/(16(3x−4)²),
U_1=9x³(x−1)(7x−8)/(8(3x−4)),
U_2=9x⁴(x−1)/16,
U_3=0.
For ξ in any compact set, the t-polynomial integration with e^(ξxt), t∈[0,1], is uniformly bounded by an integrable multiple of the arcsine density; thus substitution under the integral proves the entire analytic limit, not merely a formal series. The square roots have an analytic determination in a uniform ε disk around 0. The original matched coefficient R0=(πτ/8)H has divergence leading R0(τ,0)~(π/16) ε^(-3/2) Ĥ(0,0). Since ε=τ(c−2)~(c−2)/2, this is also (π√2/8)(c−2)^(-3/2) Ĥ(0,0).

At the limit set Y²=x(1−x)(4−3x) and M_i=∫₀¹ x^i dx/Y. The exact integration by parts at zero phase reduces numerator L U_0 to 5x/12−1/3. In the complete elliptic integrals with **parameter** m=3/4, M_0=K(m) and M_1=[K(m)−E(m)]/m. Therefore
Ĥ(0,0)=√2/π(5M_1/12−M_0/3)=√2/(9π)[2K(3/4)−5E(3/4)]≈−0.08714305889.
It is strictly negative already because M_1/M_0<2/3 by the covariance/arcsine estimate at this endpoint. Likewise the independent finite-part constant in Î=s Ĥ(ε,−s) tends to
Ĉ(0)=√2/(16π)(−4M_0+6M_1)=√2/(4π)[K(3/4)−2E(3/4)]≈−0.02989009741,
strictly negative by the same bound. These two constants are different: the second describes the negative-source tail, not the value at zero source.

## Exact order at the limit

The master operators associated with branch roots 0,1,4/3 are well-defined and genuinely independent, together with the constant 1, by the previous analytic-continuation/Fourier argument. To test cyclicity use the old three derivative rows of I',I'',I''' after multiplying each numerator row by ε before setting τ=1/2; the remaining normalization is harmless and nonzero. The rational symbolic cyclic determinants have the removed ε^(-3) factor; their renormalized limits at s=1 and s=2 are respectively −3/256 and −3/1024. Thus Î' spans all three masters, while Î itself has the independent nonzero constant above. Exact order four at the endpoint follows. This upper and lower argument uses the actual collision-limit weights, not just continuity of differential order.

## Nonuniform large-phase scales of the renormalized profile

On the negative side s=−ξ→+∞, write Ĉ(ε)=ε^(3/2) C(τ). Uniformly for ε in a small closed neighborhood on the positive side,
Ĥ(ε,−s)−Ĉ(ε)/s =
−[4/(3√(2π))] ε s^(-3/2) − [√2/(16√π)] s^(-5/2)
+ O(ε² s^(-3/2)+ε s^(-5/2)+s^(-7/2)).
The first coefficient is the exact previous K rescaled: ε^(3/2)K(τ)=4ε/[3√π√(1+2τ)]. To get the second at ε=0 use the finite-part endpoint expansion one further order. The exact x² coefficients in (−2/3)^j U_j/x^j are (−3/2,3/2,−1/4,0), and multiplying by √L/√(1−τ)/√(1−x) contributes 2√2 to their leading coefficient. Their gamma multipliers divided by √π are (1/2,5/4,35/8) in j=0,1,2, yielding the signed number −√2/(16√π). All remainder estimates are uniform by the fixed x-domain Taylor split used before, since the renormalized weights are analytic in ε and smooth near x=0. With q=εs fixed positive, multiplying the **subtracted** remainder by ε^(-5/2) gives limit
−4 q^(-3/2)/(3√(2π)) − √2 q^(-5/2)/(16√π).
The dominant Ĉ/s term has not been omitted from the physical amplitude; this crossover concerns the corrections to it.

On the positive side let s=ξ→+∞. At ε=0 the j=2 normalized weight has a linear zero at x=1, since √2√L U_2=−(9√2/16)(1−x)+O((1−x)²). The leading two-dimensional Laplace corner x=t=1 therefore contributes −√2/(8√π) e^s s^(-1/2): use (2/3)² for j=2 and Γ(3/2)/π from x, while the t integral supplies another s^(-1). For ε small the j=3 normalized endpoint weight equals −(9√2/32)ε+O(ε²), contributing −√2/(12√π) ε e^s s^(3/2), from (2/3)³ and Γ(1/2)/π. All j<2 are lower at ε=0 because their endpoint weights vanish linearly; endpoint leakage in j≤2 at positive ε is at most O(ε e^s s^(1/2)), also lower on the competing scale. The usual corner substitution x=1−u/s, t=1−v/s bounds the remainder uniformly by moments of e^(-(u+v)/2); the complement of a fixed corner is exponentially suppressed. Consequently for q=√ε·s>0 fixed,
e^(-s) s^(1/2) Ĥ(ε,s) → −√2/(8√π) − √2 q²/(12√π).
The positive crossover s of order ε^(-1/2) differs from the negative correction crossover s of order ε^(-1). Neither is a statement about a simultaneous limit in h. In the original h variable the threshold spacing c²−b² tends to zero; the fixed separated-threshold germ used to define these coefficients cannot simply be identified with a direct coalesced germ without a new analysis.


# The renormalized collision-limit source profile has no real zeros

Let Ĥ_0(ξ)=lim_(τ↑1/2)(1−2τ)^(3/2)H(τ,ξ) be the actual renormalized limit already derived from the separated-pin rectangular weights with a=1,b=2. There is an integrable ordinary density ρ on (0,1) such that
Ĥ_0(ξ)=∫₀¹ e^(ξu) ρ(u) du,
ρ(0)=Ĉ(0)=√2[ K(3/4)−2E(3/4)]/(4π)<0,
ρ'(u)=−√2/(16π) · u(4−3u)/[(1−u)√(u(1−u)(4−3u))]<0.
In particular the limit is strictly negative at every real finite phase, including 0 and both sides, and every derivative with respect to real ξ is also strictly negative. This is a global no-zero theorem for the **renormalized separated-pin limit**, not an assertion about a directly coalesced graph or all finite pins.

## Exact density

Let Y²=x(1−x)(4−3x) and use U_j(x) from the exact collision weight (U_3=0). In the source integral use u=xt and collect
Ĥ_0(ξ) = √2/π Σ_(j=0)^2 ξ^j ∫₀¹ e^(ξu) u^j A_j(u) du,
A_j(u)=∫_u^1 V_j^*(x) dx/Y,
V_j^*(x)=(2/3)^j U_j(x)(4−3x)/x^(j+1).
These rational numerators are
V_0^*=−3x(x−1)(105x²−240x+128)/(16(3x−4)),
V_1^*=−3x(x−1)(7x−8)/4,
V_2^*=−x(x−1)(3x−4)/4.
Each V_j^*/Y is O(√x) at 0 and O(√(1−x)) at 1. Consequently the primitives A_j are finite at 0 and O((1−u)^(3/2)) at 1, and all boundary terms in j≤2 integrations by parts vanish: at u=0 the explicit u^j factors suffice, and at 1 both the functions and the necessary first derivatives vanish. The second derivatives may have integrable (1−u)^−1/2 singularities; this does not add endpoint delta terms.

The density after integration by parts is
ρ=(√2/π)[A_0−(u A_1)' +(u² A_2)''].
Writing a=V_0^*−V_1^*+2V_2^* and
b=u(V_1^*−4V_2^*)−u²((V_2^*)'−V_2^* (Y²)'/(2Y²))
gives ρ=(√2/π)[∫_u^1 a(x)dx/Y+b(u)/Y]. In fact b(u)=−u²(9u²−20u+12)/8, so b/Y vanishes at u=0, and a/Y integrated at 0 is exactly the complete-gamma saturation term Ĉ(0): the signs (−1)^j j! in that saturation transform give (1,−1,2) multiplying V_j^*. The comparison earlier gives M_1/M_0<2/3, hence Ĉ(0)<0 without numerical elliptic evaluation. Differentiating the density above gives the displayed closed derivative because
b'−b(Y²)'/(2Y²)−a = −u(4−3u)/(16(1−u)).
This is a rational algebra identity, replayed directly from the finite rectangular weights. Thus ρ stays negative and is integrable, and multiplying by u^n within the Laplace integral proves strict negativity of every real phase derivative. Independently, this density reproduces the earlier negative endpoint coefficients by integrating its near-zero derivative and its leading near-one (1−u)^−1/2 behavior.

## Finite-pin consequence near the collision, without a claimed explicit threshold

A separate consequence is that Ĥ(ε,ξ) has no real zeros for all sufficiently small positive ε=1−2τ. On compact real phase intervals this follows from local uniform convergence and strict negativity of Ĥ_0. In the large negative tail, Ĉ(ε) is uniformly bounded above by a negative constant for small ε and the uniform expansion Ĥ=Ĉ/s+O(s^-3/2) suffices. In the large positive tail, the same corner argument as the collision crossover gives, uniformly for s large and ε small,
e^(-s) Ĥ(ε,s) = −A ε s^(3/2)−B s^(-1/2)+O(ε²s^(3/2)+εs^(1/2)+s^(-3/2)),
where A=√2/(12√π)>0 and B=√2/(8√π)>0. This remainder bound follows by taking one more endpoint Taylor term in each exact weight, splitting off the exponentially small complement of the x=t=1 corner: the j=3 weight is O(ε) everywhere, the other endpoint leakage is O(ε), and at ε=0 j=2 alone contributes the leading simple x-endpoint zero. Relative to εs^(3/2)+s^(-1/2), the error is O(ε+1/s), so negativity holds uniformly even through the crossover. Taking both tails plus the compact center proves the finite-pin neighborhood existence. The argument provides no numerical endpoint for that neighborhood and does not count finite-pin zeros everywhere in 0<τ<1/2.

