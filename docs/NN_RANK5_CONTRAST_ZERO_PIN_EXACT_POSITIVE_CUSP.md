# Exact first nonzero cusp for the contrasting actual NN label

Take the actual core (D,N,D,N,N,N), NN sourced ears and exterior (N,N,D), with the same rank-five graph and physical normalization as the other named NN label. In the common calibrated orientation its actual folded density at absolute physical ratio w=|x1/x0| obeys
   f_contrast(w)= w/16 + o(w)  as w↓0.
Thus this different physical label has a strictly positive density for sufficiently small nonzero w, although its pin is exactly zero and its original marker lacks the nonzero L log(1/L) coefficient of the solved NN core. This does not decide its full inverse tail, total integrated width response, or center-induced crossings.

## Exact conditional direct density and uniform regularization

Use native t∈(0,1), l=1−t, R∈(0,1/(tl)), α=1+t²R, b=1−t(2−t)R, and mixed density K_t(R). Let B=1+(2−t)²R and F_m(a)=E sqrt[Z/(Z+a p)], Z~Gamma(m,1), p~Gamma(4,1), independent. In the direct physical wedge w≤1, the two y radial precisions are
   k_σ R=α+B w²−2σ b w,   σ=±1.
The NN ear sum is nonnegative on this fold, using arguments (1+w)|y| and (1−w)|y|. With positive radial Gamma shape 1 and actual Wick insertion −l w² y² (shape 2 after the extra radius), the exact conditional mixed density is
   2/(π√R) ∑_σ (1/k_σ) ∑_(v=±1)
      [F_1(k_σ R/[α(1+v w)²])−(8l w²/k_σ) F_2(k_σ R/[α(1+v w)²])].
This belongs to canonical J_c; the actual contrast core has E_NN−2J_c by the directed image orientation and independently the pin identity in NN_RANK5_THIRD_NAMED_POSITIVE_RATIO_DENSITY.md.

Put a=1+B w²/α. After the symmetric σ and v sums, subtract the density at w=0. Uniformly all strict native shapes, for small w the conditional difference is
   (8/π)(√R/α) [
       a^−1 F_1(a)−F_1(1)−(8l w² R/α)a^−2 F_2(a)+O(w²)].
Here |b|/α≤3: use tR<2 for t≤1/2 and t(2−t)R/α≤(2−t)/t≤3 for t≥1/2. For a direct elementary check of the uniform O(w²), at j=1 or 2 use
  G_m(x,r)=x^−j [F_m(x/(1+r)²)+F_m(x/(1−r)²)]/2.
This is even in r; its second r derivative is O(x^−j), and the second x derivative is O(x^−j−2) for r small, x≥1/2. Differentiate under the Gamma expectation using |a F_m'(a)|≤1/2 and |a² F_m''(a)|≤3/4. Both central differences at r=w and x=a±2b w/α now cost O(w² a^−j); the Wick factor w²R/α is at most a−1, so its error remains uniform O(w²). The entire bracket is bounded in absolute value by C min(1,a−1)+Cw². When t≥1/2, B/α≤9, so this region contributes O(w²) by the finite coarea integral. The active NN part is similarly smooth even in w near zero using k_±≥(1−w)²(1+h) in the active h law, hence active difference O(w²).

## Native boundary-layer limit

For t<1/2 substitute t=w²τ and R=U/t. The exact native positive time law becomes
  K_t(U/t)/t = (5/(12π))· U/(1+tU)^4
       ∫_l^(1/U) Φ(t+l²/V)(tV+l²)^−3/2(1−UV)^3/2 dV.
It converges to
  k0(U)=(5/(12π)) U ∫_1^(1/U) Φ(1/V)(1−UV)^3/2 dV,
for 0<U<1, zero outside. This family is uniformly bounded by C U on 0<U<2, since Φ(ξ)≤C ξ^(3/2) leaves the integrable V^−3/2 bound. At fixed U,τ, one has a→1+4U/τ and l w²R/α→U/τ. For dominated convergence after dividing the total mixed difference by w, combine the factor w√R/α=√(U/τ)/α with the uniform bracket bound. On t=w²τ≤1/2 it is bounded by C min(1,1/τ): use a−1≤w²+4U/τ, w²≤1/(2τ), U≤2. The resulting overall bound C U^(3/2) τ^−1/2 min(1,1/τ) is integrable on U∈(0,2), τ>0. Thus there is no omitted nonuniform old time sector.

After substitution u=4U/τ the derivative is
  J_c'(0+)= (16/π) ∫₀¹ U k0(U)dU · I,
  I=∫₀∞ u^−3/2 [F_1(1+u)/(1+u)−F_1(1)−2u F_2(1+u)/(1+u)²] du.
The native shape moment is exactly 1/504: exchange U,V in the positive k0 law to get (5/(12π)) B(3,5/2)∫_1^∞ Φ(1/V)V^−3 dV, with B=16/315. Here Φ(s)=arcsin√s−√[s(1−s)], so Φ′(s)=√[s/(1−s)] and Φ(1)=π/2. Integration by parts gives ∫₀¹ sΦ(s) ds=π/4−B(7/2,1/2)/2=3π/32.

## Exact universal Gamma integral

Integration by parts in the Gamma(1) variable gives F_2(a)=F_1(a)−a F_1'(a). For g(u)=F_1(1+u)/(1+u) the bracket defining I is g(u)−g(0)+2u g'(u). Then I=4∫₀∞ u^−1/2 g'(u)du, with both integration-by-parts endpoints vanishing. Write F_1(1+u)=F_1(1) E[(1+ω u)^−1/2], ω~Beta(4,3/2), F_1(1)=128/315. The inner positive magnitude integrates exactly:
  ∫₀∞ u^−1/2[(1+u)^−2(1+ωu)^−1/2
              +(ω/2)(1+u)^−1(1+ωu)^−3/2]du
   = sqrt(ω)+arcsin(sqrt(1−ω))/sqrt(1−ω).
For the equality set u=tan²θ then x=sin θ. With M=1−ω, D=1−M x² the two terms become 2∫₀¹(1−x²)/√D dx and ω∫₀¹(1−x²)/D^(3/2) dx. Their sum is √ω+∫₀¹ dx/√D, by elementary polynomial division and ∫√D=(√ω+∫D^−1/2)/2. The Beta means of the displayed two terms are 2205π/8192 and 11025π/32768. In the second, the beta sqrt(1−ω) cancels the denominator and an integration by parts in ω gives B(9/2,1/2)/8 before dividing by B(4,3/2). Consequently I=−63π/64 exactly.

Combining the shape and Gamma factors proves J_c'(0+)=−1/32. The exact coarea identity E_NN(0)=2J_c(0) and active even regularity now give the actual named slope +1/16. In contrast with a sign inference from endpoint samples, this covers **all** native times in the leading coefficient. It does not assert an explicit ratio threshold or eventual signs of other chart components.
