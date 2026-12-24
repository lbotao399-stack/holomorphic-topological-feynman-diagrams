# Exact negative far coefficients for the two opposite-chord DD labels

For the actual opposite α≠β rank-five DD cores with original N,N,D exterior tents and calibrated orientation, the far ratio coefficients in f(w)=C_+ w^-3+o(w^-3) are exactly
   {−4/99, −52/693}.
The pure active coefficient is 40/693 before its Fourier minus sign, and the swapped mixed endpoint magnitude is exactly 2/231. This strengthens the earlier strict far sign without a directed shape bound or quadrature. Under the directed passive-switch/hol-source orientation already audited for the opposite branch, γ=+ core (D,N,N,N,D,N) has −52/693 and (D,D,D,D,N,N) has −4/99. Either way both are strictly negative; no intermediate sign claim is made.

## An exact independent native coarea evaluation

At the swapped far DD endpoint the mixed coefficient is, up to its common orientation,
  (16 F_2(1)/π) I_c,  I_c=∫K_t(R) (sqrt(R)/α)(b/α) dR dt.
Here α=1+t²R, b=1−t(2−t)R, F_2(1)=128/231. Endpoint dominance and directed signs are as proved in DD_RANK5_OPPOSITE_CHORD_SIGNED_ENDPOINTS.md.

Perform the positive native r integration first in the K_t kernel using u=(W+t²)R/(1+t²R). For pin mass I_0=∫K sqrt(R)/α (and I_c), the transformed u law at fixed t,W is Beta(5/2,5/2), giving its exact mass factor. The new weight b/α=1−2t u/(W+t²) has conditional mean 1−t/(W+t²). Set l=1−t, v=tl/W; then this mean is c(v)=l(1−v)/(l+t v). Thus
  I_0=(5/512) T_0, I_c=(5/512) T_c,
where T_0 integrates
  [dt dv/√(tl)] v² G(t+l v)/(l+t v)^(5/2),   G(x)=Φ(x)/x^(3/2),
over (0,1)^2, and T_c has the extra c(v). Now set ξ=t+l v, η=l+t v. The image is 0<ξ,η<1, ξ+η>1, and the Jacobian exactly cancels the 1/√(tl) factor to 1/√[(1−ξ)(1−η)]. Also v=ξ+η−1 and c(v)=(1−ξ)/η. Set s=1−ξ and U=√[(1−s)/s]. The η integral without/with c is
 L_0(s)=∫_s^1 (η−s)² η^(−5/2)(1−η)^−1/2 dη,
 L_c(s)=s∫_s^1 (η−s)² η^(−7/2)(1−η)^−1/2 dη.
Substitute η=(1+u²)^−1. The elementary first primitive is
  L_0=2[atan U+(s²−2s)U+s²U³/3]
     =2[Φ(ξ)−(2/3)ξ sqrt(s ξ)].
The second becomes
  L_c=2s∫₀^U [1−2s(1+u²)+s²(1+u²)²]du
     =(16/15)ξ^(5/2) sqrt(s).
Multiply by G(ξ)/sqrt(s) and integrate ξ. Thus
  T_0 =2∫₀¹ Φ(ξ)²/(ξ^(3/2)sqrt(1−ξ)) dξ −(4/3)∫₀¹Φ(ξ)dξ=5π/6,
  T_c =(16/15)∫₀¹ ξ Φ(ξ)dξ=π/10.
For the first equality integrate the squared Φ term by parts using ξ^(−3/2)(1−ξ)^−1/2=−2 d[sqrt((1−ξ)/ξ)]/dξ, Φ′=sqrt(ξ/(1−ξ)), and fixed endpoint vanishing. The squared term integral is 4∫Φ=π/2. The two Φ moments are π/8 and 3π/32. Therefore I_0=25π/3072 (an independent native integral proof of the earlier pin identity) and I_c=3π/3072. This evaluates the exact mixed coefficient as 2/231 and the Fourier pair −E±2K as reported.
