# Uniform coarea-preserving lower for small direct ratios of the contrast NN core

This is a quantitative fallback for the same actual contrast NN core (D,N,D,N,N,N), NN ears and N,N,D exterior. It is not a sign assertion at all finite widths. In the direct physical ratio 0≤w≤1/10,
   f_contrast(w) ≥ −(65/189) w².
Consequently the possible negative inverse-tail mass from that entire interval is at most 65/(37800)≈.00171958, irrespective of the explicit threshold in the exact asymptotic cusp proof. This is a small finite error compatible with a directed tail proof away from the pin.

## Mixed upper preserving exact pin normalization

Let α=1+t²R, b=1−t(2−t)R, B=1+(2−t)²R. The actual time support R<1/[t(1−t)] gives |b|≤α, and B≥α. For direct ratio w the two dimensionless precisions are x_σ=1+(B/α)w²−2σ(b/α)w. Drop the nonnegative Wick subtraction to upper-bound canonical J_c. At fixed s=1±w the positive gamma bare function x↦x^−1 F_1(x/s²) is decreasing and convex for x>0: both properties follow termwise from the product x^−1 f with f positive decreasing convex. The two branch sum is therefore bounded by replacing B/α with 1 and |b|/α with 1: decreasing controls the center and convexity controls spread. The worst x values are then (1+w)² and (1−w)².

At fixed x,s the normalized radial ear satisfies
 F_1(x/s²)/F_1(1)=E[s/sqrt((1−U)s²+U x)] ≤ (3/11)+(8/11)s/sqrt(x),
by the chord of the convex inverse square root, U~Beta(4,3/2). Summing s=1±w in each branch x, then summing the two branches, yields
   J_c(w) ≤ J_c(0)[(3/11)A₂(w)+(8/11)A₃(w)],
   A₂=(1+w²)/(1−w²)²,   A₃=(1+3w²)/(1−w²)³.
The normalization is exact because at w=0 all four unconditional terms are F_1(1). For w≤.1 one has A₂−1≤3w²/(.99)² and A₃−1≤6w²/(.99)³, whose indicated weighted sum is <6w².

## Active lower

The previously proved analytic active direct Jensen expression gives bare factor ratio (5+w²)/5≥1 and gamma lower normalized to its pin value
  (1/2)Σ_{s=1±w} s/(1+(3/11)(s²−1))^(1/2),
after replacing pooled mean precision 5/(5+w²) by the larger 1. Apply Jensen with positive weights s/2, whose weighted mean s² is 1+3w². The result is at least [1+(9/11) w²]^−1/2≥1−w²/2 by convex tangent. Thus E_NN(w)≥E_NN(0)(1−w²/2). Subtract twice mixed, use exact coarea equality E_NN(0)=2J_c(0)=10/189 and the six-square bound above. Inverse integration gives the claimed rigorous loss cap, with no signed Gaussian sample or angular cutoff.

The same inequality remains valid through w≤3/20: replace .99 by 391/400 in the two rational coefficient bounds, and verify (3/11)·3/(391/400)^2+(8/11)·6/(391/400)^3<6. The maximal adverse inverse-tail correction below 3/20 is then (65/189)(3/20)^2/2=13/3360≈0.00386905.