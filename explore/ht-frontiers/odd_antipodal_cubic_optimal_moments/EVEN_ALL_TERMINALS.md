# All even terminal counts: exact nonzero leading antipodal coefficient

Use the actual signed one-moving-height zero-cycle tree, N=2k≥4, two direct arms, and the exposed antipodal pair with d direct attachments. Other unmoved pins are strictly in the right semicircle. The stripped spectral normalization and e-sign are fixed by [the explicit N4 reduction](EVEN_NO_LOG_N4.md). Put ε=1+σ, T=1−q, D=ε+(1−ε)T and e=−σ q on the cut. Let β=(k+3/2−d)/2. The radial density is B T^(β−1)(1+O(√T)) with the positive B given in that note.

## Exact maximal Laurent row

Index the Wick terms by p=0,…,k−1, m=2p+1, j=k−1−p, r=p+3/2. The original signed numerator in the Euclidean v-integral is (c_j−b_j)v^m−b_jv^(m−1), with c_j=(2k−1)!/[4^j j!(2p+1)!] and b_j as in the terminal rule. There is exterior Γ(r)(1−ℓ)^p. Substitute v=e z²/(1−z²) and write Y=z², a=1−e. The rational z numerator over (1−aY)^k is exactly
2e^(−p−1) [ (c_j−b_j)e^m Y^m(1−Y)^(p+k−m) − b_je^(m−1)Y^(m−1)(1−Y)^(p+k−m+1) ].
All exponents are nonnegative since p≤k−1. Its degree in Y is ≤p+k, and at e=1 its leading coefficient is 2 c_j (−1)^(k−p−1): the two signed terms add there, not subtract.

The coefficient multiplying K(e)=∫₀¹ dz/(1−a z²) in the reduction of ∫ Y^n(1−aY)^−k dz is a^−n (−1)^(k−1) binom(n−1/2,k−1). To derive this, scale w=√a z and put t=w². At t=1 the rational w differential has a simple residue determined by the Taylor coefficient of (1−t)^(k−1) in t^(n−1/2), and the logarithmic primitive is uniquely determined by this residue relative to the k=1,n=0 case. More formally the even rational w-function has possible poles only at ±1; subtract rational primitives of higher-order terms there, preserving oddity of the primitive, and the remaining even pole is proportional to dw/(1−w²). Its coefficient is the ratio of residues at either fixed pole. The w rescale cancels between the K and target integrals, apart from a^−n. Thus only the Y degree p+k contributes to the highest a^-p-k row. Replacing e by −σq and using the spectral density of K(e), 1/[2√D], yields the leading normalized local kernel in the p channel:
(−1)^p Γ(p+3/2)c_j binom(p+k−1/2,k−1) ε^p D^(−p−k−1/2).
All lower Y-degree terms lose at least one D pole. Replacing the leading coefficient at e=1 by its varying analytic value contributes only O(D) relative, because e=1−D exactly.

## Combined radial coefficient and exponent

For each p, T=ε t gives the identical leading exponent β−k−1/2 with beta factor B_E(β,k+p+1/2−β). Its defining positive integral converges at both ends because 0<β<k+1/2. The density O(√T) correction gains a half step, and terms losing D poles cannot contribute to the top row, by the same rescaling estimate (if a lower term is bounded or analytic, it is smaller since β−k−1/2<0). The outer fixed-cutoff region is analytic in ε.

Relative to p=0, the product of gamma, binomial and beta factors simplifies exactly to
(−1)^p binom(k−1,p) (k+1/2−β)_p/(3/2)_p.
Indeed Γ(p+3/2)c_j=√π(2k−1)!/[2·4^(k−1)(k−1−p)!p!]; the binomial gamma numerator cancels the beta denominator. Hence Chu–Vandermonde gives the full leading coefficient
B Γ(3/2)c_(k−1) binom(k−1/2,k−1) B_E(β,k+1/2−β) · (β−k+1)_(k−1)/(3/2)_(k−1).
The Pochhammer contains the factors β−j (j=1,…,k−1), none zero because β is an odd quarter. Its normalized sign is (−1)^(k−1−floor β). The leading normalized exponent is exactly 1/4−(k+d)/2. The physical height factor Hℓ^(3/2)=±ℓ√(1−ℓ) adds 1/2, so the actual physical leading (always divergent) exponent is 3/4−(k+d)/2. The ordered nonzero chord and discontinuity constant do not alter it. This classifies all three antipodal orientations for every even terminal count in the stated family, without asserting a physical result at an interior-origin or other degeneration.

As checks, for k=2 the coefficient becomes (3/2)Γ(3/2)B(β−1)B_E(β,5/2−β). For k=3 it is (15/8)Γ(3/2)B(β−2)(β−1)B_E(β,7/2−β), with β=9/4,7/4,5/4 for d=0,1,2, respectively; the normalized signs there are plus, minus, minus. The physical exponents at N6 are −3/4,−5/4,−7/4, all distinct from exponent conclusions about an interior-origin (nonantipodal) N6 cut.
