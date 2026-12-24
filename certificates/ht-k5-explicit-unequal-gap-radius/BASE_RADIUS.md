# Explicit unequal-gap neighborhood with negative full-height regular sign

Let h0=log(2993/2000), s0=(−h0,0,h0). For any axial triple s having max_i|s_i−s0_i|≤2^(−52), the actual all-weighted-mode unnormalized conditional height-integrated regular contribution is strictly negative. This includes an open set of unequal gaps and the zero-axial-pin locus. The radius is conservative and only conditional on axial variables; it gives no full-period sign or useful whole-integral estimate. All omitted normalization factors are identical positive factors to the already proved conditional sign.

## Exact reference margin

At s0 the previous zero-center proof gives positive integrated E−A (opposite of regular). In the notation of that proof, its signed mass is >P M[.001024−L0(1/T−1)]. The exact rational evaluations at exp h0 give P>2/5 and debt <.000813. Also M≥M_Q>.192 J_0(0) P_Q, with J_0(0)>3/4 and P_Q≥[1/cosh(h0)]²>(12/13)²>4/5 by the unnormalized cube pin lower. Hence the integrated E−A margin is strictly greater than (2/5)·.192·(3/4)·(4/5)·.0002 >1/120000. This compares the exact same unnormalized signed integral with its neighboring values.

## Actual regularized integrand and uniform derivative bounds

Let ε=max_i|s_i−s0_i|, first take ε≤1/100, and interpolate linearly in τ∈[0,1]. All true axial edge gaps satisfy d≥3/8, with the long one ≥3/4, and d≤1 throughout: elementary exponential bounds give 79/200<h0<9/20. Also |s_i|<1/2. Write b_i=tanh t_i, c_i=sqrt(1−b_i²), and on each relative edge A=cosh d−b_i b_l, G=sqrt[A²−(1−b_i²)(1−b_l²)]. Exact extraction of the common true phase n=Π c_i²/Π(A+G) gives the actual signed integral as integral over b cube and w∈[0,1] of
 (Π ρ_(s_i)(b_i)) sqrt(1−w²) · F(s,b,w),
 F=[Π(A+G)]^(−1) S(n w²) Σ_i U_i K_{w,i},
 ρ_s=(1−b²)/(cosh s−b), K_w²=(1−w²)A+(1+w²)G,
 S(z)=Σ(k+1)^5 z^k.
This is the exact all-mode generating weight and every mark uses the common true n. It is well-defined by continuous extension in the kernel even when |b|=1; the pin is interpreted by its integrable regularization at zero.

The inverse denominator is ≤90 because A+G≥2(cosh d−1)≥d² and the old two-short/one-long gap labels remain ordered in this small neighborhood. The derivative ∂_d log(A+G)=sinh d/G≤coth(d/2)<7. Each d varies by at most 2ε along τ. Thus the inverse-denominator logarithmic derivative is ≤42ε in magnitude, and |∂_τ n|≤(21/2)ε since n≤exp(−2 axial span)≤exp(−3/2)<1/4. The bound |K_w|<3 follows from K_w²≤2A<6. For its derivative, log A slope ≤coth(d/2), and log G slope ≤coth d·coth(d/2) since A/G=coth D≤coth d. Consequently |∂_d log K_w|<12 (use coth x≤1+1/x), giving |∂_τ K_w|≤72ε. The score has |U_i|≤8 and |∂_τ U_i|≤30ε by differentiating its cosh forms at |X|,|Y|≤1, |X'|,|Y'|≤2ε. Finally exact generating coefficients give S(1/4)<70 and S'(1/4)<1000. Therefore
 |F|≤453600,
 |∂_τ F|≤99678600 ε.
These constants follow by four product-rule terms (denominator, scores, K, generating weight), checked in the scalar verifier.

## Pin movement including the central singularity

Each ρ≤2, and its L1 norm on b∈[−1,1] is ≤4. Each outer pin obeys a pointwise |∂_s ρ|≤203 because |s|≥3/8, |sinh s|<1 and cosh s−b≥9/128. Thus each outer L1 change is at most 406ε. At the zero central pin, with α=cosh s−1≤s²,
 ||ρ_s−ρ_0||_1 ≤ 2α log(1+2/α) ≤ 8|s|.
The second inequality follows from log(1+x)≤2sqrt x; the limit at α=0 is zero. Hence the product L1 change is at most 16(4·203+8)ε. Combining kernel and pin changes, and using sqrt(1−w²)≤1, bounds the whole signed integral variation by
 [64·99678600 + 453600·16·(4·203+8)] ε < 2^34 ε.
For ε≤2^(−52) this is <1/120000, strictly smaller than the proven balanced margin. This quantifies a literal open unequal-gap neighborhood; the exact physical s_i, rather than a limiting ray or interpolated margin, are used. No numerical integration or publication is involved.
