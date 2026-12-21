# Uniform exclusion on the entire negative phase ray near ratio one

For 0<b−1≤10^−15 and 0≤t≤1/50 the corrected phase source is strictly negative at every ξ≤0. In combination with the independently certified positive-phase cutoff on the same pin box, there are exactly two real roots, both positive and simple. No negative root escapes along this box and no C=0 transition enters it. The t=0 face is analytic normalization only; no claim about the open interval between this box and the finite-ratio collar follows.

Let δ=1−1/b, z=1/b, q=(1+z)t/(1+t), and use the same angular normalized A as in the positive-phase proof. Write P_j=x^j f_j(x,z,q) and g_j=f_j(1−qx)^(-3/2). Keep q fixed in coefficient comparisons. Let g_*=−48x²(1−q)^2(1−qx)^(-1/2), the exact z=1 angular zeroth coefficient. The raw source replay asserts exact polynomial identities f_1(0)=2f_0(0), f_2(0)=f_3(0)=0, f_{1,2,3}(x,1,q)=0, and f_0(x,1,q)=−48x²(1−q)^2(1−qx). It also checks coefficient one-norm bounds 7000 and 49000 on ∂z f_j and ∂x∂z f_j. Put a=f_0(0,z,q). Then |a|≤7000δ and the smooth remainders
r_0=g_0−g_*−a, r_1=g_1−2a, r_2=g_2, r_3=g_3
satisfy |r_j(x)|≤10^5δ x. Indeed all vanish at x=0; apply both norm bounds and the mean value inequality, using the tilt and its x derivative bounded by 11/10 and 1/10 on q≤2/51. These inequalities follow directly by squaring positive powers and rational comparison at q=1/25.

For ξ=−s with 0≤s≤1 use the original two angular variables: the total source difference from its negative limiting zeroth term has absolute value at most 4·14000δ, while the limiting value is ≤−40e^(−1) E[x²]<−5, with E[x²]=3/8. This covers phase zero as well.

For s≥1 evaluate the uniform v integral first. If γ_j(u)=∫₀ᵘ r^j e^(−r)dr, the exact formula is
s A(−s)=∫₀¹ Σ_j (−1)^j g_j(x) γ_j(sx)/x dμ(x),
where dμ=dx/[π sqrt(x(1−x))]. The regular r_j error is ≤10^6δ because γ_j≤j! and Σ_(j=0)^3 j!=10. The remaining constant-pair contribution is a/π times the integral of W_s(x)x^(−3/2)(1−x)^(-1/2), where W_s=γ_0−2γ_1=−1+(1+2sx)e^(−sx). Crucially its integral without the (1−x)^(-1/2) factor is bounded uniformly: W_s(x)x^(−3/2)=2∂_x[x^(−1/2)(1−e^(−sx))], hence its integral on (0,1) is 2(1−e^(−s)). The correction from the weight is bounded by 30: use |W_s|≤3, (1−x)^(-1/2)−1≤2x for x≤1/2, and x^(−3/2)≤3 on the rest. Thus the full pair is at most 32·7000δ in absolute value; it cannot generate a divergent intermediate contribution or a spurious escape.

The remaining reference integral ∫g_* γ_0(sx)/x dμ is <−2 uniformly for s≥1. Indeed restrict x≥1/2, of arcsine mass 1/2, use g_*/x≤−40x and 1−e^(−sx)>1/4 there. The total explicit error is <1 at δ≤10^−15, proving s A(−s)<−1 on the whole far ray. Taking s→∞ in the existing normalized left finite-part limit makes its coefficient strictly negative. This proof uses neither global negative density (which actually fails near ratio one) nor a prior negative-phase root census.
