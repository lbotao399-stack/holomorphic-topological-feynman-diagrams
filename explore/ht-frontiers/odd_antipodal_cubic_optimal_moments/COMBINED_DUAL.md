# Combined finite cubic dual: Gaussian positive and Radau negative nodes

Use the exact actual odd antipodal d=1 cubic identity (A)_3 K₃=B S+T on K₁ balance, where
S=S_u, B=A+2+S_(m²)−2S_(um), T=2S_(u m²)−3S_(m³), u(t)=√(1+t²).
The positive sign group has total shape p and the negative group n; optional zero slopes have shape A−p−n. Their magnitude mean masses are both m. This note gives an **exact joint minimizer in a fixed-moment relaxed class**, not just independently optimized summands. It preserves the positive total shape p, which a size-biased two-moment auxiliary law need not preserve.

## Nodes retaining the correct shape masses

Use the ordinary (not size-biased) positive law of weights α_i/p with its first three moments fixed, and assume support in [L_+,H_+] with 1/2≤L_+≤H_+≤2m. The upper cap is automatic for physical positive slopes (each α_i≥1/2 implies t_i≤2m); the lower cap is a stated condition. Replace the law by its degree-three Gaussian two-node quadrature. Explicitly, for mean μ, second moment ν and third moment ω, set a=(ω−μν)/(ν−μ²), b=aμ−ν. The two nodes are roots of t²−a t+b, and the upper node weight makes the mean μ. If variance vanishes use the constant node. The polynomial is orthogonal to affine functions by construction; with a support of more than two points it must have two interior sign changes, since otherwise an affine multiplier makes its average strictly one-sided. For exactly two support points the polynomial already vanishes on them. Thus the nodes lie in the given support interval. The weights are positive because variance gives (μ−t_left)(μ−t_right)<0, and the node moments match all degrees through three by reduction modulo the quadratic.

For the ordinary negative law use the exact two-node floor/mean/variance Radau rule (L_−,b_−) of [OPTIMAL NEGATIVE ENVELOPE](OPTIMAL_NEGATIVE_ENVELOPE.md). Total shape n and the negative first two moments are retained. If an upper cap is also specified, its admissibility follows from the previous moment check. Zero shape mass remains fixed at zero. Hence all masses and balance are preserved by these two replacements. Write B_*,T_*,S_* for the resulting candidate.

## Exact minimum of the combined product plus sum

For either sign write the contribution kernels
f_+(t)=t²−2tu(t), g_+(t)=2t²u(t)−3t³,
f_−(w)=w²+2wu(w), g_−(w)=2w²u(w)+3w³,
for B and T, respectively. Since f_+^(4)=30t/u^7≥0, its cubic Gaussian Hermite interpolant is a lower bound: the error is F^(4)(ξ)(t−t_left)²(t−t_right)²/4!. The negative f_− has f_−'''=6/u^5>0 and its floor Radau quadratic is a lower bound. Thus B≥B_* throughout the moment-relaxed class.

Put S_min=max(A,2m), so S≥S_min for all these balanced laws. The exact difference is bounded by
BS+T−B_*S_*−T_* ≥ S_min(B−B_*)+(T−T_*)+B_*(S−S_*),
using (B−B_*)S≥(B−B_*)S_min. This transformation handles a possibly negative B_* without multiplying incompatible separate bounds. The right side is the difference of expectations of the two **combined kernels**
F_± = S_min f_±+g_±+B_* u
against their respective candidate quadratures.

Assume **−2≤B_*≤24**. On the positive support the combined fourth derivative is
F_+^(4)=[30 S_min t+6(4−t²)+3 B_*(4t²−1)]/u^7.
It is strictly positive: t≤2m≤S_min makes the first two terms at least 24t²+24; if B_*≥0 the last term is nonnegative by t≥1/2, otherwise it is at least −24t²+6. On the negative support,
F_−'''=[6S_min−3B_*w]/u^5 +18+6r(4−3r²+r⁴), r=w/u.
For w>0 multiply by u^5/(3w). The result is at least −B_*+6·25√5/16+4>0: min_{w>0} u^5/w=25√5/16 (at w=1/2), and u^4≥1, 4−3r²+r⁴≥2. At w=0 the derivative is positive directly. Thus Gaussian and floor-Radau interpolation at the SAME original nodes proves the right side nonnegative. They give the exact minimum B_*S_*+T_* in this fixed-support, fixed-moment relaxed class; it is attained by the exhibited laws, not only infimal. Strict Hermite remainder signs give uniqueness of the laws up to their specified nodes and masses (with the degenerate constant case obvious). The actual half-shape physical allocation need not realize those masses, but inherits the minimum as a rigorous bound.

## Explicit N15 receipt and improvement

Use the same distinct finite slopes of [OPTIMAL NEGATIVE ENVELOPE](OPTIMAL_NEGATIVE_ENVELOPE.md): positives [123/20,191/150,77/60,97/75], all half-shapes; negative direct magnitude 1/5, seven negative path magnitudes 47/35+j/1000, j=−3,…,3. Here A=7,p=2,n=5,m=5. The positive ordinary moments are μ=5/2, ν=(5/2)(641453/150000), ω=(5/2)(215054893/9000000). Its Gaussian polynomial is exactly
t²−(118836943/15987180)t+42058427097/5329060000.
The nodes are approximately 1.283305936 and 6.149958905, with upper weight ≈0.250006333. The negative quadrature is unchanged: floor 1/5, second node 18800049/14000000, upper weight 11200000/16000049.

Independent [exact rational square-root interval comparison](check_combined.py) at scale 2^-96 gives B_*∈(8,9) and **B_*S_*+T_*∈(42.29,42.30)**, so the combined dual is admissible. To replay use the displayed quadratic roots and mean weight, then the exact B,T,S kernels at the four nodes; every operand is rational or a positive sqrt of an interval. The previous separately optimized positive/negative estimate even using the exact actual S_u of these slopes lies in (42.23,42.24), by the same interval prescription. Thus the joint bound is strictly stronger here and is the exact relaxed optimum. Positive support is above 1/2; the actual distinct slopes, odd physical ℓ and direct chord satisfy the finite physical setup. K₃ is positive and after K₁ balance the physical cut retains a preceding pole, not a leading log.

The theorem assumes the displayed support and candidate B_* range; it does not determine the optimum outside them, certify an arbitrary physical half-shape realization of the quadrature, or assert a fifth-moment or rank classification.
