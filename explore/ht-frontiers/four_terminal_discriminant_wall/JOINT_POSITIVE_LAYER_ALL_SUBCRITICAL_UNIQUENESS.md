# One positive scaled root throughout the subcritical interval 0≤λ≤1/3

For the joint four-terminal positive-phase Bessel layer in the preceding proof, there is exactly one simple positive scaled root for **every** 0≤λ≤1/3, not merely near λ=0 or near λ=1/3. This gives a simple positive actual root on every fixed physical 0<λ≤1/3 for sufficiently small h, without counting possible other actual roots outside its compact positive-phase scale. The previously proved two-layer-root bifurcation just above λ=1/3 is unchanged.

Divide the layer by the positive K_0(Y/2) and put `r(Y)=Y[K_1(Y/2)/K_0(Y/2)−1]`. The quotient is T+Sr with
`T=(1+λ)(1−3λ)/2+(6λ−1)Y+[2λ/(1+λ)]Y²−[4λ/(1+λ)^2]Y³`,
`S=(5λ−1)/2+[λ²/(1+λ)]Y−[2λ/(1+λ)^2]Y²`.
In the defining Bessel integrals put u=Y(cosh v−1). Then r is the mean of u under the positive density proportional to `e^(−u/2)u^(−1/2)(u+2Y)^(−1/2)`. The unweighted Gamma factor has mean 1, and the strictly decreasing extra factor makes 0<r<1 by covariance. The Y derivative is the covariance of u with −1/(u+2Y), so 0<r′≤r/(2Y). Also r→0 as Y↓0 by the elementary small-argument Bessel asymptotic.

For 0≤λ≤3/20, T′≤19λ/3−1≤−.05 by its quadratic maximum, S<0 by its negative quadratic maximum, and S′≤λ²/(1+λ)≤.0225. Hence T+Sr is strictly decreasing, initially positive, and ultimately negative.

For each remaining slab (λ_min, λ_max; choose phase Y_0)
`(3/20,9/50;1/2), (9/50,11/50;3/4), (11/50,27/100;9/10), (27/100,1/3;1)`,
the independent exact Bernstein replay proves T>0 and T+S>0 on 0<Y≤Y_0 and T′(Y_0)<0. It also proves S(Y_0)<0 on the first three slabs, and S′(Y_0)+S(Y_0)/(2Y_0)<0 on the last slab. These give strictly positive layer value up to Y_0 as a convex combination of T and T+S. For Y≥Y_0, T′ stays strictly negative because T′′<0 there. Similarly S′<0 there, so a nonpositive S makes Sr strictly decrease. In the last slab, if S>0, use r′≤r/(2Y) and the strict inequality S′+S/(2Y)<0: its displayed expression is decreasing beyond Y_0, since (5λ−1)/(4Y) is positive decreasing and the other Y-dependent term is negative linear. Thus the layer quotient is strictly decreasing after Y_0 in each slab and tends to −∞. The unique crossing is simple.

Exact one-file rational replay: [subcritical whole-slab checker](verify_joint_positive_layer_all_subcritical_uniqueness.py). The proof only concerns the positive scaled phase, not the negative phase or roots at X tending to 0 or ∞ with h.
