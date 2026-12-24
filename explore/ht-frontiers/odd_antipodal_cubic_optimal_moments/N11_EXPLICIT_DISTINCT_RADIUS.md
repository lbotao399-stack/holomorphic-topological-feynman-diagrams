# Explicit finite radius for the N11 ratio-four leading-log family

Strengthen [the ratio-four proof](N11_RATIO_FOUR_LOG_FAMILY.md). Fix exposed +i direct and −i subdivided. Use two inactive positive subdivided slopes 4x±η, one inactive negative direct slope −x and five negative subdivided slopes −x+jη, j=−3,−2,−1,2,4. For **every 0<η≤1/3000** there is a unique cubic tune x∈[1,6/5], at which the actual signed K₅<0 and the N11 physical cut has its leading logarithm. The grouped positive/negative shapes are 1 and 4, A=5. Balance is exact for all x,η. This proof uses broad integer fifth coefficients rather than a narrow interval check at the individual root.

## Exact grouped endpoints and slope derivative

For the grouped ratio-four law write K₃₀=(a/6) C, C=1−4x² H(b), with
a=(√(1+16x²)+4√(1+x²))/5,
b=3/[√(16+x^-2)+√(1+x^-2)],
H=2b−1+4b(b²−b+1/2)/[7(1−b²)].
On x∈[1,6/5], b is increasing and 27/50<b<3/5. Elementary rational square-root comparisons give b(1)<11/20 and b(6/5)>11/20: at x=1 use lower bounds 4.12 and 1.4 for √17,√2; for x=6/5, b=18/(√601+√61)>18/(49/2+8). At x=1 upper bounds 4.13 and 1.42 also show b(1)>27/50. Exact H values are H(11/20)=835/3906 and H(27/50)=11752/61985>3/16. Therefore C(1)>1/8 and C(6/5)<−1/5. Throughout the interval, C<1/4 and C′<−3/2, while a≥1 and 0≤a′≤8/5. It follows that K₃₀′<−11/60<−1/6. (The positive H derivative term only makes C′ more negative.)

## Conditional variance transfer including the derivative

The split has weighted within-group variance V=(18/5)η²≤4·10^−7. Couple its Dirichlet angular weights to the grouped law via the same shares. On x∈[1,6/5], all U,V have magnitude <6 and their x derivatives magnitude ≤4. Conditional on grouped shares, EV shift and EV_x shift vanish exactly. For U the conditional mean shift is bounded by half the group-weighted offset variance since u″≤1, and the conditional mean U_x shift is bounded by six times that variance since u''' is bounded by three and the group slope coefficient is ≤4. After integrating, the L² shifts of U,V are bounded by V and that of U_x by 16V (V_x does not change). Here L² shift means expected squared difference.

Taylor expansion of the degree-three and degree-five monomials as in the earlier cluster-variance lemma gives |ΔK₃|≤200V and |ΔK₅|≤45000V. For explicit verification, an rth-degree mixed monomial changes by at most [r·6^(r−1)+r(r−1)·6^(r−2)]V/2 using the conditional first moments and quadratic remainder. For the x derivative of a monomial of degree r≤3, differentiate into r products, each with one derivative factor. In each such product the first-order contribution is bounded by [6·6^(r−1)+2(r−1)6^(r−2)]V; mixed second-order terms with the derivative factor contribute ≤4(r−1)6^(r−2)V, and other pairs ≤4 binom(r−1,2)6^(r−3)V. Thus for r=3 the derivative error is ≤876V, and summing exact K₃ coefficients gives |ΔK₃′|<2200V. The lower-degree terms are included; EV and its derivative vanish exactly. These bounds preserve the two endpoint signs and strict negative derivative on the entire bracket. Hence the actual distinct family has a unique finite x tune there.

## Exact fifth margin after snapping the grouped residual

At that actual tune, let P=4x² and let a,b remain the grouped compression values. The grouped cubic residual ε=6K₃₀/a has |ε|≤1200V<1/4. Snap to an exact compressed two-slope tune at the same b by setting
P*=P/(1−ε)=7J/G, J=1−b², G=−7+16b+3b²−10b³.
Then P*≤8 and |P*−P|≤9600V. This auxiliary tune may adjust continuous group weights; it is only used as an exact angular comparator with the same A=5.

The integer Bernstein transform row in [the ratio-four proof](N11_RATIO_FOUR_LOG_FAMILY.md) dominates 2688·5^10 binom(10,j) coefficientwise (equality at its last entry). Hence R₅(b)≥2688 on [2/5,1]. On our bracket b∈(1/2,3/5), G<8/5 by its increasing polynomial there, and at the snapped tune
F(P*,b)=K₅*/a* = −b R₅(b)/[3456 G² J²] < −1/7.
For fixed b, the normalized F(P,b)=K₅₀/a is polynomial through degree two in P with coefficients given by the same fifth moment expansion; one can bound its P derivative by 15 on 0≤P≤8 in this b interval as follows. Put d₀=2b/J<2, a²=1+JP≤9, and
m₂=P/6, m₃=μ₃/a=2d₀m₂/7,
m₄=(3/8)(P m₂+a²d₀m₃), m₅=μ₅/a=(4/9)(P m₃+d₀m₄).
Bounds are m₂≤4/3, m₃<1, m₄<11 and derivative bounds |m₂′|≤1/6, |m₃′|<1/10, |m₄′|<3, |m₅′|<4. In the degree-five part
2(1−2b)a²m₂−6(b²−b+1/2)a²m₃+c₄ m₄+c₅ m₅
the coefficient bounds are respectively 2/5,2,1,1 in absolute value (c₄,c₅ are the binomial expansions from the previous fifth formula). In the degree-three part divided by A+3=8 the two mixed coefficients have absolute values ≤2, and the remaining terms are 2a²/8 and a P-independent constant. These bounds immediately give |∂_P F|<15. Combining with the actual split bound gives
K₅/a < −1/7 + (15·9600+45000)V ≤ −1/7 +189000·4·10^−7 < −1/16.
Thus the strict physical fifth sign holds for the entire explicit η interval, not just at an auxiliary point.

For every η in the stated interval all inactive pins are distinct and on the requisite open semicircle. Exact K₁=K₃=0 and K₅<0 imply the actual leading logarithm at N11,k=5,β=3, since the first surviving odd jet is resonant at b_rad=11/2. The normalized coefficient is nonzero and the odd physical ℓ and direct chord cannot remove it. This gives a quantitative finite distinct radius, not a claim about arbitrary larger splits, other groupings, differential rank, or priority.
