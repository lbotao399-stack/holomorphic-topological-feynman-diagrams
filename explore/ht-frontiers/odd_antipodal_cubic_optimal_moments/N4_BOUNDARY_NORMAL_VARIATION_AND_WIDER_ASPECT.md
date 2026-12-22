# Exact boundary normal derivative and wider near-unit-aspect N4 continuation

The q=1 inward boundary prescription, original radial normalization, compact root certificates and joint boundary holomorphy all refer to [the antipodal boundary](N4_UNIT_ASPECT_ANTIPODAL_BOUNDARY_AND_ROOT.md) and [the two compact roots](N4_LARGE_ASPECT_TWO_COMPACT_ROOTS.md). This addendum enlarges the certified inward aspect interval from 1−2^−84≤q<1 to 1−2^−47≤q<1, using the actual signed first shape derivative, not only a generic Cauchy bound. There remains no claim of the total count outside the two certified compact root brackets.

## Normal derivative by adjacent beta shapes

In near-diameter coordinates let its displacement be η, tangent half-length d=√(1−η²), third pin (a,b)=(sin α,cos α), and third share t. Use the original simplex coordinates (t,v), where the tangent difference of the two diameter shares is tv. The physical Cartesian center is
X=η(1−t)+at, Y=t(b+dv).
The measure is the same (1/2)t^(3/2)√[(1−(1−v)t)/(1−(1+v)t)] dt dv independent of these angles. At η=0, d′=0 and
∂_η[(X²+Y²)^−L/2]=−L a t^(−L−1)(1−t)[1+v²+2bv]^−(L+2)/2.
For Re L sufficiently small, differentiation of the original fixed-simplex integral and limit to η=0 from the physical side are allowed by absolute domination. One can take Re L<−1, so the kernel and its first derivative are continuous even at the zero. The equality then extends in L by the same radial analytic continuation; near the integer targets the one-sided half-edge exponents and the analytic interior densities ensure regular evaluation. The joint local construction in the preceding note also makes ∂_η here the derivative of the actual analytic inward branch.

To state exact formulas let J_(K,H) denote the q=1 beta cut with t power t^−K and angular power [1+v²+2bv]^−H/2, all other factors unchanged. The ordinary radial J_L at q=1 is J_(L,L). Then
∂_η J_L=−L a[J_(L+1,L+2)−J_(L,L+2)].
Write P_(K,±) for the two beta series with λ=5/2−K, as in the boundary note but now allowing both even and odd K. With A=2u²−1, D_±=(1±b)+(1∓b)A², one has exactly
J_(K,H)/(2√2π)=2^((H−3)/2)∫₀¹ u^(2(H−K)+2) Σ_± P_(K,±)(A) D_±^(−H/2) du.
The factor follows from the same b-ray substitution, with radial factor (1+|v|)^(K−5/2) and angular factor (1+|v|)^−H. Hence changing K by one changes a known u² power, not a new numerical fit.

For even K=4,6,8 the positive-ray first (degree, coefficient) are (2,−1/8), (4,−5/128), (6,−21/1024), and the negative-ray first are (1,−1/2), (3,−5/16), (5,−63/256). More uniformly j₀=K−2 for the positive ray and K−3 for the negative ray for every K=3,…,8. The consecutive coefficient ratio remains (j±1/2)(j+λ)/[(j+1)(j+λ+β)], with numerator shift −1/2 and β=1/2 on positive rays, numerator shift +1/2 and β=3/2 on negative rays. For j≥6 its absolute value is at most (j/(j+1))². After cross multiplication the differences for the two rays are respectively [(1−λ)j+λ]/2 and −(1+3λ)j/2−λ/2, both positive. These are exact sign checks; summing the first six coefficients and the tail upper 6|p₆| gives absolute coefficient sum <8 for every row, as checked in the supplemental short replay (indeed all sums are below 1.4). Therefore |P_(K,±)(A)|≤8|A|^(K−3) for real |A|≤1.

At fixed original w=cos(2θ), in the actual q variation, η_q=θ/2 and b_q=−aθ/2 at q=1. Thus for every L,
∂_q J_L=(aθ/2)[∂_η J_L/a−∂_w J_L(w,1)],
and the same holds for F and G. The explicitly computable sign of the bracket controls directional root motion. In particular, writing K_F=∂_ηF/a−∂_wF, the thinned beta formula gives the following checker for K_F after dividing by 2√2π: for each sign separately use the numerator
6u² D(P₄−u²P₃)−180u²(P₆−u²P₅) − sign·(1−A²)[(3/2)P₃D−45P₅],
divided by D^(7/2), and integrate both with weight u² du. These signs follow from F=9J₅−J₃ and D_±,w=±(1−A²).

## Quantitative continuation gain

On the complex |w−w_*|≤r=2^−12 disks at all w_*∈[−.952,.75], Re D_±≥1/32+A² for real A. The factors |A|^(K−3) above allow every normal derivative and tangential w derivative term to be bounded by a constant times (1/32)^−5/2 even when H=L+2=9: apply |A|^(L−3)≤|D|^((L−3)/2) before bounding the denominator. In normalized units, direct bounds are
|∂_η J_L/a|≤32 L 2^((L−1)/2)32^(5/2),
|∂_w J_L|≤8 L 2^((L−3)/2)32^(5/2).
Use |aθ/2|<2 on these w disks and 2√2π<9 to restore the original scale. It follows that |F_q(w,1)|<2^30 and |G_q(w,1)|<2^35 uniformly on the full complex w disks. This improves over applying the prior huge bound directly to the first derivative in q. Cauchy in w gives the mixed bound |F_(wq)(w_*,1)|<2^42.

For |q−1|≤2^−47 write t=|q−1|/r≤2^−35 and use the prior uniform magnitude M=2^56 on the w,q polydisk. The value Taylor error after the first q derivative is at most M t²/(1−t)<2^−13, and the corresponding w-derivative Taylor error is at most M t²/[r(1−t)]<.251. The explicit first-order value terms are bounded by 2^−17 for F and 2^−12 for G; the first-order mixed derivative term is below 2^−5. These errors are smaller than the original strict F endpoint margins (>2^−11), the F derivative margins (>1/2), and G negativity margins (>1) in the previous two-bracket certificate. Thus both compact simple roots and their first ε^(3/2) powers persist throughout the claimed wider aspect interval. This argument does not assert anything about other roots.

## Exact directional signs at the two large-aspect roots

The normalized K_F lower numerator is 870216891691194306000454682/2^96 throughout the high bracket [.630,.660]; throughout low [−.952,−.930] it is 2126802728753222437375195130/2^96 after finer subdividing. This uses actual boundary normal and tangential terms combined before division as above. The positive factor aθ/2 then gives F_q>0 on both brackets at q=1. Since F_w is positive on the low bracket and negative on the high bracket, the analytic low-root branch has dc/dq<0 at q=1, whereas the high-root branch has dc/dq>0. These strict signs persist qualitatively entering q<1 sufficiently near one; they do not imply all branches are monotone at intermediate q.

## Exact standalone checkers

ASCII LF with no final newline. The short coefficient bounds and the two directed normal directional-positive runs are separate. Explicit positivity guards were added after the original computations without modifying the arithmetic.

### Beta coefficient majorant

SHA-256 `c24796b0c8d9ac02ae4857eacac7330db61aa48d0cb83d527fc12bb7b5c79b53`, 1438 bytes.

See [`check_N4_boundary_beta_coefficients.cjs`](check_N4_boundary_beta_coefficients.cjs).

### High boundary normal directional sign

SHA-256 `e87d002fe601c3888aee5bc171bd88b4e933d007167bf10d0242431138ceda61`, 2824 bytes.

See [`check_N4_boundary_normal_high.cjs`](check_N4_boundary_normal_high.cjs).

### Low boundary normal directional sign

SHA-256 `fcfbf6593197568a1576e90c2d489b4d5f3c3190287ae62588e710e573e116c5`, 2828 bytes.

See [`check_N4_boundary_normal_low.cjs`](check_N4_boundary_normal_low.cjs).

All three exact Node scripts passed independent cold replay. The two-root statement is one root in each specified compact bracket only.
