# Complete cube-slice neutral coordinates for the actual fixed-source HT graph

In the exact positive-width chart for the strict even-path fixed-source family (b4bf922), use q_i=g_i/(g_i+t_i)∈(0,1), v=Σq_i. At fixed b,v the actual signed old and mixed source factor depends on q only via Λ=ξ₀+v/g₀. The chart's q-fibre measure is flat in the first m−1 q coordinates after eliminating the last via v; equivalently it is the full cube measure ∏dq_i pushed to the sum. The restricted formulas below keep every orientation and sign in the remaining factors. The original absolute-Fubini bound applies after inserting any bounded indicator. A computed fraction is a multiplier of the signed amplitude, not a probabilistic description of the whole signed integral.

## Disjoint pairs

For each selected disjoint pair let S=q_a+q_b and h(S)=min(S,2−S). Then D=(q_a−q_b)/h(S) lies in (−1,1) and
  (q_a,q_b)=((S+hD)/2,(S−hD)/2),
  |∂(q_a,q_b)/∂(S,D)|=h(S)/2.
This holds on each side of the null wall S=1. Any coordinate ordering sign is accounted for by the positive density Jacobian; the original graph orientation is unchanged. The sum v depends on the selected S values and unmatched q's only. Therefore the selected D variables are independent normalized uniforms on (−1,1), conditional on every grouped sum, every other chart variable, and the earlier independent u-simplex shape variables. Simultaneous conditions D_j≥τ_j with −1≤τ_j≤1 multiply the actual signed graph integral by ∏(1−τ_j)/2, including at fixed old active widths. The inequalities are in the original split ratios, and no adjustment of the physical source occurs.

## General block and all cube-slice degrees of freedom

Group q in disjoint blocks and fix their sums. For a block of size n define B_n(s) as the density of the sum of n uniform (0,1) coordinates: B_1=1 on (0,1), zero outside, and for n≥2,
  B_n(s)=1/(n−1)! Σ_(j=0)^n (−1)^j binom(n,j)(s−j)_+^(n−1).
Inclusion–exclusion on the orthant simplex, or convolution with B_1, proves the formula. It is continuous and strictly positive in (0,n) for n≥2 since the convolution integrates a positive function over a nonempty interval.

For n remaining coordinates with remaining sum s∈(0,n), the next coordinate x has support (L,U)=(max(0,s−n+1),min(1,s)) and conditional density B_(n−1)(s−x)/B_n(s). Define its exact neutral coordinate
  τ = [∫_L^x B_(n−1)(s−u)du]/B_n(s).
The numerator is explicit piecewise polynomial in s,x, and τ increases strictly from 0 to 1. Substitute recursively after updating s to s−x and n to n−1. Conditional densities telescope by convolution, yielding flat product dτ_1···dτ_(n−1), independent of s. The map is triangular and invertible at every interior point except inessential knot charts; the last original coordinate is fixed by the sum. This also follows by repeated ordinary Fubini identities and therefore never requires a global choice of sign of a differential wedge. Applied separately to disjoint blocks, it peels all internal block dimensions while preserving the analytically indispensable sums. Taking a single block of size m peels every q direction except v itself. Any measurable joint cut expressed in the equalized τ-variables alone therefore multiplies the exact signed graph by its Lebesgue volume in the unit cube. Block permutation chambers similarly acquire fractions 1/n! by exchange symmetry.

## A genuinely non-neutral cut

For any 0<a<1, an original cut q_i≤a without the sum-dependent normalization is not neutral over the sum v: its conditional share is one for v<a, and zero for v>m−1+a. Both are open intervals of positive cube-sum measure. At intermediate v its exact weight is ∫_0^a B_(m−1)(v−x)dx divided by B_m(v). Thus geometry does not let one remove the cut from the Λ-dependent signed integral as a fixed fraction. This statement concerns the retained source-dependent integrand; it does not claim an accidental factor equality cannot occur at a specific fully integrated source.
