# N4 intermediate-aspect critical-root theorem

For the actual signed N4 fixed-aspect family q=φ/θ, c=cosθ, 0<q,c<1, there exists either an actual non-simple zero F=F_c=0, or a simple-root branch c=c(q) with a strict, possibly degenerate local maximum in c. In the second case F=F_q=0, F_c≠0. This is a genuine intermediate obstruction to monotone simple continuation; it is not a claimed change in total root count.

## Exact low-root curvature

Use the original signed curvature reduction from [the exact skew-curvature reduction](N4_ACTUAL_SKEW_CURVATURE.md). In the divided positive group normalization, (9J₅−J₃)_{φφ} at φ=0 is the sum of three ordinary semicircle finite-part charts with g(v)=v^−1/2(1+v)^p P(v):
- s=1: p=−5/2, P=3/4.
- s=2: p=−1/2, P=−27/4+(3c−54)v−66v².
- s=3: p=3/2, P=45v(6v−c).

The low symmetric root is contained in [.145289,.145293] by the exact earlier localization. The new checker exhausts that strip by five equispaced c-nodes and degree-four interpolation. At point nodes it uses the already audited positive degree-16 integration rule, near-one Gauss series, and exact Taylor convolution of each extra polynomial. Middle and far use 192 panels, and the inner uses fourteen dyadic rings split into 24 panels each, keeping the first [0,2^−14] cell as a direct interval. The even normalized inner residual retains 26 terms and an outward geometric Cauchy tail.

For audit, on the inner integration disks the normalized g weight times P has modulus <100 on the radius-3/4 generating circle; the divided even residual is bounded by 4000 on |x/c|≤5/8. The middle t-disk radius is 1/16, where |x|>1/16, the canceled endpoint factor has no singularity, the polynomial and regular g terms are bounded by 10^4, and the semicircle factor is <4. The far t-disk radius is 1/20, with |w|<8, Re(1+d²w²)>.87; its regular g term is <3·10^6, its subtraction polynomial <2·10^8, and its semicircle factor <600. These estimates bound all three chart integrands by 10^13 and justify the additive panel error 8·10^13[(1/12)^17+(8/192)^17+(10/192)^17], including the outside factor two. Point kernel and coefficient uncertainties are propagated separately.

For c interpolation use the complex disk |c−.145291|≤.01 and |curvature|<10^14. Here Re c²>0, |c|^−1<8, Re d²>.97 and Re(c^−2−1)>0. The same fixed-chart integrals are holomorphic; the normalized generating bound 100 gives each coefficient ≤100(4/3)^j. The inner and middle integrands are below 10^12; in far the above g and polynomial bounds with semicircle factor <600 also give <10^12, and each explicit correction is <10^8. These prove the stated loose complex magnitude. The degree-four Taylor tail is ≤10^14(1/5000)^5/(1−1/5000). The directed Lebesgue upper numerator is 175610917098162870207501041665/2^96, and the maximum node deviation from −.081 has upper numerator 2460423879301737743630094387/2^96. Thus the whole-strip curvature upper is −955742518819628480963883068/2^96<0.

## Why an intermediate critical point is unavoidable

F is even in q at 0 by reflection and direct-label exchange. At either symmetric simple root its nearby branch satisfies
c_*''(0)=−(arccos c_*)² F_{φφ}(c_*,0)/F_c(c_*,0).
For the low root F_{φφ}<0 by the new checker and F_c>0; for the high root the old curvature is positive and F_c<0. Thus both actual small positive q branches have c'(q)>0. The complete small-aspect census excludes other zeros there.

The near-unit low root from [the near-unit normal variation theorem](N4_BOUNDARY_NORMAL_VARIATION_AND_WIDER_ASPECT.md) is simple and has dc/dq<0 by the exact beta normal derivative, because F_q>0 and F_w>0 with w=2c²−1. Choose q₀>0 sufficiently small that the only roots at q₀ both have positive slope; choose q₁<1 sufficiently near one that the known low branch at q₁ has negative slope. The compact thin theorem supplies common negative sign sufficiently near c=1 on [q₀,q₁], because q±1 stays in a compact separated, nonzero opposite-sign knot patch.

If a non-simple zero occurs at an intermediate aspect, the first alternative holds. Otherwise continue that near-unit low root backwards as a simple analytic graph. If its derivative never becomes positive, c(q) is nonincreasing as a function of q, so backward c remains above its starting positive value at q₁. The uniform thin sign keeps it away from c=1. Its monotone limit at any finite left endpoint above q₀ is therefore an interior zero, where the implicit-function theorem extends it. It must then reach q₀, contradicting the two strictly positive slopes there. Hence the branch has positive slope somewhere earlier than q₁. An analytic derivative changing from positive to negative supplies a strict local maximum, possibly degenerate. The argument does not need uniform control of the left endpoint at all intermediate aspects, because a nonincreasing backward-continued branch cannot escape there.

At a candidate fixed-q double root, the determinant of (F,F_c) with columns (c,q) is −F_q F_cc. Nonzero would certify an ordinary fold. At a simple stationary root the determinant of (F,F_q) is F_c F_qq. This proof establishes neither determinant is nonzero, and it does not locate the event or classify its higher half-power coefficient.

## Standalone directed low-curvature checker

ASCII LF, no final newline. SHA-256 `d84ae782396463d36b9359547107ff9686d2b456d753b534f2d635de8228b522`, 11333 bytes. Only a non-ASCII explanatory comment was normalized after the run, not the arithmetic.
See [`check_N4_intermediate_low_curvature.cjs`](check_N4_intermediate_low_curvature.cjs).

The additional low-root interval checker passed independent cold replay, including exact sign on the full strip. At intermediate aspect the conclusion is a dichotomy, not a located switch or global root count.
