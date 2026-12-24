# Complete negative lower N4 atlas by the Cartesian endpoint evaluator

Use the actual symmetric two-direct-pin N4 triangle and the original unnormalized scalar F=9J₅−J₃. The fixed positive group measure is π/8, so the sign agrees with the earlier divided scalar f. In [the Cartesian endpoint proof](N4_CARTESIAN_ANALYTIC_ENDPOINT.md) we proved holomorphy on |c|≤1/5, magnitude <10^7 there, and the moving-edge beta-tail formula. Here that formula is evaluated directly and rigorously for c∈[0,1/8].

## Exact local reduction and finite arithmetic

Set a=3/16, e=(1−c)/(1+c), X=a t, λ=c/a, D=e Q(t), and Q(t)=1+2at+(1+1/e)a²t². The Cartesian local split is X∈[−a,c]. Let w=a²t²/(eQ), so log w=2 log|t|+2 log a−log D. Use the same exact Gauss series
πH₁=4−Σ_(ℓ≥1) q_(ℓ−1)w^ℓ(d_(ℓ−1)−log w+1/ℓ)/ℓ,
πwH₁′=Σ_(ℓ≥1)q_(ℓ−1)w^ℓ(d_(ℓ−1)−log w),
and πH₂=[(2+w)πH₁+2(1−w)πwH₁′]/3. Group the analytic and log|t| coefficient series and multiply by (1+at)^2 Q(t)^−1/2. The two scalar coefficient sequences for J_(2s+1) are thus analytic power series A_s(t) and B_s(t) multiplying |t|^−2s and |t|^−2s log|t|, respectively (the raw B_s starts in degree 2s). The physical prefactor converting this local integral back to the original J is √a a^(−2s)/[8(1+c)^(5/2)√e]. No group renormalization is slipped into that conversion.

Compute Q^p by coefficient recurrence (k+1)v_(k+1)=(p−k)(2a)v_k+(2p−k+1)(1+1/e)a²v_(k−1). Compute log Q by its derivative Q′/Q. The degree-86 product is exact modulo t^87; since w begins with t², only 43 Gauss summands can enter it. For each monomial coefficient apply minus the tail from the fixed left region X<−a, because the full-line beta term vanishes as proved in the endpoint note. In scaled coordinates its value is
−(-1)^j Σ_(n≥0) b_n λ^n/(n−z−j−1/2),
with b_n=(-1)^n binomial(2n,n)/4^n. Set z=−2s for A_s. For B_s shift degree down by 2s and apply the z derivative at z=0, which squares the denominator. This also makes exact evaluation at c=0 legal; no small-c extrapolation is needed.

## Bounds for local and outer arithmetic

For c∈[0,.125] and |X|≤1/3, e≥7/9 and |X²/(e(1+X)^2)|≤9/28<.322. Therefore |w|<.48 and the indicated analytic log D has modulus <1.5 by the log-factorization estimates. The analytic constant part of d_n−log w has modulus <7 (use |d_n|<2 and |log D−2 log a|<5). From q_n≤2(n+1) and the geometric sums of |w|^ℓ and ℓ|w|^ℓ, the raw analytic Gauss parts have magnitude <19 for πH₁ and <25 for πwH₁′; their raw log|t| parts have magnitude <4 and <8 respectively. Using the contiguous identity and |(1+X)^2 Q^−1/2|<13/4, the final A_s and B_s magnitudes are bounded by 150 and 40 on |t|=16/9. Thus the Taylor coefficient tails carry factor (9/16)^87/(1−9/16). In the moving-edge sum λ≤2/3 and every denominator is a nonzero half-integer, so tails after n=108 are bounded by 6(2/3)^109 and 12(2/3)^109 for the value and log derivative. Combining geometric coefficient sums and the physical prefactor (<60) makes total local truncation error <10^(−11). Directed dyadic arithmetic covers rounding separately.

On the outer interval X=-1+(1−a)u, u∈[0,1], use the same positive rational degree-16 panel rule and direct H_s Gauss evaluation. For each complex disk |u−u_mid|≤1/25, |Im X|≤.0325 and |Re X|≥.155. The original y beta integrand has Re[X²+e(1+X)^2v²]>.02 for v∈[-1,1]; in particular this follows from Re X²≥.155²−.0325² and Re[e(1+X)^2]≥−.0325². Also Re(c−X)≥.155. These give a very loose 10^6 analytic majorant of the complete outer chart integrand for s=1,2, including Jacobian and normalization. Thus the chosen 80 panels have rigorous additive quadrature error at most 8·10^6[25/(2·80)]^17, in addition to the interval kernel evaluation at each node. Corner points include fixed X=−1 at which (1+X)^2=0 and the same holomorphy bound applies.

## Certified parameter patches

The four parameter patches are [0,.035], [.035,.070], [.070,.100], [.100,.125]. For each, the same 19 symmetric rational parameter nodes and Cauchy interpolation as the high bridge are used, with normalized complex circle radius 2. All their circles lie within |c|≤1/5, so the existing magnitude bound 10^7 applies. The secant comparison is for −F. Before checking parameter signs, the checker verifies overlap at c=0 with the previous independent open-antipodal enclosure, and at c=.125 with the previous exact semicircle enclosure after restoring π/8. This cross-check independently tests both normalization and the powered/log tail signs.

Directed denominator is 2^96 = 79228162514264337593543950336. The strict lower numerators for −F are, in patch order,
3008184321354560226833617882,
1959481669031698169690505986,
1136531615381785880664248572,
491362719433047134967969154.
The common Lebesgue upper numerator is 226800055052502750319694006489 and contour-remainder upper numerator 41262454548673333334. Node residual upper numerators are 13569826618445481572053684, 11662137806309122150637717, 7486527620806179307639598 and 4664225238023391451404584.

Cross-check original-normalization F(0) has interval numerators [−4201089392199788527304649188,−4200839375425841909350801358], and F(.125) has [−504839669410163459530875169,−504589652932187780035692269]. Both overlap the matching previous certificate, as required by the checker.

All four strict guards passed. Thus F<0 on [0,.125], and by the adjacent exact interval through .145 below, f<0 on [0,.145]. The earlier compact census gives exactly two regular symmetric zeros on [0,.902]. The only unclassified interval for a full symmetric census is now the high-c side from .902 to the already certified thin endpoint. This statement is confined to the symmetric actual branch. No full angular-chamber result is implied.

## Reproduce

Run `node check_N4_cartesian_lower_negative.cjs` and `node check_N4_negative_before_low_root.cjs`. The cold runs rechecked all signs and both normalization overlaps. The earlier roots are supplied by the [compact two-root census](N4_SYMMETRIC_COMPACT_TWO_ROOT_CENSUS.md).

# Exact negative N4 bridge immediately left of the lower root

In the same normalized actual symmetric N4 scalar f=9J₅−J₃, f<0 on [.125,.145]. This certifies a negative interval adjoining the known simple low root bracket and extends the exact two-root count to [.125,.902]. It does not cover the intermediate gap between the small endpoint guard and .125, or the exterior high-c gap.

Use the analytic-log inner integration, real-point remainder and exact dyadic sample rules from ht_n4_low_root_bridge_and_two_root_compact_census.md. In particular every real point used is ≥1/8, so the degree-60 inner error and the 10^8 middle/far quadrature disk bounds are unchanged. Use 88 panels per middle/far segment. Apply the identical 19-node Cauchy interpolation and secant residual bound to the negative scalar −f. On c disks of radius twice each panel length, the new minimum Re c is .11, and |c|≤.16, |arg c|≤arcsin(.02/.13). The c-plane holomorphy/majorant from the earlier low bridge is unaffected: one may use |c|^-1<10, Re d²>.97, Re(c^−2−1)>0 and |x|≥.055 on the middle chart, keeping all coarse chart bounds and |f|<2·10^12. No derivative or sign transfer is based on sampled values alone.

The strict lower numerators for −f over 2^96 are:
- [.125,.135] 631602406905938155972986877.
- [.135,.142] 193990639549534856162823032.
- [.142,.145] 9198945665951077045603766.
Node residual upper numerators are 1771559107268100861221570, 866837995214407912702208 and 202600597095018859598320, respectively; common Cauchy upper numerator is 8252490909734666666666667. This run used a positivity fail condition and completed.

Exact standalone Node checker SHA-256 `4c07de57385c9741143552bd836df4996b598da10e3ac5b17076d19a040c88dd`, 14200 ASCII bytes, LF separators and no final newline:
