# Opposite NN centered sign: full cubic branch and enlarged cancellation intervals

For the actual original opposite NN labels, with NN ears and N,N,D exterior in the calibrated γ=+ orientation:
* **(N,D,D,D,N,N), the negative-cubic branch, is strictly negative at every centered Gaussian width L/A>0.**
* **(N,N,N,N,D,N), the cancellation branch, is strictly negative for centered 0<L/A≤10⁻⁴ and for L/A≥3/50.** Its remaining centered gap (10⁻⁴,3/50) is not closed by the present certificate.

All are full actual marker amplitudes, not contrast, endpoints, or off-center assertions. The Fourier combinations are −E−2K and −E+2K respectively by the audited swapped ear and orientation in NN_RANK5_OPPOSITE_CHORD_FAR_COEFFICIENT.md.

## Directed angular positive and negative adverse bounds

In the swapped chart let β=P/α, c=|b|/α, G=β−c²=4R/α² and take v=w on the direct half and v=1/w on the reciprocal half. On each of the two paired Gaussian rays the normalized precision is a_σ=β+v²±2cv in direct coordinates and a_σ=1+βv²±2cv in reciprocal coordinates. The bare positive ray density without ear is √G/(π a_σ) in either chart from elementary Γ(1) radial integration; the direct NN ear is the nonnegative sum and reciprocal the nonnegative difference. The ratio of Wick weighted to bare for the same positive ear is l E[X²|weighted], where X is the radial coordinate in direct and v times radial coordinate in reciprocal.

For the adverse positive K cap in direct, use mandatory Wick fraction ≥8 lR/(α a_σ): under shape 1 the direct sum grows with the radius, so positive weighting increases its squared mean. For reciprocal positive K drop Wick. For adverse negative K in either half, g(radius)/radius is nonnegative decreasing (sum uses f_Λ(sX)/X and difference is an integral of decreasing f'_Λ). Comparison with the Γ(3/2) squared measure gives weighted radial mean ≤12 R/(α a_σ), so {Wick−bare}_+ is bounded by the bare upper times [12 lR vfac/(α a_σ)−1]_+, with vfac=1 in direct and v² in reciprocal. The shape law is positive, so these per-angle adverse comparisons can be placed before the known nonnegative exterior attenuation. Constant broad caps replace ill-conditioned or weaker angular boxes: pure bare ≤min(2,5α/(16√R)), pure Wick ≤ell min(2,5α/(8√R)), using the already proved contraction and ell=lα.

The ear upper used on direct rays is the smaller of 2, the linear Γ(1)/Γ(4) upper 5π/(16√a_σ), and
   (256/315)[3/11+8/(11√a_σ)].
For the last bound use F₁(x)=F₁(1) E[(1+(x−1)U)^−1/2], U~Beta(4,3/2), and upper-bound the convex function of U by its secant between 0 and 1. The two ear lengths sum exactly to 2, and EU=8/11. In reciprocal, cap the difference by v (established scalar bound), or use the derivative representation to upper bound it by
   (2048/3465) v a_σ / min(a_σ,(1−v)²)^(3/2),
when the denominator is positive: derivative in ear length s is F₁(1) E[a_σ U / ((1−U)s²+a_σ U)^(3/2)], integrate over length 2v. Finite angle boxes bound each factor outward with its proper endpoint. Upper H_d(w) for the exact normalized original centered exterior attenuation is computed from 16 positive exterior mass boxes with (1+X/256)^−256 upper on exponential, rounded upward; active lower uses the previous 32 exterior boxes and exact full active Jensen lower. Mixed 48×96 native boxes and 64 angle cells per half use the same analytical positive native phase upper. Verified IEEE outward arithmetic for angular geometry and BigInt scalar comparisons are in the first companion replay.

## Explicit middle cover

For each width interval, take the active lower at its left endpoint and adverse mixed upper at its right. Both are positive integrals with nondecreasing attenuation, so the bracket is uniform. Floors and ceilings in units 10^−6:

Cubic −E−2K (negative adverse K):
   [.007,.008] (4519,2126); [.008,.010] (5160,2173);
   [.010,.014] (6414,2268); [.014,.020] (8759,2415);
   [.020,.035] (11883,2769); [.035,.050] (18252,3047).
For d≥.05 use OPPOSITE_NN_CENTERED_MIDDLE_AND_BROAD.md.

Cancellation −E+2K (positive adverse K):
   [.060,.065] (26112,12867); [.065,.070] (27409,13301);
   [.070,.080] (28634,14114); [.080,.090] (30894,14863);
   [.090,.100] (32933,15556); [.100,.120] (34783,16797);
   [.120,.150] (38009,18361); [.150,.190] (41922,20035);
   [.190,.240] (45890,21656); [.240,.320] (49489,23524);
   [.320,.450] (53308,25429); [.450,.620] (56837,26836);
   [.620,.920] (59223,28064).
For d≥.92 use the separate one-sided broad comparison. Each displayed lower exceeds twice the adverse upper strictly.

## Close the cubic narrow range and expand the cancellation narrow range

For direct w≤1/5, the second standalone replay certifies uniform adverse positive K ratio density <.01922 and adverse negative density <.00644. For this simple check let a_min=β−2c/5 and a_max=β+2c/5+1/25. Use bare sum ≤2√G/(π a_min), the two direct ear caps above, plus (1−2(β−1)/a_max)_+ for the positive side or (3(β−1)/a_min−1)_+ for the negative. The corresponding universal fallback 2 or 8 per native box covers t=0 endpoints since √G≤√β, a_min≥.6β, and linear ear yields bare upper <1.35/β before the adverse multiplier. Combine with active direct lower (10/189)(1−w²/2)>.05185. Hence f(w)<−.0389 on this range for the cubic branch, and f(w)<−.0134 on this range for the cancellation branch.

Although NN inverse-first mass diverges at the pin, the **Gaussian-attenuated** inverse representation is valid for each d>0: factor (√π/4)d from the physical amplitude; remaining integral is ∫ f(w)G_d(w)dw/w with G_d(w)=E[p_tent(d|Z|/w)], Z~N(0,1/2). Absolute Fubini follows from G_d(w)≤(5/(12√π))(w/d) (the exterior tent mass integral), together with finite absolute ratio mass. For the negative direct component, convex tent Jensen gives G_d(w)≥p_tent(3d/(5w)). Put r=1/5, a=3d/5. If 2a<r then
   ∫₀^r p_tent(a/w)dw/w = log(r/(2a))−5/4+3a/r−a²/r²
                           ≥ log(r/(2a))−5/4.
For the positive remainder w≥r, use the first replay's directed unattenuated negative adverse mixed total <.00513, so the cubic normalized remainder is ≤2(.00513)/r=.0513. At d≤.007, r/(2a)≥500/21>e³, hence the negative direct term exceeds .0389(3−5/4)>.0513 in magnitude. This joins the first middle interval.

For the cancellation branch the same first replay bounds the positive adverse mixed **inverse** integral restricted to w≥r by .03951. It uses the exact same angular cap with test weight 1/w times the indicator w≥r, and global per-shape fallback 5 times the unweighted bare cap. For a direct angle box straddling r take the inverse weight at max(lower endpoint,r); in reciprocal use v at its upper endpoint. Thus the normalized remainder is <.07902. At d≤10^−4, r/(2a)≥5000/3 and log(5000/3)>29/4 (use e<11/4 and the exact checked rational (11/4)^29<(5000/3)^4); in particular the log is >29/4. The direct negative magnitude exceeds .0134(29/4−5/4)=.0804>.07902. This proves the stated widened actual narrow range without treating an inverse divergence as a finite moment. The two attached private replays verify every inequality; no GitHub writes were made.