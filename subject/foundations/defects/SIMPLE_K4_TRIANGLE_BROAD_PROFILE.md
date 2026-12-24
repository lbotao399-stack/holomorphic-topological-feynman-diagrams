# An exact noncollapsed simple-graph profile switch at fixed holomorphic source

**Later exact result.** For this particular graph, [the full cutoff-removed finite-width response](SIMPLE_PROFILE_EXACT_FINITE_WIDTH.md) equals the localized kernel for every core width below the anchor height. The bounds below remain valid but are not the strongest result for this topology; the exact theorem does not apply at finite Schwinger cutoffs.

Take a simple graph with detached low candidate K4 on 0,1,2,3, one further integrated site u, and one fixed root r at real height A>0. In edge order (01,02,03,12,13,23,r u,u0,r0) choose the fixed physical labels

    (D,D,N,D,D,N,N,N,N).

Use hol divergences (0,1,0,0,0) at sites (0,1,2,3,u); the root accounts for compensating divergence −1. Fix four even continuous core profiles of sup norm at most one, value one at zero, and support [-δ,δ]. The additional site u has a **fixed unshrunk** even continuous profile g, bounded by one, not necessarily compact or of bounded variation. Then the complete physical inward lower-chain limit as δ↓0, after the joint Schwinger cutoff removal at each fixed δ, is exactly

    K_loc[g] = ε · (A/12) ∫_0^∞ [g(A+y)−g(y)]/(A+y)^2 dy,

where ε is one fixed orientation sign. In particular site u does not collapse in the surviving term, and this is an exact broad-profile functional, not evaluation at its value at zero. A fixed same-source same-label broad-profile sign switch persists at positive finite core width below.

## Isolation and factorization of the proper prefix

The stated physical labels meet all even-profile vertex parity constraints. Choose direct tree on r→u→0 and the three old star edges from site 0. Any surviving low set without a free core coordinate must contain all four narrow sites in a connected detached unbalanced low component: compatible rooted collision forces height ±A, detached balanced components retain free translations, and distinct edge components are killed by the signed matroid join criterion. In the narrow limit charts with a free core coordinate are suppressed by the high Gaussian pivot comparison. If this connected detached low component also contained u, its signed degree requirement would be eight edges (five vertices), but only the six K4 edges and u0 are available without touching r. Thus the only possible surviving low set is exactly the old K4. Balanced old K4 images still retain free translation and are suppressed. A full total-collapse term involving the root cannot place these narrow sites at zero.

Both high contacts to the old K4 meet site 0. As a result its effective **local hol** source at 0 is the fixed negative of the sum of its other local sources, namely −1, independent of high-time division; the local K4 source is (-1,+1,0,0). The remaining hol quotient has one free vertex u with zero source and a second free quotient site for the collapsed K4 with total source +1, relative to the root. In the real direction the latter quotient site is pinned at zero by the detached unbalanced collision, so u is the sole surviving high real coordinate.

The old physical K4 local coefficient is the exact named value of magnitude 1/6. The old normalization consumes six edges and four real normals; the outer quotient has three high edges and one real coordinate. The real time-slot counts 2 and 2 add to the global count 4, i.e. this rooted contraction has **no shared integrated-coordinate gluing correction**. The low-support and high quotient hol cycles split in the affine compact chart, giving the usual block Gram and angular limit with one constant orientation. The remaining high chord r0 in tree gauge is N; its two signed images have identical residual because the collapsed endpoint has height zero. Summing them supplies exactly a factor two. The high residual on the path u0 is likewise evaluated at that zero endpoint. The physical complete localized value is therefore the product of the old physical 1/6, this high image factor two, and the outer scalar described next, up to orientation.

## Exact high-time integration, with one broad real profile

On the passive high path r→u→0 write s for its total time, and c for the direct high r→0 time. After ordinary hol passive contraction, the one quotient hol form is d[c/(s+c)], up to orientation and the unit quotient source. Its ds coefficient in magnitude is c/(s+c)^2, since the high direct real heat row already supplies dc. That real row in closed surrogate normalization is (A/(2sqrtπ)) c^(-3/2) exp(−A²/c) dc up to orientation. The complete-split passive-ear kernel with endpoints A,0 supplies (1/4) ∫ erfc(D(w)/sqrt s) dg(w), where D(w)=|A−w|+|w|, for bounded BV g. Restore the original high real time factor 2². Thus each Stieltjes coefficient has magnitude

    (A/(2sqrtπ)) ∫_{s,c>0}
       [c/(s+c)^2] c^(-3/2) exp(−A²/c) erfc(D/sqrt s) ds dc.

Put s=c t and z=A/sqrt c. The c integral becomes

    (1/sqrtπ) ∫_0∞ exp(−z²) erfc[D z/(A sqrt t)] dz
       = (1/π) atan(A sqrt t/D).

The equality follows by differentiating with respect to the coefficient in erfc and integrating the elementary Gaussian derivative, with the value at zero fixed. Then the t integral with weight (1+t)^−2 equals A/[2(A+D)], by t=x/(1−x) and one integration by parts (the same elementary arctangent identity as in the odd ear). The scalar is thus ±(1/2)∫ [A/(A+|A−w|+|w|)] dg(w). This complete high integration is justified by the positive scalar bound before exchanging BV measure and times.

Integrate by parts on real w and use evenness of g. The high scalar becomes, up to its constant sign,

    (A/4) ∫_0∞ [g(A+y)−g(y)]/(A+y)^2 dy.

This formula extends to any bounded continuous even g. For example approximate g pointwise by uniformly bounded smooth cutoffs. The original paired real angular moment satisfies |M_g|≤||g||∞ ∫|y| exp(−y²)dy, regardless of split, and the remaining high-time bound is integrable: ∫_0∞ c ds/(s+c)^2=1 and the anchor Gaussian c^(-3/2) exp(−A²/c) is integrable. Dominated convergence gives equality on both the direct high calculation and the displayed profile-shift integral. Multiplying outer 1/4 by low 1/6 and high image factor two yields the stated 1/12.

## Exact support dependence and finite-width profile switch

For g_L(x)=max(1−|x|/L,0), r=L/A, the localized magnitude is exactly

    (1/12)[1−log(1+r)/r],                       0<r≤1,
    (1/(12r))[1−log(1+1/r)],                  r≥1.

This follows either by splitting the shift kernel at A,L or directly integrating its Stieltjes derivative. The first branch is strictly increasing. On the second branch the derivative sign is log(1+1/r)−r/(1+r), strictly decreasing from positive to negative. Thus the unique optimal support ratio is W(1)/(1−W(1)) where W(1) is the positive solution of x e^x=1. The formula concerns the localized core limit but uses an exact finite broad support L, never a shrinking u profile. More generally every nonconstant monotone decreasing even g has strict sign, since its shift difference is nonpositive and nonzero on a set of positive measure.

For an actual fixed-source same-label switch take

    g_τ(x)=1/2+τ[max(1−|x|/A,0)−1/2],       −1≤τ≤1.

These broad continuous profiles are nonnegative and bounded by one. At any fixed positive core width the full amplitude is affine in τ by multilinearity in exactly one actual profile. Its exact localized slope has magnitude (1−log 2)/12>1/40, and its localized intercept is zero. The affine-marker clipping/column bound from SPARSE_MARKER_FRACTIONAL_WIDTH.md applies uniformly to every other prefix: pick one free narrow core coordinate, condition its high pivot Gaussian, and all broad profile sup norms are one. At E=9,n=5,h=4, fractional q=20 gives B=323,H=36288,C_θ<10^59. For 0<δ/A≤10^-72 the width error is <10^-9, independent of τ or broad support scale. Hence the actual physical amplitude has strict opposite signs at τ=±1 and a unique simple zero |τ_δ|<4·10^-8; exact τ=0 cancellation is asserted only for the localized limit. The old core profiles remain fixed throughout the switch. This is a genuinely simple graph with a noncollapsed high site and actual broad fixed-profile dependence, separate from the doubled-tree multigraphs and from any projective normalized-coordinate BV mark.

The exact checker check_simple_k4_triangle_broad_profile.py verifies global parity, the support optimum derivative, column constants and finite-width root margin.
