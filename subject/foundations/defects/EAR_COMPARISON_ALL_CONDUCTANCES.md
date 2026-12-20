# Strict ear image comparison with all conductances integrated

Retain the old singly reflected 01 reference K4 core with its passive attached ear and reference endpoint source. Compare its two ear image channels in a complete low projective term. There is an explicit bounded noncentered BV mark for which the difference has a strict sign even after **all** conductance integrals, including c>2C/3 and the remaining deleted core, in the fixed projective section below. This is a signed reference-core angular/local-mark result, not a full physical sum over all old core images and not a statement about fixed profiles on a site already collapsed to zero.

## Integrate a,c exactly for a linear prototype

Use the deleted-core gauge B+D0=1, B=b+d, D0=c_old+e. Denote its ordinary endpoint effective conductance by C>0, the old reflected parallel conductance by a, and the effective ear conductance by c (distinct from c_old). All factors in the fixed reference-core reduction common to the compared images can be chosen positive; suppress one constant global orientation. For a mark f use the erfc kernel of PASSIVE_EAR_ERFC_REPLACEMENT.md without its constant 1/4. Under the normalized real endpoint Gaussian μ_{a,C}, the sum and difference S=x+y and Δ=x−y are independent with weights exp(−a S²−C Δ²). The reference determinant covariance conditioned on endpoints is independent of their values. The remaining natural a,c weight at fixed deleted core is C³ da dc/(a+C+c)^5, as in DETACHED_ODD_EAR_EXACT_PERIOD.md. For clean constants multiply this comparison by √π; this is another common positive normalization only.

For the prototype f(x)=x, df=dw. Its erfc kernel integrates exactly:

    ∫_R erfc[√c(|x−w|+|σ y−w|)] dw
       = e^(−c(x−σ y)²)/sqrt(π c).

Indeed with d=|x−σ y|, the interval between endpoints contributes d erfc(d√c), and the two exterior rays contribute ∫_d^∞ erfc(z√c)dz, whose boundary primitive cancels the first term. In the scaled C=1 variables the normalized direct-minus-reflected endpoint expectation is therefore c^(-1/2)[1/sqrt(1+c)−sqrt(a/(a+c))]. Integrate all a,c with weight (a+1+c)^-5. The first term equals B(1/2,4)/4=8/35 by first integrating a. For the second put a+c=s and a/s=v; it equals B(3/2,1/2) B(3/2,7/2)=5π²/256. The strict difference is

    8/35 − 5π²/256 > 8/35 − 25/128 > 0.

This calculation includes the entire c range; it does not rely on a fixed-c convexity sign.

## Explicit finite clipped mark at fixed C

Use the actual bounded mark f_H(x)=clip(x,−H,H)/H. It is odd and its multiplier g(|x|)=min(|x|/H,1) is even and bounded monotone as a radial profile; df_H=H^-1 times uniform Lebesgue measure on [−H,H]. Scale all conductances by C and positions by sqrt C. Put L=H sqrt C. In these units the channel comparison is that of the prototype with df restricted to [−L,L], multiplied by 1/(H sqrt C). To bound the omitted tail for each channel first consider |x|,|y|≤L/2: on |w|>L the distance sum is at least |w|, and the tail is at most 2 e^(−cL²)/sqrt(πc). On the complementary endpoint event, the tail is at most the full kernel 1/sqrt(πc); moreover either |S|>L/2 or |Δ|>L/2, of combined probability at most e^(−aL²/4)+e^(−L²/4) using erfc(t)≤e^(−t²).

In the prototype's √π normalization, integrate these estimates against the natural scaled a,c weight. For a single channel the omitted tail is at most

    sqrtπ/(2L) + 35π/(32 L²) + (5π/64)e^(−L²/4).

The three terms follow respectively by first integrating a (leaving (1+c)^−4/4) and bounding this factor by 1/4; by first integrating c to B(1/2,9/2)(1+a)^−9/2; and by integrating the entire weight against c^−1/2 to B(1/2,7/2)/4. For L≥128 the sum of both omitted channel bounds is <1/60 (use π<4 and e^−4096≤1/4097). Hence the fixed-C comparison differs from the positive linear value by less than 1/60 prior to the multiplier. Its strict lower bound at such C is at least

    [8/35−25/128−1/60]/(H sqrt C) > 1/(64 H sqrt C).

For smaller C a crude absolute bound suffices. The cut kernel in either channel is between 0 and 2 since ∫df_H=2. Thus their pointwise difference in absolute value is ≤2. In scaled conductances ∫da dc/(1+a+c)^5=1/12; with the √π factor the fixed-C normalized comparison magnitude is <1/3. This bound is uniform even at degenerate core effective conductance.

## Integrate the deleted core too

Use the exact normalized deleted-core measure ν of RANK11_NAMED_MIXED_REDUCTION.md, with l,m∈(0,1), X=l(1−l),Y=m(1−m), P=B(1−B), v=BX+(1−B)Y, terminal mean w=B l+(1−B)m and A=w(1−w)≥v. The effective C lies between v and A regardless of the independent bridge Beta variable. The joint density in B,l,m is P sqrt(XY)/(π v A^(3/2)). For a uniform small-C bound use C≥v, replace A by v in this positive upper bound, and transform (X,Y) with their two-branch derivatives 2/sqrt(1−4X),2/sqrt(1−4Y). Set ξ=B X/v. The resulting density upper at fixed (v,ξ) contains

    4/π · v^(-1/2) sqrt[ξ(1−ξ)]
        /sqrt[(B−4vξ)(1−B−4v(1−ξ))].

The allowable B interval is (4vξ,1−4v(1−ξ)), and the B integral of this square-root denominator is exactly π. The remaining beta integral gives the uniform bound

    ν(C≤t) ≤ ν(v≤t) ≤ π sqrt t

for all t>0 (v≤1/4). Both B endpoint corners are thus controlled without discarding them.

For a lower accumulation region take B,η=B l/w in [1/4,3/4], w≤1/8. Then l,m≤3/8 and 5w/8≤C≤w. Under (B,w,η) the exact ν density, with the independent Beta variable separated, is

    w^−1/2 · sqrt[η(1−η)(1−l)(1−m)]
      / [π sqrt P (η(1−l)+(1−η)(1−m))(1−w)^(3/2)].

This is at least (1/8)w^−1/2 on the indicated rectangle, hence after integrating B,η its w mass is at least (1/32)w^−1/2 dw. Restrict further to 32768/H² ≤ w ≤1/8. There C H²≥(5/8) 32768>128², so the positive per-core lower bound applies and C^-1/2≥w^-1/2. The contribution is at least

    (1/(2048 H)) log(H²/262144).

Every other core with C≥128²/H² has nonnegative contribution. The entire potentially negative exceptional core with C<128²/H² costs < (1/3) π·128/H < 512/(3H). Thus taking, for example, the explicit H=10^100000 makes the total difference strictly positive: log(H²/262144)>399982>2048·512/3. This huge threshold is a constructive existence witness, not an estimate of the threshold required in practice.

The mark is one fixed bounded BV function in the specified normalized/projective coordinate, independent of all integrated conductances in the B+D0=1 gauge. Equivalently it is the homogeneous mark f_H(sqrt(B+D0) x) on the unsectioned normal cone. This avoids changing the mark with C inside the remaining core integral. It still does not arise automatically from a fixed physical profile at a site collapsing to height zero, and the label sum over other core reflections is not evaluated here.

The exact replays check_ear_comparison_all_conductances.py and check_ear_comparison_global_core_mass.py verify the Beta algebra, truncation margin, and explicit global tail comparison.
