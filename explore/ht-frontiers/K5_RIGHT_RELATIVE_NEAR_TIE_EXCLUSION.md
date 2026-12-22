# Uniform relative near-tie no-go for actual right-source placements

For every finite true right-isosceles source 0<r<1, there is an explicit strictly positive number σ(r) such that the placement signed mode-one K5 density is strictly negative whenever some projected gap is at most σ(r) times the total projected span. The bound is uniform in transverse offset, including extreme finite boosts, and strengthens the exact-tie exclusion in [the exact tie exclusion](K5_FINITE_POLAR_QUOTIENT_AND_TIES.md). It concerns the placement density, not full Haar. In the intermediate radius range .328≤r≤.52 one may take the fixed explicit σ=1/1250 (the simpler estimate gives 1/7000).

## Definitions and general bound

Let R=2 artanh r be leg, H the hypotenuse, C=cosh R, S=sinh R. All pointwise common positive factors discarded. Actual relative marked weights W_i=β(opposite side) sqrt(cosh h_i) for true signed transverse placement distances h_i. For exact apex–tip ties the separated/(tied weight sum) ratio ≤k=β(R)sqrt C/β(H)<1. For exact two-tip ties it is ≤k′=β(H)sqrt(C/cosh(H/2))/(2β(R)cosh(H/4))<1. Both inequalities previously proved by hyperbolic tie geometry. Put ρ=max(k,k′)<1. Define
    A=S exp(2R) R/tanh R,
    B=[2sinh H cosh H+(3/2)sinh(3H/2)]/H,
    σ(r)=min(1/2,(1−ρ)/(8A),(1−ρ)/(16B)).
Here projected total span g is strictly positive for noncollinear right triangle (if all l agree all vertices lie on a common transverse geodesic).

## Aligning a near tie by bounded rigid rotation

Suppose selected pair gap ≤s g, with s<1/2. Use axial boost to center an origin's projected coordinate at zero (shift all other l equally). At a chosen Lorentz origin X=(cosh h,0,sinh h), an orthonormal right-angle frame uses transverse tangent e_h=(sinh h,0,cosh h) and axial tangent e_l=(0,1,0). A geodesic point at distance L in direction ψ measured from transverse tangent has slope
    a= X_1/X_0 = sinh L sinψ / [cosh L cosh h+sinh L cosψ sinh h].
Its denominator lies between exp(−L) cosh h and exp(L) cosh h, uniformly in h. Also a=tanh l and projected distance coordinate l is 1-Lipschitz for hyperbolic distance (Fermi metric dh²+cosh²h dl²).

* **Apex–tip near tie:** Center apex. The two tip directions are ψ and ψ±π/2. One slope is proportional to sinψ, the remaining tip slope to cosψ. Since near pair distance in l is ≤s g and the remaining tip projection differs from apex by ≥(1−s)g, |a_near/a_far|≤[s/(1−s)] R/tanh R (use |tanh x|≤|x| and x/tanh x increasing on x≥0, while tip |l|≤R). Taking slope ratio and using bounds on denominators yields |tanψ|≤exp(2R)(R/tanh R) s/(1−s). Rotating around the apex to nearest transverse direction aligns exact tie.

* **Two-tip near tie:** Center hyperbolic midpoint of tips. Its l lies between their l values by geodesic monotonicity, and apex lies outside their interval (as s<1). Tip directions are opposite at distance H/2; apex is at distance G with cosh G=C/cosh(H/2), in a perpendicular direction. Now tip slope numerator is sinh(H/2) sinψ and apex slope numerator is sinh G cosψ. Since sinh G/sinh(H/2)=1/cosh(H/2)≤1 and G,H/2≤R, slope-ratio bound is again |tanψ|≤exp(2R)(R/tanh R) s/(1−s). Rotate about midpoint to nearest transverse direction, aligning exact tie.

In either case rotation angle magnitude ≤distance of ψ to nearest multiple of π≤|tanψ|. Every point is at distance ≤R from this center, so true path and displacement ≤S|tanψ|≤A s/(1−s)=d. True β factors fixed by rigid rotation; log geometric factor sqrt(cosh h_i) is 1/2-Lipschitz in actual point displacement. Hence actual separated/(tied weights) ratio ≤ρ exp(d), comparing to nearby exact tie. For s≤σ(r), d≤2As≤(1−ρ)/4, so ratio ≤ρ/(1−d) and its deficit from 1 is ≥3(1−ρ)/4.

## Signed score comparison at fixed actual weights

Reverse all l if necessary. The near-tied pair is adjacent and can be parameterized (0,sg), with third projection g. At fixed actual weights reset s→0, g unchanged. Then tied marks have score −cosh(g/2)(cosh g−1), separated mark has score +(cosh g−1), so model signed value ≤−(1−ρ exp(d))g²(W_tied sum)/2. During the s deformation all |X|,|Y|≤g≤H, derivatives with respect to s bounded by g, so each S=cosh X cosh Y−cosh(3Y/2) has |∂_s S|≤g[2sinh g cosh g+(3/2)sinh(3g/2)]≤B g². Actual total unsigned weights ≤2(W_tied sum) while ratio <1. Score change ≤2Bs g²(W_tied sum), at most (1−ρ)g²(W_tied sum)/8 by choice σ, strictly below negative model margin. Exact s=0 handled directly. This proves the stated σ for all finite r.

## Uniform explicit σ=1/7000 on .328≤r≤.52

Here .59<T=tanh R<.82, C<7/4 and e^R≤19/6. The bound k²≤e^(R−H)C=η=(1+T)/(1+tanh H), tanh H=T sqrt(2−T²), gives η≤1−.59·.15/2<.98². Hence apex–tip exact ratio <.98.

For two-tip ratio k′, if R≤ln2 use exp((H−R)/2)<59/50, J1(e^-2H)/J1(e^-2R)≤7/6 since m_R<.26 and J ratio ≤1/sqrt(1−m_R), and sqrt(C/cosh(H/2))≤9/8, then k′<.95. If R≥ln2 put m=e^-2R and D=cosh(H/2); k′²≤[(1+m)/(1−m)]D/(1+D). This last bound decreases in R through r=.52: logarithmic derivative of first factor is −4m/(1−m²)<−.36 (m>.09); logarithmic derivative of second ≤(D'/D)/2≤[C²/(1+C²)]T/2<.31. Its value at ln2 is <(5/3)(8/15)=8/9<.95² since D=sqrt(41/32)<8/7. Thus one may use ρ=.98 for both ties.

Also A<24: S<1.43, e^(2R)≤(19/6)², and R/tanh R at upper r=.52 <1.5 (R<1.2), and this ratio increases. H<2 implies B≤sinh 2 cosh 2+(3/4)sinh 3<22, for example via e<2.72. For s≤1/7000, d≤24s/(1−s)≤25s. Then actual ratio ≤(.98)/(1−25/7000) <1. The exact margin comparison is
    [1−(.98)/(1−25/7000)]/2 > 44/7000 .
Thus any such relative near-tie placement is strictly negative even at arbitrarily large transverse offsets. For r≤.328 full pointwise negative was already proved. The new near-tie strip excludes no claims about the remaining separated projections or a sharp threshold.

## Sharper uniform σ=1/1250 on [.328,.52]

The conclusion on this compact radius range strengthens to s≤1/1250, using sign-aware score differentiation. First improve the exact-tie weight ratio bound to ρ=.969: f(T)=T(sqrt(2−T²)−1) is concave for .59≤T≤.82 (second derivative T(−6+2T²)/(2−T²)^(3/2)<0), both endpoints >.124 by squaring. Thus k²≤1−f(T)/2<.938<.969². The two-tip k′ still <.95. The same geometry gives A<22, hence d≤23s on this small interval. Therefore separated/tied weight ratio ≤.969/(1−23/1250).

Next H<9/5 (compare cosh H=C²<(7/4)² with cosh(9/5) using its positive series). Parametrize near pair l=(0,sg,g) as above. At the moving middle mark, S_m′=g sinh((s−1/2)g)cosh g≤0. At separated mark use X=(1−s/2)g, Y=sg. Then S_far′≤0 because tanh Y/tanh X≤2s/(1−s/2)<1/2, by concavity of tanh and g/tanh g<2 for g<9/5. At the first tied mark S_0′/g² is bounded above by
    [(.5) sinh(.91) cosh(1.8)+(1.5)sinh(2.7)]/1.8 <8,
omitting the negative term in the derivative. This uses X=(1+s)g/2≤.501g, Y=(1−s)g, and monotonic sinh(cg)/g. Simple rational exponential bounds e^.91<5/2, e^1.8<61/10, e^2.7<15 justify the displayed bound. All derivatives are taken at the fixed actual marked weights, from artificial score gap s=0 to its true value. Thus positive change at most 8s g² W_first≤8s g²(W_tied sum). The tied-model signed margin exceeds it by the exact comparison
    [1−(.969)/(1−23/1250)]/2−8/1250=37/2045000>0.
Thus the full near-tie exclusion persists up to relative gap 1/1250, without any angular evaluations. The weaker all-r analytic radius σ(r) remains as above.
