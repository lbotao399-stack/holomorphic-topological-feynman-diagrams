# N4 genuine skew response of the regular first-half zero

Use the original signed N4 scalar and no-antipodal interior triangle with two direct pins at e^(i(φ±θ)), rear subdivided pin fixed at −1. Write c=cosθ. Reflection plus swapping the direct labels makes the stripped coefficients even in φ. The independently certified symmetric root has rank one and A₁<0 ([the directed derivative](N4_UNIQUE_LOCAL_REGULAR_HALF_POWER_TUNE.md) and [the three-halves branch](N4_ACTUAL_THREE_HALVES_BRANCH.md)). Below the second skew derivative A₀,φφ is certified strictly positive at that root, so the actual non-symmetric zero set is curved, not merely an implicit flat tangent.

## Exact curvature reduction

Use t direct total, y normalized semicircle split, v=(1−t)/t, d=sinθ. The radial kernel denominator before the projective (1+v) normalization is
F=v²+c²+d²y²−2v(c cosφ−d y sinφ).
Set g_R(v)=v^−1/2(1+v)^(2R−7/2). At φ=0 the direct differentiated identity followed by v integration by parts is
∂²_φ FP∫g_R F^−R
=FP∫ [2R((2R+1)v²−vc)g_R F^(−R−1)−(v²g_R)″ F^−R].
Indeed ∂φ F=2vdy and ∂²φ F=2vc there. Replace d²y² by F−(v−c)², then use ∂²_v F^−R=−2R F^(−R−1)+4R(R+1)(v−c)²F^(−R−2). Boundary terms vanish because v²g_R and its first derivative vanish at v=0 and the paired primitives decay at infinity. Distributional integrations at the interior singularity are justified by analytic continuation of the two-dimensional radial kernel (no pole at the target Cartesian odd exponents).

The combined scalar curvature (9J₅−J₃)_φφ, divided by the positive group constant π/8, is therefore a sum of three ordinary Taylor-subtracted quadratures of the prior N4 form, with g(v)=v^−1/2(1+v)^p P(v) as follows:
s=1: p=−5/2, P=3/4;
s=2: p=−1/2, P=−27/4+(3c−54)v−66v²;
s=3: p=3/2, P=45v(6v−c).
Here R=s+1/2 for each final kernel. Grouping exactly as above avoids unrelated finite-part differences and preserves every signed Wick coefficient.

## Directed bounds and geometric consequence

The hardened exact quadrature now places the symmetric A₀ root in the tighter interval [.9014,.9016]. Its two endpoint dyadic numerators for 9J₅−J₃ are respectively [59934137705380417344801235,74716725250815348488330229] and [−72681502407134810677433648,−57907834444607887531678684], over 2^96. At c=1803/2000=.9015 the skew curvature dyadic interval is [41590239575075084037667382657,47038996089005380317333693027]/2^96, hence strictly above 1/2. Its c derivative on the larger interval [.901,.902] has enclosure [−211838932096676660093160999954963,212264844893830927734030256006650]/2^96, strictly inside (−3000,3000). The mean-value theorem gives curvature >1/5 at every c in the tightened symmetric-root interval.

For audit, these checks use the same exact semicircle H_s integral, Taylor subtraction and interval BigInt rounding as the previous certificates. The tighter endpoint checker also uses midpoint error on the inner segment except the origin cell, where direct interval enclosure is retained. This avoids touching the logarithmic H₁′ endpoint. Its Cauchy tails include the first and second inner-coordinate derivatives by termwise geometric sums (at u≤1/2 the 48th power tail ratio even after quadratic degree factors is less than 1/2). The sharper jet bounds used here follow directly from hypergeometric series: H₁′≤(1−z)^−1/2 and H₁″≤(1−z)^−1, |H₂′|≤2, |H₂″|≤(1−z)^−1/2, and |H₃′|≤2, |H₃″|≤2. For example the leading coefficient denominator bound a_j²≤1/(3j+1) and a_j≥1/(j+1) prove these termwise (the s2,s3 coefficient ratios are those in the earlier proof). The extra polynomial multiplying g is included by exact Taylor convolution. For c derivative of curvature use direct interval integration with first derivative duals; exact (1−z)H′ coefficient tails and its ratio identity at inner x proportional to c are as in the derivative certificate. A uniform bound 50000 suffices for normalized generating polynomial and c-derivative on the complex |u|=3/4 circle: the base normalized power and its c derivative are bounded by 8 and 10, and the largest added P and its c derivative by 750 and 1640, respectively, from |c(1+u)|≤1.58. The code takes the larger simple bound.

Since A₀,c<0 at the symmetric zero and A₀,φφ>0 there, the local actual A₀-zero curve c=c_*(φ) has c_*′(0)=0 and c_*″(0)=−A₀,φφ/A₀,c>0. Thus the root shifts to *smaller* direct separation θ as the midpoint is skewed. At fixed symmetric-root c, either small nonzero skew makes A₀ positive. The next coefficient stays strictly negative on the nearby curved zero set by continuity, so those non-symmetric actual triangles also have first ε^3/2 branch. In particular along each fixed small aspect q=φ/θ, the ray stays in the labeled interior chamber |φ|<θ<π/2. Its thin segment has negative A₀ by the compact thin sign theorem, and it reaches this regular zero curve, with positive A₀ on the locally thicker side. This supplies a geometric link but no assertion of uniqueness along the entire ray, global topology of the A₀ locus, or global no-double theorem.

## Exact standalone replay (three bounded stages)


Run `node check_n4_actual_skew_curvature.cjs` for all three exact directed checks. Independent replay passed the tighter root bracket, curvature and uniform curvature derivative.
