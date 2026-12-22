# Explicit whole-ray N4 two-root aspect guard

Use q=φ/θ fixed, 0<θ<π/2, direct angles φ±θ, rear subdivided pin −1. Then for every |q|≤2^−900 the actual first restored half-power scalar has exactly two simple zeros on the whole ray; at either the first surviving physical nonanalytic power is ε^(3/2). This number is deliberately extremely conservative, not a practical or optimal skew interval. The result concerns this ray family only, with no assertion of a global two-angle census.

Let F=9J₅−J₃ and G=−75J₇+66J₅−3J₃ in the original undivided simplex normalization. These are the actual A₀ and A₁ up to their fixed positive Γ factors. Set a=2^−44, b=2^−74, K=[a,1−b] in c=cosθ. The explicit open-antipodal skew guard already covers 0≤c≤a for |q|≤2^−45. For c≥1−b, θ≤2^−36: for t=2^−36 the exact elementary inequality 1−cos t≥t²/3>b applies, and cos is decreasing on the physical range. The prior quantitative thin skew guard therefore covers this second complementary endpoint if |q|≤1/4. It remains to control compact K.

## Barycentric fan removes the moving radial singularity exactly

Fix real c_*∈K and set r=2^−90. Work on the centered complex polydisk |c−c_*|≤r, |φ|≤r. After rotation by −φ, write p_±=(c,±d), p_r=(−cosφ,sinφ), d=√(1−c²) with positive real branch. The origin shares are
t_r^0=c/(c+cosφ),   S=1−t_r^0,   t_±^0=(S∓t_r^0 sinφ/d)/2.
They are holomorphic and sum to 1. For real c,φ in this small patch, the triangle remains origin-interior. At the center, t_r^0≥2^−45 and t_±^0≥1/4. On the polydisk, |sinφ|≤2^−89, |cosφ−1|<2^−179 and |c+cosφ|>1/2. Hence |t_r^0(c,φ)−t_r^0(c_*,0)|<2^−88. Also Re(1−c²)>2^−75 and |d|≥2^−38, so |t_r^0 sinφ/d|≤2^−51. It follows that all Re t_i^0 exceed 2^−46 and all |t_i^0|<1. These are uniform bounds on K.

Fan-triangulate the fixed barycentric reference simplex from t^0 to its three opposite edges e(u), 0≤u≤1. This is an exact disjoint fan, except measure-zero boundaries, for every real point in the small patch. In each sector write t=(1−λ)t^0+λe(u), 0≤λ≤1. The simplex Jacobian has magnitude λ t_opp^0, where e is the edge opposite that share; the sign is the constant sector orientation. Since Σ_i t_i^0 p_i=0 identically, the physical position is exactly λZ_e(u), with Z_e=Σ_i e_i(u)p_i. Thus the only radial singular factor is λ^(1−L) for kernel |Z|^−L. This derivation starts from absolute radial convergence, so continuing L gives the original finite part, not a different chosen counterterm.

At the symmetric real center the direct-direct edge has distance at least c_*≥2^−44 from the origin, and either direct-rear edge has distance sin(θ_*/2)=√((1−c_*)/2)>2^−38. Across the complex polydisk each pin moves in Euclidean complex-coordinate norm by less than 2^−50: for the direct pins use |d−d_*|≤|c²−c_*²|/d_*≤3r·2^37 and for the rear use the elementary bounds above. Any edge point moves by the same norm upper bound because u is a real convex parameter. Consequently if D_e=Z_(e,x)^2+Z_(e,y)^2, then
Re D_e ≥ |Z_e(c_*,0)|²[1−2/64−1/4096] > 2^−89.
This compares the perturbation to the actual edge length rather than using a crude absolute bound on the squared expression. The chosen log D_e is holomorphic and |log D_e|<100 (also |D_e|<2). Hence |D_e^−L/2|<2^312 for L=3,5,7.

## Exact continuation and explicit compact polydisk bound

For each edge the Dirichlet weight is W(λ)=t_+^(1/2)t_-^(1/2)t_r^(−1/2), with common analytic square roots. On the λ disk |λ|≤2^−50, one has Re t_i≥2^−47 because |t_i−t_i^0|≤2|λ|; consequently |W|<2^30. Let W=Σ A_n λ^n and take λ₀=2^−51. Cauchy gives |A_n|≤2^30·2^(50n). For λ∈[λ₀,1], t_r has real part at least (1−λ)2^−46 and the other two weights are bounded, giving |W|≤2^25(1−λ)^−1/2. This exterior radial contribution is bounded by 2^25·2λ₀^(1−L)≤2^332.

For λ≤λ₀ the analytically continued nonresonant summands are A_n λ₀^(n+2−L)/(n+2−L). At L=L₀∈{3,5,7}, n=L₀−2 is resonant in a single edge. The global residue vanishes because in the original real interior a fixed Cartesian radial disk gives an odd angular Taylor integrand at degree L₀−2, and the outer physical domain has no pole. Therefore it vanishes identically on the complex polydisk by holomorphy of the summed residue (iterated one-variable identity theorem from the real open rectangle). **The edge-dependent finite contribution from this summand is nevertheless retained:** after multiplying D_e^(−L/2), it is
D_e^(−L₀/2) A_(L₀−2)[log λ₀+(1/2)log D_e].
The extra edge logarithm comes from varying D_e^(−L/2) through the single-sector pole. The geometric λ₀/2^−50=1/2 bound on all other small-λ terms and |log λ₀+(1/2)log D_e|<101 give a combined small-radial bound <2^290 before the edge factor.

Integrating u, the bounded analytic affine Jacobian factor, the three edge contributions, and the common edge-factor estimate give |J_L|<2^648 uniformly for L=3,5,7 throughout this polydisk. Thus a common bound M=2^660 suffices for both F and G. The constructions and bounds are on the exact actual physical finite parts at real nearby parameters, and prove their asserted holomorphic continuations. No attempt is made to extend these compact estimates into the changing endpoint ranges.

## Quantitative whole-ray guard

The existing exact symmetric receipts give all the following weaker margins:
- On K outside the two open brackets [.145,.146] and [.901,.902], |F(c,0)|>2^−17, with negative sign left and right and positive sign between them. This follows directly from the minimum directed guard for the divided scalar f, which is >2^−14 (the smallest listed compact lower is the [.142,.145] negative patch, 9198945665951077045603766/2^96), times the positive π/8 normalization. For the thin endpoint use the stronger one-sided guard of [the sharp symmetric terminal guard](N4_SHARP_THIN_TERMINAL_GUARD.md). The short derivative bridges inherit a bigger point margin from their adjacent bracket endpoint of the known sign.
- On each of the two brackets |∂_cF(c,0)|>1/8 with the known constant orientation. The divided bounds are >.675 on the low bracket and <−2.22 on the high bracket.
- G(c,0)<−1/4 on both brackets, from the separate directed next-coefficient bounds.

Take |q|≤2^−900, φ(c)=q arccos c and t=|φ(c)|/r≤2|q|/r. For F and G values, geometric Cauchy bounds give |F(c,φ)−F(c,0)|≤M t/(1−t)≤4 M|q|/r, and likewise G. This is at most 2^−148, far smaller than the sign margins. The composed derivative difference from its q=0 value is bounded by
(M/r)t/(1−t) + (M/r)(1−t)^−2 · |q|/√(1−c²)
≤8 M|q|/r² =2^843|q| ≤2^−57.
The first term bounds ∂_cF(c,φ)−∂_cF(c,0) via the joint c,φ Cauchy series; the second accounts for the actual ray’s derivative of midpoint skew, using √(1−c²)≥2^−37 on K. Thus the sign away from the brackets, both derivative orientations inside, and G<0 inside both brackets persist quantitatively. Endpoint signs within each bracket remain opposite, forcing exactly one simple zero there. Both endpoint segments were separately controlled already. This concludes the explicit whole-ray statement without a practical interval or a full-chamber extrapolation.

## Prior certificates and replay scope

The exact symmetric root and sign sections are collected in [the full symmetric census](N4_SYMMETRIC_GLOBAL_TWO_ROOT_CENSUS.md). The two uniform skew endpoint estimates used here are [open antipodal](N4_QUANTITATIVE_SKEW_OPEN_ENDPOINT.md) and [thin](N4_QUANTITATIVE_SKEW_THIN_ENDPOINT.md). The compact holomorphic fan calculation above is analytic; `python check_N4_fixed_aspect_rational_slack.py` verifies elementary numerical slack in the final application, not the finite-part identities. These bounds concern a deliberately tiny explicit aspect interval.
