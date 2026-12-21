# Opposite-DD displaced physical densities: exact far signs and larger interior negative intervals

For the actual original opposite DD cores, full original exterior tents and calibrated γ=+ orientations, the physical old1 marker density is strictly negative on the following finite intervals:
   (D,N,N,N,D,N): |u|/A≤23/50=.46;
   (D,D,D,D,N,N): |u|/A≤7/20=.35.
The previous analytic neighborhood was only |u|/A≤1/15. The exact far tails are also strictly negative in both:
   ρ_(D,N,N,N,D,N)(u) ∼ −(13/95040) A²/|u|³,
   ρ_(D,D,D,D,N,N)(u) ∼ −(7/95040) A²/|u|³.
There is no positive witness here, and the gap between the finite intervals and the sufficiently far regimes is not settled by this result. In particular do not infer all shifted Gaussian signs merely from these intervals. For each fixed center inside its open certified region, sufficiently narrow physical Gaussians are negative by K(L,ξ)/(√π L)→ρ(ξ). For each fixed width L>0, sufficiently far translated Gaussians satisfy precisely the above density coefficient times √π L/|ξ|³. 

## Exact far coefficient

The physical density is ρ(u)=(1/(4A))∫ p_tent(|u|/(Aw)) f(w)dw/w. For s=|u|/A substitute x=s/w to obtain (1/(4A))∫₀^(1/2) p_tent(x)f(s/x)dx/x. The exact cubic far ratio coefficients C=−52/693,−4/99 were proved in DD_RANK5_OPPOSITE_CHORD_EXACT_FAR_COEFFICIENTS.md in the same label order. For s→∞, f(s/x)/(s/x)^−3→C uniformly in 0<x≤1/2 by the definition of the far asymptotic; the bounding positive moment ∫x²p_tent=7/960 yields the stated 7C/3840 coefficients. To translate a fixed Gaussian, split its physical density integration at |u−ξ|=|ξ|/2. The inner part has a dominated |ξ|³-rescaled density and tends to D√π L; the outside part is bounded by exp(−ξ²/(4L²)) times the finite absolute density mass.

## Directed angular inverse-tent screen

Set s=|u|/A and multiply ρ by 4A. One must now sign ∫p_tent(s/w)f(w)dw/w; the centered attenuation from the all-width proof is not this function. Keep its exact covariance-folded angular formulas from OPPOSITE_DD_BOTH_LABELS_ALL_CENTERED.md, v=w on direct and v=1/w on reciprocal. To obtain the inverse bare density, divide the direct formula by v and multiply the reciprocal formula by v before putting endpoints into the prefactor. The active inverse lower densities are the known exact positive Jensen bounds from the narrow inverse proof.

In the adverse positive mixed sector keep the angle-by-angle mandatory Wick subtraction proved there. The opposite adverse sector can be bounded by retaining the pure Wick cap, or improved by the following exact reciprocal comparison. Let a_± be the two dimensionless precision endpoints, k_±=α a_±/R, a_−≤a_+. Integrating the signed Gaussian bare radial prefactor and the X² prefactor before the ear gives Wick-to-bare ratio
   8l(R/α)(1/a_−+1/a_+)
in direct angle, and v² times this in reciprocal where X=vY. This follows exactly by factoring the differences 1/k_−−1/k_+ and 1/k_−²−1/k_+². The Wick positive precision interpolation has Γ(3) radial law, so its linear ear bound uses (75π/128)/√a_− (with an additional v in direct); the universal caps 2 reciprocal and v direct still hold. For subtracting a mandatory bare part, the bare Γ(2) mean after the ear is at most 20/k_−, since g(X)/X is decreasing for the difference (integral of f′) and the sum. Tilt a Γ(5/2) law by that decreasing ratio, use the two-copy covariance inequality, and then average the interpolated precision. Thus the positive Wick-minus-bare portion is bounded by the Wick upper times [1−k_−/(20l)]_+ in direct or [1−k_−/(20lv²)]_+ in reciprocal. Both ear bounds and subtraction hold at each radial scale/Gamma variable and survive the averaging. If an angular box degenerates, or if the full angular bound is worse, use the earlier rigorous whole-shape inverse caps of OPPOSITE_DD_NARROW_MARKER_NEGATIVE.md instead. No shape domain is omitted.

In each displacement interval take p_tent(s/w) at the *larger* s for the active lower and at the *smaller* s for the mixed upper; all retained comparison terms are nonnegative. Monotone w endpoints on the 64-angle boxes make this an exact rational operation. Active uses 1024 positive boxes and mixed 64×128 native boxes with existing 16 phase steps. The companion uses the same outward verified arithmetic and BigInt native integration as the centered screen. Directed floors/ceilings in units of 10⁻⁶:
   displacement interval     active lower   positive H upper   negative H magnitude upper
   [1/15,.10]                 18508          7692               5223
   [.10,.15]                  15125          6867               4713
   [.15,.20]                  12315          5802               4052
   [.20,.25]                   9975          4911               3496
   [.25,.28]                   8764          4165               3029
   [.28,.31]                   7678          3778               2783
   [.31,.33]                   7019          3431               2563
   [.33,.34]                   6707          3220               2429
   [.34,.35]                   6406          3121               2366
   [.35,.38]                   5568          not used           2305
   [.38,.41]                   4819          not used           2136
   [.41,.44]                   4150          not used           1983
   [.44,.46]                   3744          not used           1847
Every used lower exceeds twice its relevant mixed upper strictly. The first physical label is −E−2H, so it uses the negative adverse bounds; the second uses positive adverse bounds. This proves the reported strict finite-width-zero-density statements, not a negative density theorem for all displacement. The proof and replay have no external write.