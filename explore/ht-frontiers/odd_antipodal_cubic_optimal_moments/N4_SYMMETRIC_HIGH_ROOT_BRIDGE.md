# Symmetric N4: exact positive bridge to the higher-c zero

The actual signed scalar is f(c)=9J₅−J₃, with the positive common factor removed, using direct pins exp(±iθ), rear subdivided pin −1, c=cos θ. Definitions and the exact semicircle representation are pinned in [the middle atlas](N4_SYMMETRIC_POSITIVE_MIDDLE_ATLAS.md) and [the original higher-root certificate](N4_ACTUAL_THREE_HALVES_BRANCH.md). This is a symmetric-locus interval census only.

## Compact positivity

Use the same 19 symmetric rational interpolation nodes and secant residual method as the previous middle atlas. On [.75,.8], [.8,.85], [.85,.875] use 128 middle/far and 256 inner integration panels and normalized Cauchy contour radius 1. On [.875,.8875], [.8875,.890] use 512 panels in each integration part and normalized contour radius 2. Real interval radius is 1/2 in normalized t. For the latter choice the denominator estimate is |Ω(ζ)|≥2∏(4−u_j²), while the Cauchy integral factor is 2/(2−1/2); hence the error is at most (2/3)M max|Ω|/∏(4−u_j²). Both have exact common node-product upper numerator 1177768955356276574 and Lebesgue upper numerator 226800055052502750319694006489, each over 2^96. The contour errors have upper numerators 473754619627446157900000000 and 206312272743366666667, respectively.

All five c disks have Re c≥.725 and |c|≤.917. Their centers are positive real and radii ≤.05; the maximum |arg c| is at most arcsin(.05/.775), so Re(c^−2−1)>0. Also Re c²>.52, Re d²>.15, |d²|<1.85. These keep all compact-chart roots in a common analytic sector. Specifically, use the semicircle expectation for H_s/√(x²+d²), bounded by 12 on all three charts: for inner/middle use Re d²>.15, |x|≤.917, and E[(1−y²)^−1/2]<2; far uses Re(d²w²)≥0 and |w|<1.38. For the normalized g_s generating function on radius .75, |ct/(1+c)|≤.917·.75/1.725<.4, so its normalized magnitude is below 4 and its normalized even Taylor quotient below 24. The preceding atlas majorants |g_s(c)|<5, |g_s(c+x)|<7 and the regularized endpoint factor <4 remain valid. In middle x=c(1−u²) with u≤1/√2 we have |x|≥.3625; the combined numerator is <50 and |√2c|<1.3. Bounds of 10000, 60000 and 30000 on the three convergent chart integrands, and 6000 on the explicit finite-part term, therefore suffice. They imply |f|<5·10^7 on each disk. Deducing the Cauchy remainder requires no numerical interpolation off the real axis.

## Derivative continuation to the known root bracket

Reuse the prior interval-dual derivative checker, changing only the c subbox enumeration: width .0002, endpoints [.890,.901], and the same 512 cells per integral part. In particular the near-one derivative is computed as (1−z)H_s′, and the smoothly extended chain factor (∂c z)/(1−z) of the inner and middle parts is −2/[c(x²+d²)]. The inner normalized coefficient Cauchy bound applies uniformly from .890 to .901 by the same product differentiation on radius 3/4 (both G and its c derivative bounded by 8). Hence the uniform derivative upper bound is −14356326690033621389679266930/2^96<0. Since the independently certified f(.901)>0, f>0 on all of [.890,.901]. The known unique regular zero on [.901,.902], with A₁<0, is unchanged.

## Exact outputs and root count

In order, the compact lower numerators over 2^96 are:
- [.75,.8] 19647459080687818145059568429.
- [.8,.85] 13502470705765331586924626379.
- [.85,.875] 8357925273125348518169634780.
- [.875,.8875] 5974303232035565278938779036.
- [.8875,.890] 5319854004576714102328317984.

The first exploratory single secant on [.8875,.899] did not certify a sign and is not used. The shortened [.8875,.890] panel and the full directed derivative chain [.890,.901] are what close the gap. Therefore there are no zeros on [.35,.901] and exactly one zero on [.35,.902]. It is the already isolated high-c root, not a new third root. By compact positivity and an open derivative margin, the count on [.35,.902] also persists for sufficiently small fixed midpoint skew. No census is claimed on either remaining outside region.


## Reproduce

Run the three adjacent Node standalone checkers (`check_N4_high_bridge_compact1.cjs`, `check_N4_high_bridge_compact2.cjs`, `check_N4_high_bridge_derivative.cjs`). All three passed cold replay. The derivative checker adds only a Node logging binding to the same arithmetic.
