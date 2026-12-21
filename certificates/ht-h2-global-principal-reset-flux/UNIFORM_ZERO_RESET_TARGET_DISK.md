# Uniform nonreal-target reset bound, including zero displacement

Let 𝒯(g,w) be the paired reference cut-chain transport, with J00=2π/1287. Define the normalized reset correction
R_g(w)=[𝒯(g,w)−𝒯(0,w)]/(8 J00 g)
for g≠0, with its analytic derivative value at g=0. Then for every **real** |g|≤.001 and complex |w−i/1000|≤2·10^−8, the real part of R_g(w) is greater than .0064. Thus the directed nonreal-target sign is uniform through g=0; it is not obtained by dividing a plain bounded endpoint difference by a vanishing parameter. This is a local reference-transport result, not a physical contour-equivalence or off-real matched-asymptotic statement.

## Enlarged analytic cutoff-label domain with coarse bound

For fixed |w|≤.005 extend the already defined cut derivative 𝒬(g,w) holomorphically to |g|≤.1, keeping the baseline split variables real and only setting y=Y_g=m(1−λ²)/(1+gλ) in its integrand. The bright reference cut is U₀=−A₀, A₀=mλY₀, Y₀=m(1−λ²). Its dark counterpart has V₀=mλW₀, W₀=1−Y₀−iλ. Put τ=1+gλ. On this larger disk, |Y_g−Y₀|≤|g|λY₀/(1−|g|), and the two target modifications relative to those fixed base values are bounded by
2|g|/(1−|g|) + (3+|g|)|w|/(1−|g|) <1/4 (bright),
(3/2)|g|/(1−|g|) + 4|w|/(1−|g|) <1/4 (dark).
For bright use its ordinate slope d−im and its target transport coefficients; for dark use d+i(1−m), λ+(1−m)≤λ+(1−Y₀)≤sqrt(2)|W₀| and the same target coefficient bounds. Both roots thus use the promised analytic ratio branch, independent of shape location in the two corners.

The differentiated cut weight is |∂_g Y_g|=mλ(1−λ²)/|τ|². Removing frozen star powers gives the exact shape factor m^(7/2)/[λ^10(1−λ²)^(9/2)|W₀|^(11/2)] times the absolute normalized source P_w, with prefactor bounded by (10/9)²(4/3)^11 after dividing 𝒬 by 8J00. The actual source slots are twelve coordinate powers plus eight normalized stars, and their absolute row weight sum is 14544. Use M_raw=12^20·14544 as follows. In λ≤1/2,m≤1/2 use E=−λ(λ+g)/τ and |E|≤λ; the universal exact degree-ten normal order and a unit radial maximum modulus give |P_w|≤M_raw λ^10 (all normalized slot magnitudes on the radial circle are ≤12). In λ≤1/2,m≥1/2 reflect, with normalized radial variable mλ/(1−m)≤1; the identical bound becomes |P_w|≤2^8 M_raw (1−m)^8 λ^10. In λ≥1/2 the direct bright axis support retains i+j+p≥5 small bright factors on the cut; the corresponding normalized coordinate/star factors can each be bounded by 12(1−λ), while the other slots are bounded by 12. Thus |P_w|≤M_raw (1−λ)^5 there. These estimates apply also for complex g,since the exact normal/rim factors persist algebraically.

Using |W₀|≥1/2 in the first sector, |W₀|≥1−m in the second, |W₀|≥λ in the last and the physical compact m,λ bounds, the sum of absolute masses is bounded by
(10/9)²(4/3)^11 M_raw [5·2^6+5·2^8+2^16] <10^35
for |𝒬|/(8J00). This deliberately coarse positive bound is integrable and gives analytic domination on the larger disk; no numerical cut source expansion is used. Integrating in g yields the extended 𝒯(g,w), with sup |𝒯/J00|<10^36 on |g|≤.1. On the real segment |g|≤.075 this is still the actual pair of signed-cut chains: Y_g lies inside the physical y interval for real g>−1 (use m≤1/(1+λ)), and the fixed analytic sheet admits the same absolute-density bound. The previously verified whole frozen source perturbation on complex |w|≤.005 is <.734 and transport distorts each star by <.02; thus the actual whole absolute mass obeys
∫|H_w| ≤(50/49)^11(9.506936726019+.734)<13.
It follows that |𝒯(g,w)/J00|≤13 on this real g interval; the sharper real bound, not the huge complex bound, will control the derivative.

## Chebyshev derivative estimate from real signed chains

Let L=3/40=.075 and for each |w|≤.005 put F(z)=𝒯(L z,w)/J00. The Bernstein ellipse ρ=2 maps into |g|≤.09375<.1, with sup |F|<10^36, while sup along real z∈[-1,1] is ≤13. Chebyshev coefficients are bounded by 2·10^36·2^(−k) (Laurent Cauchy on the ellipse map). For degree K=160 set η=2·10^36·2^(-K); the truncated polynomial has real-segment sup at most 13+η and omitted derivative at z is at most (K+2)η/sqrt(1−z²), using |T'_k(z)|≤k/sqrt(1−z²). The weighted Bernstein polynomial derivative inequality gives |P'_K(z)|≤K(13+η)/sqrt(1−z²). For a complex polynomial at a fixed z this follows from the real-coefficient inequality by projecting to the complex direction of its derivative.

For |g|≤.001, |z|≤1/75, sqrt(1−z²)>.99. Accordingly,
|𝒬(g,w)|/(8 J00) ≤ [K(13+η)+(K+2)η]/[8 L·.99] <3600.
All constants are uniform in the complex target disk. Integrate this derivative along the real normalized reference segment: R_g(w)=∫₀¹𝒬(θg,w)/(8 J00) dθ, including g=0. It is holomorphic in w and bounded by 3600 for every signed label in the stated interval. No reciprocal displacement loss remains.

## Nonreal target expansion without another mesh

At w₀=i/1000 the existing independent directed estimate yields Re R_g(w₀)≥.030408941962 uniformly for 0<|g|≤.001, and at g=0 by continuity. At every point along a segment of length ≤2·10^-8 from w₀, the Cauchy disk of radius .003 is inside |w|<.005. Hence |∂_w R_g|≤3600/.003 there, independently of g, and variation from w₀ is ≤.024. Subtraction yields the stated strict lower bound >.0064 throughout the target disk and all signed labels, including zero. In particular the unnormalized real reset component has the sign of every nonzero such g throughout that disk.

Exact arithmetic replay takes the canonical 718-row TSV and verifies the shape support, ratio margins, coarse analytic derivative constants, ellipse arithmetic and final sign margin. It does not re-integrate any cut grid or compile parameter polynomials. This analytic enlargement is restricted to the auxiliary cut-label primitive and should not be interpreted as an enlarged physical complex contour.

Run `python3 uniform_zero_reset_replay.py ../ht-h2-complex-coefficient-local-branches/source_rows.tsv` for the exact arithmetic guard. The certified finite-target source bounds are in [the preceding packet](NONREAL_TARGET_RESET.md), and the cut-label function being continued is defined by [the signed cut cocycle](RELATIVE_CUT_COCYCLE.md).
