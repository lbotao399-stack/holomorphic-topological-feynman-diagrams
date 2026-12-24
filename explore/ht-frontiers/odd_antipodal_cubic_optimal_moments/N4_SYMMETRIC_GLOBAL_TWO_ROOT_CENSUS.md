# Complete post-high-root negative N4 bridge

Let f=9J₅−J₃ be the actual symmetric N4 scalar with positive group normalization removed, two direct pins exp(±iθ), rear subdivided pin −1, c=cosθ. Previous exact certificates are the lower negative checker, both isolated root certificates, the contiguous positive atlas, and the terminal guard f<0 on [.994,1). This note bridges (.902,.994].

## Directed derivative just beyond the high root

Use the previously audited ordinary derivative under the transformed finite-part integral. On [.902,.906] use consecutive c subboxes of width .0002 and 512 interval panels on each chart. In the inner and middle charts combine the near-one derivative as (1−z)H_s′ times its exact real c chain factor −2/[c(x²+d²)]; the endpoint contribution uses the smooth extension of that factor. The analytic inner tail bound applies because the normalized generating function and its c derivative are bounded by 8 at radius 3/4 uniformly on [.902,.906], exactly as in the former derivative proof. The exact derivative upper numerator over 2^96 is −194305121350589979193636780803. Since the original certified f(.902)<0, the full interval is negative.

## Directed compact sign interpolation

The intervals are [.906,.915], [.915,.935], [.935,.955], [.955,.970], [.970,.982], [.982,.989], [.989,.994]. Use the same symmetric 19 rational nodes and exact secant residual enclosure for −f. The first compact panel uses 512 panels in both of the original quadrature subdivisions; the other panels use 128 middle/far midpoint derivative panels and 512 inner direct interval panels. The normalized c-contour radius R is 2 for the first four compact panels and 3/2 for the last three. If W is the full directed node-product bound and u_j are the nine negative centered nodes, the interpolation error is bounded by M W/[(R−1/2)∏(R²−u_j²)] on the real normalized interval. This is the same Cauchy interpolation identity as in the first atlas. M=5·10^7 is justified below.

On these disks, Re c≥.885 and |c|≤.999. For each center C and actual radius r, the rational lower bound [1−2(r/C)²]/(C+r)² for Re c^(−2) exceeds 1001/1000, so Re[(1−c²)/c²]>0. Re(1−c²)>.0019 and Re c²>0. Thus the compact y expectation factors have the specified right-half-plane branches; far additionally has Re[(1−c²)w²]≥0 for w=t/c. In the inner and middle chart use the expectation representation
H_s(d²/(x²+d²))/√(x²+d²)=(x²+d²)^(1−s) E[(x²+d²(1−y²))^(s−3/2)].
Its modulus is <1000 for s=1,2, using Re d²>.0019, |x²+d²(1−y²)|<3 and E[(1−y²)^−1/2]=4/π. In far it is <3 by the same expectation with x² replaced by 1 and d² replaced by d²w². For the normalized Taylor quotient use generating-function bound 4 at radius 3/4, giving <24 on the inner chart. The complex g(c) modulus is <4. Thus the inner integrand is <10^5. In middle, |x|≥.4425 and the canceled endpoint numerator is <40, so its integrand is <2·10^6. The far integrand is <10^4 and the explicit finite-part correction <10^5; these generous bounds imply |f|<5·10^7. This sector argument refers to the integral itself, not an interpolant. The complex contour error and all sample intervals are enclosed outward by exact BigInt arithmetic.
## Directed receipts and symmetric census

Denominator is 2^96 = 79228162514264337593543950336. In compact patch order the strict lower numerators for −f are:
- [.906,.915] 1209205765077453841869891077.
- [.915,.935] 2510569969207319523014743401.
- [.935,.955] 17977612727301640896459118649.
- [.955,.970] 62144684804097702435783913851.
- [.970,.982] 114266662501242740997941667260.
- [.982,.989] 311065031043172535429201558652.
- [.989,.994] 473284548157694369077052105144.

Lebesgue upper numerator is 226800055052502750319694006489, common node-product upper numerator 1177768955356276574. The contour-remainder upper numerators are 206312272743366666667 for R=2 and 71246172703577050000000 for R=3/2. Both directed derivative and compact sign computations passed. The wider atlas literal has an explicit fail guard added after the run without touching arithmetic.

Putting this together with [the sharp thin terminal guard](N4_SHARP_THIN_TERMINAL_GUARD.md) gives f<0 on [.902,1). Combine with [the complete lower sign interval](N4_COMPLETE_NEGATIVE_LOWER_INTERVAL.md), [the compact two-root census](N4_SYMMETRIC_COMPACT_TWO_ROOT_CENSUS.md), and [the high-root bridge](N4_SYMMETRIC_HIGH_ROOT_BRIDGE.md): f<0 up to .145, f>0 on [.146,.901], and each remaining closed bracket [.145,.146] and [.901,.902] contains exactly one simple zero, with first restored physical nonanalytic power ε^(3/2). Therefore the exact total on the symmetric ray 0<c<1 is two. This counts zeros of the first restored half-power only; it is not a double-zero exclusion for the whole angular chamber.


## Reproduce the post-root sign checks

Run the three neighboring Node checkers `check_N4_post_high_root_slope.cjs`, `check_N4_post_root_first_patch.cjs` and `check_N4_post_root_remaining_patches.cjs`; all passed independent cold replay. The derivative file adds a Node console alias to the exact arithmetic. The terminal guard has its own cold replay. This conclusion is for the entire symmetric ray; nonsymmetric rays are not counted here.
