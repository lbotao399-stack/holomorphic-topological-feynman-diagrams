# Exactly one positive-width root of the fixed reflected Gaussian DN response

For the actual compensated Gaussian with fixed signed physical source a=−1, there is **exactly one root over all widths w>0**. It is a simple downward crossing in (0.94,0.988). This concerns the unrenormalized observation amplitude in the stated normalization, not the unit-subtracted finite part or its derivative, and not other physical sources or profiles.

- On (0,.1] a direct pointwise sign comparison of the physical ear establishes strict positivity. On [.1,.9] eighteen directed whole-width boxes establish it without sample interpolation. See [below equality](BELOW_EQUALITY.md).
- The [previous full derivative and endpoint checks](../ht-dn-minus-one-unique-root/README.md) give exactly one root and its simplicity on [.9,1].
- The [actual-value equality collar](https://github.com/lbotao399-stack/holomorphic-topological-feynman-diagrams/commit/fc682a3b86d54a8ca668e15edd8865a1171dfd80) rules out roots on [1,1.00013]. Independent [right gap](RIGHT_GAP.md) and [moderate right](RIGHT_MODERATE.md) boxes extend the actual negative sign to w=2.
- For w≥2, an [exact reciprocal compactification](FAR_COMPACTIFICATION.md) at unchanged physical source proves A(w)<−.09/w². The bound encloses the true rescaled width-dependent amplitude all the way to t=0; it assumes no width-inversion symmetry and is not merely a negative far-limit heuristic.

Run the four standalone Node.js files in this directory. The exact-frozen programs were independently replayed to exit zero: 18 below-equality, 13 right-gap, 10 moderate-right, and 11 compactified far-right width boxes. The corresponding one-sided sign thresholds were checked on whole intervals. These tests supplement the separately verified derivative and equality certificates.
