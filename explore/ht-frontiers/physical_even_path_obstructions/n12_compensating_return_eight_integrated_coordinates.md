# Twelve-loop fixed-source compensated old return: eight fully integrated positive coordinates

This verifies the actual four-path twelve-loop graph, not a scalar substitution: all eight independent coordinates on a full positive conditional fibre of nine original widths are integrated at one fixed holomorphic source. The original nine widths are the old return c on (0,4) and both widths of each of the four paths (0,k,4), k=10,11,12,13. The old graph and other widths are exactly as in the ten-loop compensated note. No claim about all nine independent axes, integration in held ξ, or an ordinary constant for the fully integrated diagram is made.

Apply the exact block-current, wedge, Jacobian and Beta derivation proved in [the ten-loop compensated proof](../physical_ten_loop_obstruction/compensating_return_full_fixed_source_fiber.md) with m=4 and add the four named paths in that note's general formulas. They require no two-path-only hypotheses. The fixed source has new leaf currents 1 and return reference ξ=1000. Adopt g0=1. Original widths remain jointly positive, holding ξ=1/c−s(g−1), with s=sum 1/(t_i+g_i), g=s^−1 sum g_i/(t_i+g_i). The complete g, u, q integrations give b^−1 B_4(v)dv K_b, up to nonzero constants, with b=(1000+v)^−1 and effective signed twelve-mark K_b using ν=15/2 exactly once. Here B_4(v)=(1/6)sum_{j=0}^4 (−1)^j binom(4,j)(v−j)_+^3 is the cube-slice density, compact and bounded, and beta at g extremes has the same convergence as in the general formula. This uses g^-3 at infinity and sqrt(g−bv) as c→∞. Hence the inactive relative differential is, up to a nonzero factor,
```
eta4 = (1/b−1000)^3 b^−3 R4(w,b) db / Y,  Y²=q(w,b)=g_active L1.
```
The old signed residue R4 is the actual twelve-mark Hafnian extraction with no extra ν: pair entries in the old/new coordinates are old adjugate, b times old return adjugate vector, and −b det A0 in the distinct new-new slots. At least two factors b occur in each matching because four new slots must be covered. Hence eta4 has raw b pole order at most four at 0, which is unramified. All poles at the roots of the cubic are second kind and infinity is regular. To see the latter, in each exact residue term, old numerator is O(b^h), Taylor shifted z0 is O(1), the active coefficient product contributes O(b^(h−1−2k)), and the remaining L1 power contributes O(b^(2k−2h−1)); their product is O(b^−2), canceled by g_active=O(b²). Thus R4=O(1), and eta4 is regular at cubic infinity even after its w derivative.

The signed residue denominator is bounded by L1^11 g_active^16, as in the exact four-internal-width residue. One w jet adds at most one power of each. For eta4 and its first jet, rational reduction modulo d(SY) can take S with denominator b³L1^(11+j)g_active^(16+j) for j=0,1. At the unramified b=0 a primitive reduces the fourth-order pole by one. At a simple ramification, b−b* is a square in a local coordinate; d(SY) has the same scalar pole as S in the db/Y inverse gauge, and its leading integer-half-integer coefficient is nonzero. Thus S needs no extra branch powers. S=O(b^−2) at infinity leaves the basis db/Y, b db/Y, db/(bY). The two cleared identities have degree at most 48 and 51 respectively; 65 candidate evaluations suffice with verified fit and full ranks49/52. All reductions include the w derivative of 1/Y.

Rational-anchor quotient and derivatives using exact finite fields:
```
p 1000003: eta=(572921,674626,416527), D_w eta=(456375,869571,636133),
           residue-normalized second-kind pair=(428778,314209), j′=836578.
p 1000033: eta=(986554,880141,152651), D_w eta=(53576,662170,914961),
           residue-normalized second-kind pair=(982237,182471), j′=838411.
```
This shows the actual characteristic-zero residue r is nonzero and the derivative of eta4/r is nonexact second kind. The ratio r′/r equals the ratio of derivative and base third-kind coordinate because both are computed at the same cubic fibre and use the same third-kind basis element. Specialization is sound: all branch denominator, good-reduction, row, and rational β factorial units are checked by the replay. A nonzero reduction detects characteristic-zero nonvanishing, since the displayed full column rank gives an invertible prefix row subset modulo each prime and hence integral reduction coefficients at each prime.

The full b interval is [1/1004,1/1000], and the genuine tails are all b∈[1/1004,1/1001], keeping B_4 intact. The two original common contours and six secondary endpoint events are certified by the cubic replay (all 60 Bernstein approach segments at depth 0; minimum secondary gap 2532657856893198036/127267705238248258058535804270625). Exact minimum tail band separation is 633164464223299509/126887424764411812111991654526250. Consequently the very same two endpoint loops meeting two distinct branch labels at b=1/1000 yield a compact relative cycle nonzero modulo 2. Because η has residues, the contour difference can include puncture cycles: normalize by r(w) on a finite cover and differentiate to eliminate the constant integer multiples of 2πi from them. The resulting compact period is non-Liouvillian by nonzero second-kind class, nonconstant elliptic modulus, and SL2 monodromy; continuation and differentiation could not cause that for an ordinary algebraic-dlog word function. Piecewise polynomials on the tails remain invisible as all moving roots miss the respective endpoint disks. These operations act on the actual signed eight-coordinate integrated moving primitive, not an averaged cutoff with variable source.

## Standalone executable residue replay

Run with PYTHONPATH=code/, sympy, and Python as `python checker.py 1000003` or `python checker.py 1000033`. Runtime measured ~44s each; expected EXIT0 and rows above.

Run the [standalone checker](verify_n12_compensating_return_relative_jet.py).

## Standalone cubic common-contour replay

Same dependencies, no arguments, runtime 3.2s. The active old geometry depends only on effective b, so only the width interval differs from the physical ten-loop cubic checker.

Run the [standalone checker](verify_n12_compensating_return_cubic_geometry.py).
