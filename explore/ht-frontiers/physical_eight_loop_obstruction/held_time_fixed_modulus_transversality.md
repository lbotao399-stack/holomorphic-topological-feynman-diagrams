# The physical projective section moves at fixed elliptic modulus

At the actual eight-loop source fixture retain the same moving w cutoff and the same double-monodromy extraction. Now allow two internal held times A=t89 and B=t19 to vary near 1. Both have endpoints in the same side of the rank-one cut, so the source/current and the unique exterior permutation remain unchanged. Existing strict contour inequalities at the base persist on a small open neighborhood; the same rational elliptic section v(A,B) is recovered there. This is a local two-parameter statement, not a complete integration in either held time.

A second independent Kodaira–Spencer direction of a smooth elliptic curve is impossible: its deformation space is one-dimensional. The meaningful additional question is whether the graph's de Rham line carries information beyond the modulus. In the same fixed (dw/Y,w dw/Y) coefficient basis at (1,1), the exact first jets are:

| Prime | D_A v | D_B v | j_A | j_B | det(D_A v,D_B v) | det(v,D_T v) |
|---|---|---|---|---|---|---|
| 1000003 | (892328,261440) | (754678,926397) | 850074 | 340182 | 77861 | 302563 |
| 1000033 | (830488,927446) | (139754,478222) | 215025 | 450411 | 515430 | 594992 |

Here T=j_B partial_A−j_A partial_B. Thus Tj=0 exactly, whereas D_T v is not proportional to v. This expresses a modulus-preserving direction with a genuinely moving projective physical differential. The reduced graph-period data cannot locally factor through the elliptic modulus alone up to multiplying v by a scalar function and changing its representative by an exact w differential. Indeed at this base j is neither 0 nor 1728 (checked by the original exact j residues), and the fibers are locally analytically pulled back from the one-dimensional moduli chart (or cross-ratio with locally labeled roots and square root). Any modulus-only projective line then has zero covariant derivative transverse to j modulo itself. The conclusion depends only on the projective class, is unchanged by rational reparametrization or nonzero scalar normalization, and remains true after unramified finite covers at the generic smooth point.

More generally, for an extracted rank-two elliptic de Rham section v controlled by an analytic two-dimensional graph shape, a sufficient transfer criterion is dj≠0 and v wedge D_T v≠0 for some T in ker(dj) at a smooth point. Exact modular proof is valid when the section and connection are recovered by rational Hermite reduction with nonzero pivot minors and the displayed wedge and dj have nonzero good-prime reductions. This avoids searching for impossible multiple independent elliptic moduli and separates genuine operator/source motion from a change of the curve itself.

## Complete exact first-jet replay

Run `held_time_fixed_modulus_transversality.py` twice per prime with the repository `code/` directory on `PYTHONPATH`: argv are prime, edge-endpoint-1, edge-endpoint-2; use 8 9 or 1 9. The printed base class, derivative class, and j derivative give the table via two-by-two determinants. The presence of extra second-jet output is not used. The degree proof and modular reduction validity are identical to the earlier original h=t89 jet: each modified adjugate entry is affine in the chosen one-edge rank-one perturbation, and the differentiated denominator divides L1^8 g^11. No reconstruction or approximate fit enters.

The standalone exact support replay `held_time_exact_hafnian_support_19.py` checks all five whole-integer perturbation samples for the second edge. Every sample has 256 nonzero terms and maximal powers (3,3,3,3). One-edge rank-one multilinearity makes each adjugate entry affine in the perturbation, so this proves the full support degree bound for the second edge; it does not infer vanished coefficients from modular evaluations.
