# Exact positive-axis sign bracket for a physical diagonal zero

On the actual fixed-source diagonal conditional integral, S(100,100)<0 and S(1000,1000)>0. The direct physical branch is real analytic there, and therefore some zero of odd multiplicity occurs strictly between these two positive widths. There is no claim of uniqueness or total angular J(0) sign. S(1,1)<0 is also certified independently by the same argument.

The pointwise integrand is mixed in these intermediate slices, so none of the signed integral tests is a pointwise inference. Start from Cw times the fixed projective integral with signed F6. For w=p>0 put T=p y, then compactify y=t/(1−t). Every deterministic normalization introduced by the scaling, including p^(3/2), is positive. The sign to test after removing the negative Cw and positive constants is the exact integral of
  t^(1/2)(1−t)^(7/2) R(t) / [A(t)^(39/2) L(t)^15 Q(t)^12].
Here R is the 72-degree compact polynomial obtained from the integer-cleared raw F6 at u=(1,p y,p,p), divided by the maximum absolute initial Bernstein coefficient (positive). A,L,Q are the actual homogeneous Ψ,L,Q on the same compact chart. Their exact compact Bernstein coefficient lists are strictly positive. The signed numerator is reconstructed by the proven 25-point one-dimensional degree-24 integer interpolation of all seven radial N coefficients, with the independent 26th point as holdout, followed by the two exact padded-binomial contractions. No signed angular sampling or approximate numerical quadrature is used.

For each of 32 equal dyadic panels split all four Bernstein lists by integer de Casteljau, using exact common denominators. Bound the range of each compact polynomial by its panel coefficient hull. If the panel is [a,b], the square of the Jacobi weight lies between a(1−b)^7 and b(1−a)^7. Square roots of these rational bounds and the Ψ factor are enclosed outward using isqrt after scaling by 2^200. The resulting positive multiplier enclosure [k_min,k_max] combines with the full signed numerator hull [r_min,r_max] via min(r_min k_min,r_min k_max) and max(r_max k_min,r_max k_max), not absolute values or any unfilled panels. Multiply by panel length and sum all lower/upper bounds, rounding each contribution outward to a dyadic denominator 2^2048.

The resulting exact normalized stripped integral enclosures (not bounds for the dimensional physical amplitude) are:
- w=1: between 2^(−201) and 2^(−188), strictly positive.
- w=100: between 2^(−671) and 2^(−663), strictly positive.
- w=1000: between −2^(−918) and −2^(−929), strictly negative.
The physical normalization C<0 reverses these signs on positive w, yielding the certified bracket.

Replay: AFFINE_JSON LAYER_MANIFEST_JSON SIGNED_GRID_CJS POINT < PRIVATE_STREAM, where POINT is 1, 100 or 1000. Use the scaled formula even at intermediate widths: leaving T unscaled can give inconclusive panel enclosures. The authenticated coefficient payload is not printed.

All three full integral cold replays (w=1,100,1000) passed. Use Python 3 and SymPy with the exact inputs from [the signed Hermite proof](J0_ACTUAL_ELLIPTIC_FIBER_NON_ELEMENTARY.md), followed by the indicated integer point. The interval (100,1000) contains at least one odd-multiplicity zero; no uniqueness or total J0 sign follows.
