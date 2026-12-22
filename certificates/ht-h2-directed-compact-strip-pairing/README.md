# A quantitative nonzero signed H2 compact-strip difference

The actual ordered signed H2 split integral on the compact crossed-fiber strip specified below has

    Re (transport minus fresh) in [1.30631, 1.78715] × 10^(-9),
    Im (transport minus fresh) in [4.07470, 4.55556] × 10^(-9).

These are outward decimal intervals; the exact directed dyadic endpoints are in [check.log](check.log). This is a finite positive-r strip with fixed outgoing cap, not an isolated fiber, an asymptotic r=0 contact, or a full physical Gaussian contour. The result explicitly quantifies the [compact-strip comparison](../ht-h2-phase-cone-and-fiber-transport/COMPACT_CROSSING_STRIP.md), with the prescribed deck-opposite outgoing boundaries. A continuation restoring all of the same lifted boundary still has equal integrals by Stokes.

## Uniform geometry

Use the path and parameters in the [pointwise cap certificate](../ht-h2-directed-algebraic-outgoing-cap/README.md), with final t=801/1000. Denote its central algebraic width by r0, fix X=2 kappa r0 (kappa evaluated at the final time), and take the exact positive rational r interval printed over 2^192 in the receipt. Its endpoints are obtained by outward rounding from r0(1±2^-20). In particular 0.99 r0<r<1.01 r0. The incoming cap is x=0.

Along the whole real-width path the imaginary part of the puncture x*=−(b/a)r/(1+2br) has sign equal to

    sin(5 pi t/4)+2rB sin(pi t/2).

This is positive for 0<t≤4/5 and negative at the final time, since r<2r0 by the formula for r0. On [4/5,801/1000] its derivative is strictly negative (the cosine of 5 pi t/4 is near -1, and 2rB<1/256), giving a unique simple transverse crossing for every r in the closed strip.

Uniformly on that window, |1+2br−1|<1/256, |−b/a−B|≤B pi/800, and |x*/r−B|<1/64. Consequently all real parts of the moving punctures lie strictly in (r0/2,3r0/2), inside (0,X), and their imaginary parts have magnitude <r0/4. Take one smooth bump supported between the caps and identically one on that plateau; the downward detour of depth r0/4 activated before the roots cross stays strictly below all of them. The whole real or deformed fiber satisfies |x|<5r0/2. The D chart satisfies |D|<4r0<1/16. Along the path the reference Vedge has rotated real part at least (B−1)/2>1/40. The total perturbation of V from the reference edge along these fibers is bounded by

    B(|x|+r+|x|r)+|x|/2+Br/2 < 1/40.

These bounds keep V and its branch nonzero throughout the compact homotopy. The angular master follows its earlier compatible germ. Thus the compact relative two-chain with fixed cap curves and constant real-r seams is well defined; the transported outgoing lift and the fresh outgoing lift are opposite.

## Interval primitive and integration

The same signed row table and exact Taylor recurrence as in the pointwise cap certificate are evaluated with the entire r interval simultaneously, and with X fixed from r0. The width and branch assertions are preserved. Both components of the fresh outgoing primitive remain strictly negative; explicit exact intervals for it and the r interval are printed. The odd primitive makes the two-form exact on the lifted normal chart. The two r seams contribute zero, incoming caps coincide, and the outgoing difference is exactly -2 times the fresh primitive. Thus direct interval multiplication by the positive rational width gives the displayed strict complex enclosure for the integrated signed comparison. It is not an assertion that alternative regulator prescriptions agree, nor that attached exterior strips cannot cancel this contribution.

Replay: `python3 -u check.py rows.tsv` with Python and SymPy. The pinned canonical table, interval code and exact receipt allow isolated replay. The author and isolated output agree, including the uniform detour and complementary-anchor checks.
