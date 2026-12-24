# A nonzero local signed compact-strip pairing exists

This is an existence result for the actual signed independent-width split integrand on the [compact crossed-fiber strip](COMPACT_CROSSING_STRIP.md). It does not evaluate a numerical amplitude, identify the physical Gaussian relative contour, or show that gluing longer strips cannot cancel the local pairing.

Choose a rational time just after the ordinary nontrivial phase wall of the path a(t)=exp(i*pi*t/2), b(t)=B exp(-3i*pi*t/4), B=3/(2*sqrt(2)). The collective parameter T=a+b+ab, and the axis quantity y0=−T/(a−T), are algebraic at this time. Exclude the finitely many points on the arc where one of the rational factors below has a pole or vanishes; these are not identically zero functions along the path (it is rational in exp(i*pi*t/4)).

The actual fully signed projected numerator is not identically zero. A direct witness is the [universal signed numerator identity](../ht-h2-exact-full-T-moving-edge-numerator/UNIVERSAL_IMAGINARY_SEGMENT_JET.md)

    [z^6] N(0,y0,z) = 256*a^5*T^11*(1+T) / [15015*(1+a)^7].

The identity is algebraic in a,T; its Euler-master coefficient vanishes exactly, so it remains a nonzero coefficient at the chosen post-wall parameters. The real locus in the moving-edge certificate is required for its geometric application there, not for this polynomial identity. Here the nonzero identity is used only to rule out identically vanishing numerator on an open crossed-fiber chart.

The crossed fibers have an open range of (r,z0) with r>0 and z0 near 1/2, and each admits an open interval of real outgoing caps X after its puncture track and before the chart boundary. All nonvanishing factors and indicated branches are holomorphic locally. On a small such chart the odd outgoing primitive P has partial_X P equal to the actual signed density evaluated on the outgoing sheet. If P vanished at every real admissible triple (r,z0,X), its X derivative would vanish there, forcing the signed numerator to vanish on an open real set and therefore as a polynomial. This contradicts the exact coefficient. Thus choose an admissible triple where the outgoing primitive is nonzero.

Fix its cap and z0 and shrink the compact positive r interval about it. Multiplication by a constant phase makes the real part of the outgoing primitive strictly positive throughout that interval, so its integral cannot vanish. By the exact compact-strip comparison the transported and fresh real strips then have different signed pairings for the constant test. The proof permits sufficiently small but finite positive r; it asserts no result at r=0, for the fully prescribed outer integration, or for arbitrary choices of caps.
