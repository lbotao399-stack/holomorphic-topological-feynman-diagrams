# Independent review: sourced locality at finite positive cutoffs

Reviewed `code/htk/sourced_locality.py` and
`explore/circuit-general/sourced-locality/{README.md,verify.py,checks.json}`
without changing their implementation or certificate. The default replay
completed and reproduced the stored certificate exactly.

## Mathematical checks

The Fourier convention is fixed by the original exponent
`-x^T Lambda x + 2 i kappa^T x`. Completing its interior square gives
the imaginary affine mean `i Lambda_ii^{-1} kappa_i`, the real covariance
`Lambda_ii^{-1}/2`, the transferred source
`kappa_R - Lambda_Ri Lambda_ii^{-1} kappa_i`, and the internal energy
`kappa_i^T Lambda_ii^{-1} kappa_i`. All four signs and the factor one half
agree with the source-generating Gaussian integral. The code retains these
as separate quantities and accumulates each under later elimination.

The original-edge observable map is updated as a full rectangular matrix.
Consequently it retains contacts between edges in distinct final factors,
including repeated currents on one original edge. The analogous
holomorphic offset follows from the same block inverse and does not require
a holomorphic Wick covariance. The determinant factor multiplies under
successive elimination, so the final Kirchhoff normalization retains its
full power `H + T/2`.

Associativity is derived for arbitrary positive times and arbitrary sources:
successive completion of squares gives the same original generating
Gaussian, including its affine insertions. This is a statement about every
finite current word, not an inference from the finite replay. The selected
elimination sets need not have no edges between them.

After factoring `i^(nT)`, a real pair contributes minus its ordinary real
covariance. This agrees with the Fourier continuation used in the separate
cycle-form calculation. The full omitted-edge form is retained before the
oriented heat-boundary coefficient is taken. Elimination changes neither
the original time domain nor its face orientations.

I separately recalculated the displayed finite-boundary bounds. For `T=2`,
the three face volumes sum to `3/64`, the sum of times ranges from `3` to
`27/8`, and the energy ranges from `4/3` to `3/2`. These give exactly
`exp(-3/2)/243` and `exp(-4/3)/192`. For `T=3`, the four face volumes sum
to `1/128`, the sum of times ranges from `4` to `9/2`, and the energy ranges
from `5/2` to `45/16`. These give exactly
`sqrt(2) exp(-45/16)/7776` and `exp(-5/2)/4096`. Strictness holds because
the extreme equal-time configurations do not occupy an open subset of any
face. The phases `-1` and `i` agree with `(-i)^T`.

## Exact finite checks reproduced

The replay reported 261 elimination orders, 1,905 Gaussian entries,
189 full-form coefficients, 420 holomorphic-current words, and
1,680 topological Wick words. Thirty of the 33 original forms were
nonzero. Omitting the internal covariance, internal energy, affine current,
or transferred source was detected in respectively 17, 29, 28, and 27
cases. The stored rational finite-cutoff enclosures at `T=2` and `T=3`
both exclude zero.

The original Gaussian comparison uses a separate matrix library. The
full-form comparison uses the original cycle covariance and interpolation
of its source dependence rather than the new elimination recurrence.
The Wick-word comparison explicitly enumerates singleton/pair partitions.
These are useful independent checks of the analytic statement.

## Scope and remaining gates

The all-order statement is exact Gaussian elimination at finite positive
cutoffs, retaining arbitrary finite original current words. The displayed
test counts are finite certificates of implementation and conventions.
They do not replace the all-order generating-integral proof.

The proof does not establish convergence at singular cutoffs, evaluate
arbitrary graph periods, or determine physical interaction coefficients
and graph symmetry factors. The existing local-limit theorem remains a
separate input. In particular, the nonzero finite-cutoff controls are
consistent with a vanishing local positive-loop bulk limit at `T >= 2`.

No mathematical or normalization defect was found in this review.
