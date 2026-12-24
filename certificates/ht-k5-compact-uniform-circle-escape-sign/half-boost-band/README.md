# Strict negative signed K5 placement mean on a closed interior band

At the pinned true labelled shape and mode k=1, the actual two-angle signed placement mean is strictly negative for every boost parameter tau in [49/100,51/100]. The certified entire-band interval before the fixed true phase, with common positive factors omitted, is

`[-1535636153466800353737826,-1463807411960683789481637]/2^96`.

Including the positive fixed true phase, the interval is

`[-231066653491276925,-220258607010449420]/2^96`.

The evaluator encloses the original signed angular integral at exact algebraic Chebyshev nodes using separate annular alias bounds on the 768×256 grid. It then uses an outward DCT, a rigorous analytic interpolation error below 10^-15, and 256 continuous between-node panels. This is a uniform sign of the whole band, not a claim inferred from samples. Along with the [small-radius result](../SHARPER_KAK_WINDOW.md) and [axial result](../AXIAL_COEFFICIENT_RESULT.md), it certifies three distinct negative radial regions; their complement and the full Haar or graph sign remain open.

## Replay and exact continuation

The first bounded run emitted 31 complete individually directed node receipts, then reached its wall-time limit before the last node. `PREFIX.log` preserves the complete output, including the annexed exact alias and phase. `python3 -IB VERIFY_PREFIX.py` checks its hash, all 31 unique indices and exact denominators, and byte-equivalence of the seeded continuation except for starting at node 31. Build with `g++ -O2 -std=c++17 resume.cpp -lgmpxx -lgmp -o check` and run `./check` to finish node 31 and recheck all between-node panels. The [strict result](RESULT.log) is from that clean continuation. To recompute all 32 nodes together, build the unmodified `band.cpp` instead and allow a suitable longer runtime; no certification uses an inconclusive process status as evidence of a sign.
