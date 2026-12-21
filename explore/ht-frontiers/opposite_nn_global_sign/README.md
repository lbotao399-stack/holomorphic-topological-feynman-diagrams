# Global boundary sign for two opposite-chord NN labels

This packet concerns two named rank-five half-space amplitudes with NN ears and the original exterior N,N,D tents. The image labels, in the fixed six-edge ordering used in the calibration notes, are `(N,D,D,D,N,N)` and `(N,N,N,N,D,N)`. The first has a nonzero cubic tail and the second has an exact cubic cancellation.

For **each** label, the physical even old1 displacement density is strictly negative at every nonzero coordinate. It defines an integrable signed density; consequently every nonnegative bounded old1 marker nonzero on a set of positive measure has strictly negative physical amplitude. In particular, this is true for Gaussian old1 markers at every positive width and real center. No result about all boundary labels, modified exterior Dirichlet/Neumann choices, or an unrestricted class of exterior weights is asserted.

## Quantity and sign normalization

Let `f(w)` be the calibrated signed folded ratio density at `w=|x1/x0|>0`, and set `s=|u|/A`. The tent is `p(x)=(1-2x)(1-x)` on `[0,1/2]`, and zero otherwise. The physical normalization is

$4A\rho(u)=\int_0^\infty f(w)p(s/w)\,\frac{dw}{w}.$

The core sign pairing is (-E-2K) for the cubic branch and (-E+2K) for the cancellation branch. The reciprocal cancellation is the exact identity `E*(0)=2K*(0)`, not a numerical subtraction. The decisive middle replay removes this common pin, reflects both angular signs together, and retains the first four signed even coefficients including their Wick signs. It integrates honest interval bounds on each slab; it does not infer signs between sampled points.

## Coverage of the quartic-cancellation branch

| Displacement (s) | Proof or standalone replay basename |
|---|---|
| ((0,1/35]) | `OPPOSITE_NN_SHIFTED_DENSITY_AND_NEGATIVE_NEIGHBORHOODS.md` (direct inverse-tent comparison, with near helper proofs) |
| ([1/35,.155]) | `OPPOSITE_NN_DISPLACED_DENSITY_EXTENDED_REGION_REPLAY.js` |
| ([.155,.375]) | `OPPOSITE_NN_CANCELLATION_DISPLACED_TO_THREE_EIGHTHS_REPLAY.js` |
| ([.375,.6]) | `OPPOSITE_NN_CANCELLATION_DISPLACED_TO_THREE_FIFTHS_REPLAY.js` |
| ([.6,.678]) | `OPPOSITE_NN_CANCELLATION_DISPLACED_SIGNED_TO_0678_REPLAY.js` |
| ([.678,.99]) | `OPPOSITE_NN_CANCELLATION_BRIDGE_ADAPTIVE_TRIANGLE_REPLAY.js` |
| ([.99,1.12]) | `OPPOSITE_NN_RECIPROCAL_TRIANGLE_CACHED_WINDOW_REPLAY.js` |
| ([1.12,1.15]) | `OPPOSITE_NN_CANCELLATION_RECIPROCAL_EXTENSION_TO_115_REPLAY.js` |
| ([1.15,1.423]) | `OPPOSITE_NN_CANCELLATION_ACTIVE_PIN_LOWER_POLYNOMIAL_REPLAY.js` |
| ([1.423,4]) | `OPPOSITE_NN_CANCELLATION_COAREA_SIGNED_EVEN_SERIES_REPLAY.js` |
| ([4,∞)) | `OPPOSITE_NN_CANCELLATION_ANALYTIC_FAR_35_OVER_8_REPLAY.js` (latest addendum; uses the native c² moment from `OPPOSITE_NN_CANCELLATION_ANALYTIC_FAR_8_REPLAY.js`) |

The cubic partner uses the same near argument and the cubic rows of the extended-displacement replay up to 1.25. The standalone `OPPOSITE_NN_CUBIC_GLOBAL_DENSITY_REPLAY.js` verifies the strict ratio bound for `w≥2`, which covers the original physical tent for `s≥1`. The intervals overlap.

## Reproduce and audit

Run each included JavaScript replay separately with `node <filename>.js`. The scripts use standard JavaScript BigInt and the usual IEEE-754 binary64 arithmetic where the individual notes give explicit outward padding; they do not need any npm packages or network access. A replay asserts bounds, not the formal identity connecting the graph to the calibrated coarea quantity: check the compatible orientation, pinned coefficient, and linearity before interpreting the checks physically.

Recommended verification order: the calibrated signs and coarea equality in the pin/triangle notes; the 26-slab coarea middle proof and explicit omitted native strip; the positive active polynomial and the final analytic far theorem with its single directed native moment; the endpoint/intermediate replays. The final middle enclosure has `4Aρ < −1.4 × 10⁻⁸` on ([1.423,4]). Other certificates have independently specified margins and overlap. The positivity/negativity assertions are strict; no score or priority claim is implied.

Separate optional notes extend pointwise ratio signs and examine explicitly described scalar exterior replacements. They are not prerequisites for this original-tent theorem and should not be confused with a claim for all exterior profiles.

All 17 included JavaScript programs were independently replayed successfully, including the two provenance checks. Some archived notes also record earlier ancillary centered/broad results; those are not needed for the stated displacement-density theorem.
