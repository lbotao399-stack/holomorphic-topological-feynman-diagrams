# Global sign for the cubic opposite NN label with a scalar Gaussian exterior

Keep the original rank-five physical core `(N,D,D,D,N,N)`, NN ears, and the audited directed N,N,D exterior calibration. Replace **only** its even scalar old0 test profile by `h_B(x)=exp[-(x/B)^2]`, with any B>0; do not change exterior image choices or the native graph. The calibrated folded absolute-ratio density remains the cubic branch `f(w)=-E(w)-2K(w)`.

The new physical old1 density, up to the same common positive normalization, is
$$D_B(u)=\int_0^\infty e^{-(|u|/(Bw))^2} f(w)\,dw/w.$$
It is strictly negative for **every u≠0 and every B>0**. The scale law is exactly `D_B(u)=D_1(|u|/B)` (if the scalar Gaussian is separately normalized, only a positive B-dependent factor changes). The density has finite total variation by absolute Fubini against the scalar test. Hence every nonnegative bounded old1 marker nonzero on a set of positive measure has strictly negative physical amplitude, including arbitrary shifted Gaussian old1 markers. These statements are for this cubic label and scalar exterior Gaussian, not other image labels or the quartic cancellation Gaussian exterior.

## Exact connected coverage in s=|u|/B

1. **(0,1/20]**: direct compact ratio sign below −.0134 on w≤1/5, the unattenuated active inverse lower >.07353, and mixed adverse inverse upper <.03951; the old0 Gaussian factor is ≥15/16 on w≥1/5. Retaining w∈[s,1/5] and e^(−s²/w²)≥1−s²/w² gives the uniform strict margin .0016 in the normalization above.
2. **[1/20,173/100]**: complete directed cubic mask. The direct interval w≤3/16 has negative ratio density; the tail w≥2 has normalized reciprocal quotient <−.0144, and receives its analytic positive-gain integral. The central mask w∈[3/16,2] keeps the active lower and the **negative** mixed adverse part (since this is −E−2K). The scalar Gaussian factors use two exact binomial directions and directed BigInt bounds; arbitrary signed-amplitude monotonicity is not assumed.
3. **[173/100,487/250]**: same mask, but split the reciprocal tail into ten earlier directed adverse boxes, restore each box's own active Jensen lower and omitted strip, and split each next Gaussian volume into four positive subcells. This saves only a genuine independently negative reciprocal contribution; no positive tail ratio is removed without proof.
4. **[47/27,∞)**: distinct signed-scale argument outside the positive taper cone. The new directed cubic ratio theorem proves `f(w)<0` for all w≥100/81; on v∈[.50,.81] its opposite signed quotient is <−.01, including omitted native strip. The old0 Gaussian's unique signed mixture of original scaled tapers changes sign once, from negative to positive as scale increases. Its cumulative signed mass at L=141/100 exceeds .0008 by exact-directed bounds on a scalar exponential-integral calculation. The monotonic taper magnitudes over ratio support w≥100/81 therefore give Gaussian exterior negativity when s≥(141/100)(100/81)=47/27. This overlaps the directed middle because `487/250−47/27=1399/6750>0`.

The original cubic-taper theorem provides strict positive magnitudes for each single taper in the scale-mixture argument. Its proof and physical chart calibration are in the original global-sign packet. The quartic Gaussian exterior remains open in its intermediate interval.

## Standalone replays and proof notes

Run the following basenames with Node.js (BigInt, ordinary binary64, no packages or network):

- [OPPOSITE_NN_CUBIC_GLOBAL_DENSITY_REPLAY.js](../opposite_nn_global_sign/OPPOSITE_NN_CUBIC_GLOBAL_DENSITY_REPLAY.js): original cubic-tail comparison and ratio threshold w≥2; see the original global-sign packet for its near/finite coverage.
- `OPPOSITE_NN_EXTERIOR_POSITIVE_TAPER_CONE_NATIVE_TV_REPLAY.js`: exterior inverse transform consistency, absolute ratio TV and exact scalar near/far constants including M(141/100)>0.
- `OPPOSITE_NN_EXTERIOR_GAUSSIAN_MASKED_INTERVALS_REPLAY.js`: original two-branch middle mask check, cubic mode 1 through 1.73; also reports separate quartic finite intervals, not global quartic Gaussian sign.
- `OPPOSITE_NN_EXTERIOR_GAUSSIAN_MASKED_INTERVALS_CUBIC_EXTENSION_REPLAY.js`: sharper cubic mask [1.73,1.948].
- `OPPOSITE_NN_CUBIC_POINTWISE_RECIPROCAL_EXTENSION_REPLAY.js`: extends the cubic signed ratio quotient to 0.50≤v≤0.81, enabling the signed-scale overlap.

The corresponding mathematical proofs are in `OPPOSITE_NN_EXTERIOR_POSITIVE_TAPER_CONE.md`, `OPPOSITE_NN_EXTERIOR_GAUSSIAN_MASKED_INTERVALS.md`, and `OPPOSITE_NN_CUBIC_POINTWISE_RECIPROCAL_EXTENSION.md`. For independent audit, prioritize image signs, the scale-law overlap and positivity of the cumulative inversion mass, the cubic pointwise ratio strip, then both separate middle masks.

The four new independent replays exited successfully, including the exact overlap-enabling cubic reciprocal extension. The original-tent proof and its earlier replay remain in [the calibration packet](../opposite_nn_global_sign/README.md).
