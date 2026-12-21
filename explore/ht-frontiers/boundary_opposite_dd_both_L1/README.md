# Exterior-independent sign for two opposite-chord DD ratio laws

Use the fixed rank-five physical image labels `(D,N,N,N,D,N)` and `(D,D,D,D,N,N)` in the audited core ordering, original DD ears and directed image calibration. Their signed folded absolute-ratio densities satisfy **f(w)<0 at every w>0**. This is the DD counterpart of the independent opposite-chord NN theorem; it is not a claim for all boundary labels.

The physical comparison is `−E±2K`. The direct chart `v=w` uses the difference of the two lengths `1±v`; the reciprocal chart `v=1/w` uses their sum. This distinction is retained in the endpoint proof. An exact bare–Wick identity eliminates the covariance-precision coordinate in both charts, and the direct low-ratio identity additionally factors an exact `w²` before enclosing any angular cell. The residual native and Beta integrals are directed comparisons, not samples of the finished amplitude.

## Exact coverage and standalone entry points

| Chart and interval | Replay basename |
|---|---|
| direct `0<v≤571/1000` | `OPPOSITE_DD_DIRECT_DOUBLE_DERIVATIVE_REPLAY.js` |
| direct ([571/1000,811/1000]) | `OPPOSITE_DD_DIRECT_EXACT_PRECISION_EXTENSION_REPLAY.js` |
| reciprocal `0<v≤608/1000` | `OPPOSITE_DD_RECIPROCAL_FAR_POINTWISE_REPLAY.js` |
| reciprocal ([608/1000,811/1000]) | `OPPOSITE_DD_RECIPROCAL_EXACT_PRECISION_EXTENSION_REPLAY.js` |
| **both** charts ([811/1000,1]) | `OPPOSITE_DD_ALL_RATIO_ENDPOINT_PAIR_REPLAY.js` |

The two charts touch at w=1. The endpoint replay runs both sides separately and charges the native and Beta corner strips explicitly. After those charges the weakest direct and reciprocal margins in its seven slabs each are respectively above .004313 and .0310959. Every replay runs separately with Node.js (BigInt and guarded binary64, no imports or network). The chart normalization and the exact positive/negative image pairing are documented in the endpoint calibration notes.

## Independent scalar exterior consequence

For an arbitrary radial scalar old0 profile `h≥0` in `L¹(0,∞)` of positive mass, with **no change to the physical image flags or native geometry**, the corresponding physical old1 density is a fixed positive normalization of
$$D_h(u)=\int_0^\infty f(|u|/x)h(x)\,dx/x.$$
The chart estimates give `w|f(w)|<1000`, hence the transformed ratio weight is bounded by `1000/|u|` for each u≠0. So the density is **finite and strictly negative at every nonzero displacement**, not just almost everywhere. Absolute Tonelli also gives `∥D_h∥₁≤2∥h∥₁∥f∥₁`, and therefore every nonnegative bounded old1 marker nonzero on a set of positive measure produces finite strictly negative physical amplitude. There is no assertion about the unnormalized value at u=0, odd joint profile tests, other Feynman diagrams, or altered Dirichlet/Neumann choices.

Read `OPPOSITE_DD_DIRECT_DOUBLE_DERIVATIVE.md`, `OPPOSITE_DD_RECIPROCAL_FAR_POINTWISE.md`, `OPPOSITE_DD_RECIPROCAL_PRECISION_ELIMINATION.md`, and `OPPOSITE_DD_ALL_RATIO_ENDPOINT_PAIR.md` for the exact formulas, directed tail charges and calibration scope. Earlier original-tent and Gaussian comparisons are independent checks, not hidden assumptions in this exterior-independent proof.

See also the [NN pair](../boundary_opposite_nn_both_L1/README.md) and [the exterior-image reversal for the four calibrated cores](OPPOSITE_NN_DD_EXTERIOR_IMAGE_REVERSAL_TRANSPORT.md).
