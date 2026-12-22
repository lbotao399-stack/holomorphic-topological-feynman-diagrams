# Fixed-shape k=1 axial coefficient: exact certificate receipt

Replay the unchanged standalone source with Python 3, no dependencies:

    python -I -B evaluate_axial_coefficient_k1.py --smoke
    python -I -B evaluate_axial_coefficient_k1.py

Evaluator SHA-256:
`3cfecc77f644cd334cab5d5d54a1d88b2ad1b6917cecc50c3243ba57acfdcb18`.
See AXIAL_EVALUATOR_README.md for normalization and directed quadrature.
The frozen smoke replay passed (no physics evaluation); the sole author main
replay passed all guards and emitted these outward decimal endpoints:

| Mark | Lower | Upper |
|---|---:|---:|
| Left | -7.2066175152209491991289 | -7.2059729213855552027972 |
| Middle | +0.2744965095642639043346 | +0.2745093590423419287550 |
| Right | -7.2066175152209491991289 | -7.2059729213855552027972 |
| Complete signed coefficient | -14.1387385208776344939231 | -14.1374364837287684768394 |

These are directed enclosures in the evaluator's normalization; the factors
removed from the actual coefficient are common and strictly positive. The
template is exactly the labelled disk triangle with outer vertices
`(∓201+i19392)/25857` and middle vertex `-3i/4`. The actual signed score
is A−E and the actual opposite-side marker weights are included. No other
shape or mode is certified here.

By THREE_SITE_KAK_BOUNDARY_POWERS.md, writing `v=(1-tau)/(1+tau)`, the
actual fixed-shape signed double-circle mean equals
`v^4 C_axis + o(v^4)`, with its fixed positive phase restored if desired.
The certificate gives `C_axis<0`; therefore this mean is strictly
negative on some punctured endpoint interval `0<v<v_0`. It gives neither
the sign of the full Haar integral nor the sign of the whole K5 contrast.

## Analytic remainder improvement

At either axial pole write the centered outer angle as `phi=v*u` and choose
a fixed sufficiently small arc `|phi|<=delta`. Put `lambda=lambda_i(w)`.
Uniformly in the internal angle all these lambdas remain bounded in a
compact subset of Re(lambda)>0. The numerator of the aligned anchor's
post-boost denominator, before taking the squared modulus, is exactly

    N = (1+v*lambda)-exp(i*phi)*(1-v*lambda).
    N = v*(2*lambda-i*u) + E,
    |E| <= |phi|^2/2 + v*|lambda|*|phi|.

In particular, `|2*lambda-i*u| >= c*(1+|u|)` with c>0
uniform across the three sites and all w: the positive real part controls
bounded u and the triangle inequality controls large u. Consequently
`|E|/|v*(2*lambda-i*u)| <= C v*(1+|u|)`. The exact and leading aligned
denominators are also uniformly comparable (alternatively choose delta
and v small so that this relative error is <1/2 on the whole arc).
The numerator of each Poisson factor is exactly
`1-|b|^2=4v Re(lambda)/|1+v lambda|^2`. The denominator at each
nonaligned anchor, expressed with the same denominator `|1+v lambda|^2`,
differs from its nonzero ideal-ray value by `O(v+|phi|)`. Thus every
Poisson factor divided by its leading approximation differs from 1
by `O(v*(1+|u|))`, uniformly on the rescaled arc. The argument for the
opposite axial pole exchanges the two aligned labels.

Use the exponential-row decomposition rather than a relative error
for the signed sum, which could vanish. For a fixed row, its expression
is a fixed power monomial in the exact positive Poisson factors.
Its ratio to the leading row differs from 1 by
`O(v*(1+|u|))`: fixed real powers are Lipschitz on the compact
interval of positive relative factors, and the product has finitely
many factors. The leading absolute row after division by `v^3`
is bounded by `C(1+u^2)^(-7/2)`. So the error after factoring `v^3`
is bounded by

    C v (1+|u|) (1+u^2)^(-7/2),

whose integral on the entire real line is finite. Since
`dphi=v du`, the two axial integrated errors are `O(v^5)`.
The omitted leading tails beyond `|u|=delta/v` give `O(v^10)`
in the mean by integrating `|u|^-7`. The complete signed P5 and
off-pole bounds are respectively `O(v^7)` and `O(v^12)` by the
original power-count theorem. It follows that

    signed double-circle mean = v^4 C_axis + O(v^5).

This supplies a first-order rate in the normalized mean, but the constants
were not numerically enclosed. It does not supply a numerical threshold
for the endpoint interval and does not bridge to the separate low-boost
negative window.
