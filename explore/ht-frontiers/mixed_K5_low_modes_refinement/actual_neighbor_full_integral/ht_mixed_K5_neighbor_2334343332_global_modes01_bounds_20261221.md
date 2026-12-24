# Full fixed J/4 bracket for neighboring physical Schwinger label 2334343332

This is a real, whole-position-domain enclosure for the actual q=5/2
strict neighboring label, with the verified ordinary xy/xu and half yu
positive phase. It is not a mask transplant from the canonical period
and does not include the canonical analytic P+Q base. The original
Schwinger scalar equals (π^(3/2)/3) J[2122222322].

Initial rigorous global bounds (before optional sharper pair replay):

    mode k=0       >0.5560778961581,  <4.8226779425770
    mode k=1       >0.0097603415598,  <0.0446353632914
    modes k>=2     >=0,               <0.0112497213899
    whole J/4      >0.5658382377180,  <4.8785630272581
    original I_q   >4.2010305343508,  <36.2205854519858

The numerical widths are deliberately conservative. Every owner is a
disjoint *physical spectral index* on the whole shape domain. No paired
sign cancellation, canonical upper charges, or omitted ideal rim were
used. In particular this is stronger than the earlier positive tiny
mode-one fixture, but no estimate concerning the unknown true full
period within the bracket is inferred.

## Directed whole-domain lower for exactly modes 0 and 1

Start from the pinned standard Node spectral certificate
ht_mixed_K5_directed_spectral_lower_exact_beta_weighted_20261221.cjs
SHA 4bdfae984ec0fa76ae7ed6fdf49010c837535574c16890b957b468fbd294eda0.
It bounds the weighted S³-joined positive modal integrands by exact
Lorentz joint Jensen at directed physical site moments and uses
the exact beta-mode weighted angular table. Keep all mean bounds,
positivity checks, endpoint trigonometric/moment guards, spectral
pair factors and the two-dimensional (t,v) chart unchanged.
The only mathematical changes are:

- actual projected ordered doubled anchor pairs (2,2),(3,2),(2,3)
  instead of (3,1),(3,2),(1,4), as proved independently from the
  genuine label and 0,∞ anchor spoke change;
- delete the additive canonical analytic 4sqrt(π)(1+π²/6), leaving
  256π^(3/2) times the raw positive modal sum in J/4 units;
- impose a small resource guard selecting exactly the first two modes.

The retained p+q values stay 4,5,5. All powers 4−p,4−q in the site
Jacobian are nonnegative integers for these neighboring roles. Thus
the inherited exceptional-corner ranged-density lower is still
valid. Explicitly that branch factors the rational corner ratio
(1−v)²/[(1−v)²+t²(1+v)²] in [0,1] with a positive remaining site
factor; no division by its zero corner denominator is needed.
The smooth interior moment ranges and their directed compact
Lorentz mean checks are unchanged. There is no finite shape cutoff.

Generate with ht_mixed_K5_neighbor_2334343332_directed_modes01_generate_20261221.py
SHA ef5ad2d0f0668a380d7db7cce5813389f6de8d2bacaa35f33d486db77cb2f924:
    python3 [generate-script] selected.cjs
    node selected.cjs 24 10 2
Generated SHA ad4188a7b423c29275c5d2797d33bece0f4b91bd2abe738803e7989c16517e47.
Guarded EXIT0 7.208 s, sampled aggregate 118680 KiB, max 2 processes.
Raw mode values [.00039009542597056543,.0000068469986394158].
JSON/monitor receipt SHA 80e38a9418c44286c17581d4e6e9ea655a35e64c10a944d6ba6fe08f15b49379.
The arithmetic replay converts exact binary64 results to dyadics
and uses directed π and square root for physical rounding.

## Whole physical upper by exact Finner/star bounds

Use actual original-site weights per hyperbolic area
W_x=(2/π)P0 P3 P5,
W_y=(2/π)P0^(3/2) P3 P5,
W_u=(2/π)P0 P3^(3/2) P5.
These profiles are distinct from canonical x,u before transfer.
Their squared L² norms 3/(32π),1/64,1/64 follow from the positive
star identity at doubled powers (2,2,2),(3,2,2),(2,3,2).
All beta arguments in the identity are strictly positive.
This checks the actual ideal behavior rather than assuming an
unbounded old density ratio between the two labels is harmless.

For phase-paired mode k the integrand in J/4 units is the external
128sqrt(π) times the product of the W weights, pair damping
exp[−(k+1)h_xy−(k+1)h_xu−(k+1/2)h_yu], and J_k(m).
Mode0 obeys J_0≤π/4, mode1 J_1≤π/16, and the entire
tail k>=2 obeys n²/(2·2+1) with exact paired positive phase.

Naive mode0 Finner on the original half-edge exponent 1/2 is
invalid: its squared hyperbolic radial kernel has divergent mass.
Fix it using h_yu≤h_xy+h_xu: each ordinary exponent becomes 27/32
and the half exponent becomes 21/32 in an exact upper, because the
difference in total decay is (5/32)(h_xy+h_xu−h_yu)≥0.
All revised squared rates are now >1. Mode1 and the complete
k>=2 tail already have strictly integrable squared kernel rates
and need no such redistribution.

For pair edge decay exponent a>1/2, by weighted Cauchy and invariant
radial integration, its squared Hilbert–Schmidt norm is at most

    ||W_i||_2 ||W_j||_2 · 2π/(4a²−1).

Conditional Cauchy in one site followed by ordinary Cauchy in the
remaining pair gives the triangle kernel product upper by the
product of the three Hilbert–Schmidt norms. These are true whole
pair integrals; all ideal and contact regions are included. Thus
physical mode0, mode1 and complete tail have independent numerical
upper products as reported above. This does not transfer any
canonical whole upper by an invalid bounded pointwise anchor ratio.

Arithmetic: python3 ht_mixed_K5_neighbor_2334343332_global_modes01_bounds_20261221.py
SHA 22c87c40a5d00e079030ca63d1fbcca3e77c3c83d36f5ab7dfec4d135f80f8be.
Uses exact Fraction Gamma values, square-root interval bounds,
neighbor source factor, and pinned cold lower receipt. EXIT0.
