# Uniform count-threshold drift with one shared perturbed exterior/source

In the same physical single-return family, choose one real parameter vector of the eleven nongauge held widths and nine zero-sum old-vertex charge components, and use this **same vector at every count**. Within a raw coordinate max radius 10^(-1089) of the archived vector, the first gauge entry still strictly increases with count and the second strictly decreases. The all-count 0/1/2 phase with simple and transverse roots also still holds. This statement leaves new midpoint charges prescribed and keeps the old numerical source convention unrecalibrated as the exterior is changed.

The earlier shared-source mismatch proof applies simultaneously to these physical parameters. Its old U correction is independent of the number of paths, is not inserted into the leaf source charges, and neither modifies the uniform cube moments nor changes the joint degree-seven old-master polynomial. In particular with t=1/r it supplies one real normalized triangular polynomial
   P_t(z) = Σ_(k+j≤7) p_(k,j) t^j z^k
for the entire shared parameter vector. The axis polynomial is B(t,y)=Σ_k c_k(t)M_k(t)y^k, M_k(t)=E X_r^k at the physical integer r. Its formal derivative is Σ_k[c'_k M_k+c_k M'_k] y^k; all M_k are the same explicit moment polynomials as before. This is why ∂_t B is uniformly controlled on compact reciprocal and root-tube intervals even with U mismatch, without differentiating any integral with respect to graph count or using a noninteger probability distribution.

## Coefficient robustness with exact original tube boundaries

Allow each of the 36 p_(k,j) to change by at most 10^(-9), independently but **shared as polynomial coefficients at all counts**. The checker injects these signed affine error coordinates once, forms exact axis Bernstein control polynomials in (t,y), and rechecks the frozen rational tube boundaries from ALL_EVEN_INTEGER_THRESHOLD_MONOTONIC.md. The old log provides candidate rational brackets only; every endpoint sign, B_y sign and B_t sign is independently re-evaluated from the coefficient receipts. The four finite integer comparisons use strict disjoint directed root brackets at r=1,2,3,4. Over all formal real r≥4, the twenty closed reciprocal cells each certify two simple distinguished roots with B_t>0 and opposite B_y signs. By the robust physical phase theorem their roots match at the integer endpoints. The resulting analytic branches glue across each cell. No additional roots at real noninteger r are counted or needed.

There are 5192 exact affine control inequalities. For each signed Bernstein row let m be its lower support with no coefficient perturbation, and σ the sum of the absolute coefficients of the 36 perturbation symbols. At the frozen projected source box the first possible failure for this exact gate template occurs at min(m/σ), in (1.7,1.8)·10^(-9), binding the low left-axis witness for r in [11,12]. This is a sharp bound for direct support of these rows under this perturbation norm, not a physical failure threshold or an optimized choice of tubes. The certified 10^(-9) is strictly within it.

Direct differentiated interval enclosure uses
   r² dg/dr = −B_t/(y² B_y).
It gives finite upper and positive lower bounds for both magnitudes along the full formal r≥4 branches (exact outward rational intervals in the replay). Hence each discrete gap g_first(r+1)−g_first(r) and g_second(r)−g_second(r+1) is bounded above and below by its respective constants times 1/[r(r+1)] for every integer r≥4. This reinforces strict direction with a uniform scale and does not compare the locations of positive-source branches away from their axis entries.

## Physical numeric radius and scope

The prior fixed numerical side-source proof gives the exact finite-sample derivative majorant
   H=64·(10^46)^20·2^176·2^24·24!·(8!)²·16^7·10^20 < 10^1044
in each of 20 coordinates over a large local raw box. Applied to the 64 samples (r,ξ)∈{1,…,8}², max raw coordinate displacement ≤10^(-1089) changes each sample by at most 20H·10^(-1089). The fixed inverse-Vandermonde coefficient transfer bounds each normalized monomial difference by 10^28·1793² times that sample bound, which is strictly less than 10^(-9). The sum of all t-monomial errors in any c_k(t) is then ≤8·10^(-9)<10^(-6), so the already verified phase remains valid at this radius as well. This reuses the same quantitative Lipschitz proof, not additional width evaluation. Radius 10^(-1089) is sufficient, not optimized.

The shared-vector condition cannot be dropped merely from a pointwise phase theorem. For example, in the abstract polynomial problem, taking alternating tiny positive and negative constant polynomial offsets at successive counts preserves every per-count phase if offsets are small, but gives two distinct nearby limiting axis positions by simple-root continuity and a nonzero derivative to the constant offset. This can reverse adjacent drift once the original gap is order 1/r². No claim is made that those arbitrary independent offsets are physically attainable; this illustrates why joint coefficient control, not just a uniform per-count phase bound, is essential.


## Standalone scalar replay

    python3 axis_exterior_portable.py axis_exterior_portable.json

All 5,192 directed controls are recomputed from a hashed JSON of named, shared primitive affine coefficient boxes, signed coefficients and exact rational tube candidates. The input records the accepted downstream data, not independent per-coefficient limits; the executable requires only the Python standard library and no external files. It does not repeat the prior physical integrations. The weighted-width/external-source degree reduction is proved in the [fixed numerical source certificate](../ht-even-return-fixed-numerical-old-source-stability/README.md). The constant interval for the scaled first-gauge derivative is (0.065,6.484), and for the negative scaled second-gauge derivative (58.572,2660.539).
