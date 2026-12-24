# Exact nodal drift on the whole practical half-percent band

Let W_*(q) be the [already certified](J0_GLOBAL_HALF_PERCENT_POSITIVE_RAY_UNIQUE_ROOT.md) unique positive root of the actual fixed-source conditional fiber S(W,qW), for q∈[199/200,201/200]. It is simple and lies in (800,825). The exact result here is
  -3211 < dW_*(q)/dq < -33
throughout the band. Thus increasing Z/W strictly lowers the nodal W, and the total W decrease across the band exceeds 0.33. This is a conservative rigorously certified interval rather than a fitted slope. No sign of d(qW_*)/dq or of total J(0) is asserted.

Use ε=1/W, h=200(q−1), ξ=ε−13/10560, and T=W y. The physical normalization is
 S(W,qW)=sqrt(q) W^(-7/2) E(ε,q).
At the root E=0; differentiating this zero identity yields
 W_*'(q) = W_*² E_q/E_ε = 200 W_*² E_h/E_ε.
Thus neither a derivative of sqrt(q) nor of W^(-7/2) incorrectly contributes at the zero. The integer-cleared projective shape coordinates (65+52800ξ,52800y,52800,52800+264h) use a fixed positive common scale. Under the actual signed convention E=C times the stripped integral, C<0, but that same constant cancels in the derivative quotient. This derivative is with respect to q at fixed shape ε on the integral side and along the genuine rooted ray on the implicit side.

For each of j=h,ε, construct the exact derivative numerator
 N_j=2 R_j ΨLQ−R(39 Ψ_j LQ+30 ΨL_j Q+24 ΨLQ_j).
Here R is the same signed integer-cleared F6 and the three geometric factors have fixed positive denominator clearings. The differentiated compact integral has common denominator Ψ^(41/2)L^16Q^13 and fixed Jacobi weight t^(1/2)(1−t)^(7/2). Positivity of compact denominator floors and holomorphy justify differentiation under the integral. The two derivatives use exactly the same angular geometry and clearing, not different source normalizations.

Keep the full polynomial in h and exact signed ξ jets of R through order 20. Their raw reconstruction uses 325 triangular integer nodes, adaptive order truncation by total degree≤24, four off-grid full-jet checks, and exact padded determinant contractions. The balanced power-of-two raw packing, and subsequent three-axis GMP packing with proven no-alias coefficient bound, are the same as in the independently frozen half-percent thin-ε derivative checker. Differentiation in h preserves all 21 thin coefficients; differentiation in ε lowers the available jet by one. Coordinate-resolved weighted tails of orders 21 and 20 respectively are bounded by the Pochhammer majorants at |ξ|=1/8 and |h|=1. This uses the original signed R for all retained terms; the absolute shape majorant is used only on the explicitly omitted higher ξ tail.

On the single closed slab h∈[-1,1], |ξ|≤1/52800, convert both signed numerators and their common positive denominators to compact Bernstein coefficients in t with rigorous parameter intervals. The h derivative is **mixed** (30 strictly negative and 44 strictly positive padded coefficient intervals); its total sign is not a pointwise inference. Use 128 exact dyadic t panels with signed interval multiplication and outward integer square roots. The lower bound on the stripped ε derivative integral is strictly positive, and the upper bound on the stripped h derivative integral strictly negative. Both are computed with identical denominator scales; the positive numerator scales are restored as exact rational ratios. Dividing these disjoint-sign intervals, multiplying by 200 W² with 800<W<825, and taking explicit integer bounds gives the stated strict interval. Strict inequalities hold at the actual root even if rounded rational slope bounds meet an integer, because the root's W coordinate is strictly inside the endpoint bracket and the derivative ratio is strictly negative.

Replay AFFINE_JSON LAYER_MANIFEST_JSON SIGNED_GRID_CJS < PRIVATE_STREAM. Author EXIT0, wall 504.953 seconds, peak RSS 1,221,496 KiB (~1.165 GiB), per-job 1200 s wall and 3 GiB address-space caps. Exact terminal line: PASS practical nodal W_*(q) derivative signed -3211 -33 slabs 1. All signed derivative integrations and the quantitative ratio are new work, not a repeated root-count check, and no private coefficient arrays are printed.

The independent run also exited zero, 453.010 s and peak 1,196,496 KiB, with the same strict output. The protected original arrays are not included here. Run `python J0_HALF_PERCENT_NODAL_DRIFT.py AFFINE_JSON LAYER_MANIFEST_JSON SIGNED_GRID_CJS < PRIVATE_STREAM` with authenticated inputs.
