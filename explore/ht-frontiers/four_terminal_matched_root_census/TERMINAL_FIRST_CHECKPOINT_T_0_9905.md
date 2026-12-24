# First finite checkpoint beyond .990 and predictor repair target
Author first slab t∈[.990,.9905] completed all rectangular signs and both seam contractions in group 0. Initial exact box reproduces .990 terminal. The .9905 seam Krawczyk center is (z,ξ)=(979639360970563/10^15,−1801927287896721/10^14), radii (1.6·10^-7,4·10^-5), with normalized residual approximately 2.66·10^-9 and derivative norm .037455. It is the same strict local terminal minimum. Later broad rectangles near .992,.993,.994 have at least one depth-24 directed conditional-J straddle; this is a nonpass only, not physical sign reversal. No branch claim beyond the first accepted slab unless subsequent explicit receipts are added. The deepest independent Watson branch reaches ε=.0375.

## Efficient repair: affine predictor tube and preconditioned residual, not J sign off the graph
Use w=(z,ξ), F=(H,Hξ), parameter k. Choose a rational center k0,w0 and rational predictor slopes a close to −F_w(k0,w0)^−1 F_k(k0,w0). With D=diag(r_z,r_ξ), centered path w_p(k)=w0+(k−k0)a, and rational preconditioner R close to (F_w D)^−1, use
Φ_k(u)=u−R F(k,w_p(k)+D u), |u|∞≤1.
If |k−k0|≤h, uniformly certify
||R F(k0,w0)||∞ + h sup||R (F_k+a_z F_z+a_ξ F_ξ)(k,w_p(k))||∞ + sup||I−R F_w(k,w_p(k)+D u)D||∞ <1.
The second term must be bounded by precombining each row of the shifted angular polynomials before interval evaluation; the cancellation is essential. For the last term similarly precombine the four entries with the identity before evaluation. One may subdivide k, narrowing predictor and correction boxes in tandem, rather than insisting on an off-graph sign over a large rectangle. This guarantees a unique exact fold per moving correction box and F_w nonsingular at it. If earlier H_z<0 guard is maintained, then Hξξ is nonzero at all folds, retaining strict-minimum orientation by continuity across exact seams. Use a small shared Krawczyk box inside both moving correction boxes at each seam. This is a proof recipe, not an executed repair. It does not imply global phase uniqueness outside the tube.

## Existing rectangular replay, first accepted slab only
Pinned scaled_u.json. Invoke group 0; the statement below stops after the exact first accepted slab instead of rerunning later attempts.
See [`terminal_finite_t0990_t09905.py`](terminal_finite_t0990_t09905.py).
Independent cold with `python terminal_finite_t0990_t09905.py scaled_u.json 0` passes the first local continuation and both seams. The next proposed predictor is not executed here; a failure of broad rectangular arithmetic after .9905 is not a physical obstruction.
