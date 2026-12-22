# Exact two-coordinate orientation of the practical nodal arc

For q∈[199/200,201/200], the actual unique positive root of S(W,qW) lies in 800<W_*(q)<825. Along this root arc, W_* is strictly decreasing and Z_*(q)=qW_*(q) is strictly increasing. The [independently certified W drift](J0_HALF_PERCENT_NODAL_DRIFT.md) is −3211<W_*' <−33. The new bound is
  Z_*'(q) > 70/83 > 0.
Consequently the physical two-coordinate conditional slice has S_Z>0 and S_W|_Z>0 at every root on this arc. This determines the orientation of the actual local zero curve through all practical rays. It is not a statement of angular pointwise monotonicity away from the nodal curve, positivity in the whole quadrant, or total J(0) sign.

Use ε=1/W, h=200(q−1), ξ=ε−13/10560 and T=W y. At a zero of S=√q W^(−7/2) E, W_*'=200 W_*² E_h/E_ε; fixed normalization prefactors do not contribute at the zero. In the previous signed drift proof E_h/E_ε=I_h/I_ε, where I are full stripped derivative integrals sharing the same compact Jacobi denominator and I_ε>0, I_h<0. The new exact proof shows the single combined full signed inequality
  166000 I_h + I_ε > 0
uniformly over the complete ε×h bracket. This avoids dividing the separate loose interval bound for the W drift. It implies
  Z_*' = W_* + 200 q W_*² I_h/I_ε
       > W_* [1 − 200 q W_*/166000]
       > 800 · (166000−165825)/166000 = 70/83,
because q≤201/200 and W_*<825. Also ∂_q S at fixed W has sign of E_h at the root and E_h>0 (fixed physical multiplier C<0, I_h<0); hence S_Z=W^(-1)∂_q S>0. Differentiating S(W_*(q),Z_*(q))=0 gives S_W|_Z=−S_Z Z_*'/W_*'>0.

The exact checker reconstructs the same actual signed thin-ε/full-q jets used in the drift theorem, through order 20, authenticated by 325 triangular raw values and four off-grid checks. Use the genuine common-denominator polynomial numerator P=N_ε+166000 N_h, not separate extrema or extrapolation of a q difference. Since ε differentiation consumes a thin slot, retain the combined signed jets through degree 19 and include the complete degree-20-and-higher remainder. This remainder is bounded coefficient-by-coefficient in y by the weighted absolute majorants on |ξ|≤1/8 and |h|≤1; the bound exactly accounts for both linear factors and uses the previous degree/radius derivative estimates. The same packed integer obligations and baseline normalization as the drift checker apply.

The signed common denominator remains Ψ^(41/2)L^16Q^13 times the compact fixed Jacobi measure. The verifier tests direct coefficient positivity where available, otherwise uses the full signed integral, with exact linear-Taylor positive-weight endpoint moments, rigorous second derivative and outward square-root bounds. The single entire parameter box passed, with κ=166000; no truncated cell covering or untested practical q values. Combined PASS does not require a pointwise sign claim: only the signed integral of P is asserted.

Replay AFFINE_JSON LAYER_MANIFEST_JSON SIGNED_GRID_CJS < PRIVATE_STREAM. Author EXIT0, 443.071 s, peak RSS 1,221,796 KiB, process caps 1200 s and 3 GiB address space. It prints the complete-box κ=166000 PASS without private coefficients. Exactly one bounded combined test was run; the previous independent global root and drift theorem supply the stated premises.

Independent replay exited zero in 418.752 s with peak 1,221,004 KiB; `combined q drift 166000 1 1 1` confirms the entire parameter box. Run `python J0_HALF_PERCENT_NODAL_ORIENTATION.py AFFINE_JSON LAYER_MANIFEST_JSON SIGNED_GRID_CJS < PRIVATE_STREAM` with the same authenticated inputs; private arrays are excluded from this packet.
