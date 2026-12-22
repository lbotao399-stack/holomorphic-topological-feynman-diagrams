# Positive curvature at an actual width and an explicit convex collar

For the full fixed compensated Gaussian profile, at w₀=400/253 independent directed replay enclosed

  0.08178009 < F''(w₀) < 0.12499829.

The same replay does not give a sign of F'(w₀). A separate exact uniform bound |F'''|<2100 on [25/16,50/31] implies F''>0 for |w−w₀|≤1/26000, since 2100/26000<0.08178009; the collar is inside that band. There is therefore at most one stationary point in this collar. No claim is made that this collar contains the minimum previously established in (20/13,5/3).

## Exact source and geometry

Use native modes j≤50 and exact common R_j(z). For n=2j, t=A/B=253/400, z=p/d:
 s= n/t−2tz = (n B²d−2A²p)/(A B d); 
 μ'_n=s μ_n and μ''_n=(s²−n/t²−2z) μ_n.
The production code forms exact signed BigInt score numerators, then directed ΣR_j μ, ΣR_j μ', ΣR_j μ'' separately, using the same certified scalar source h moments. No overflow or relative denominator convention changes; old MU exponent-domain ceiling 144 still holds. Readout is I'=∫(M_t U+M U_t), I''=∫(M_tt U+2M_t U_t+M U_tt). Include C_D in U only.

A **second** t-dual over second-order r or scaled s angular jets produces actual A, A_t, A_tt and mixed derivatives. Positive square roots differentiated by e.g. (sqrt v)_t=v_t/(2sqrt v), twice derivative v_tt/(2sqrt v)−v_t²/(4v^(3/2)); each coefficient itself is a directed spatial jet. Centered s midpoint cell rigorously encloses A and its first two t derivatives, and exact radial K0, K1 moment times value/slope combine with the tighter monotonic quadratic spread (b/a)^8·(h²/12+10^-28)·K0, valid for both signed derivative angular functions. No sign inference from the previous centered-t partial pilot. Exact radius head uses A_0, A'_0, A''_0=−81 exp(−1/t²)/(16t³) and their independently audited error allotments. Original derivative term C_D included only in U, consistently with physical z Peano proof.

The full derivative run uses 96 source cells per log octave, exact dyadic z closure (2^-16,96), radius head b=1/2048, cap r≤24, then exact source count/z/r omissions. Geometry cap 390s, total cap 490s in script; use fast attached cloud rather than extrapolate hosted pilot. Direct check emits both I' and I'' with pads and their correctly transformed F' and F''.

## Exact pads

* I'' uniform analytic pad .083 proven for entire [31/50,16/25], which contains this point, see the independent curvature-budget note and executable `check_right_curvature_analytic_pads.cjs pad`. It accounts for outer z Simpson, truncated source/radius/count tails and radius head approximations. Nodal source scalar and geometry inclusions stay in the runtime intervals.
* I' at t=.6325 uses original U_t bound 37 (same rational argument on [31/50,16/25]), same derivative radius head (|A_t−A'_0|≤1700r+8800r² and |A−A_0|≤48r+160r²). For omitted j≥51, score conditional mean bound E|s|≤.82n via q and γ at this t, using sqrt(n+2)≤n/10. z late uses n≥λ/2 shape bound .006 and Poisson E|s|≤.8z, low-count score ≤2tz and Chernoff. Independent exact rational ledger `check_right_point_gradient_pad.cjs` uses positive exp series reciprocal for the tail, returns exact aggregate <.000917771; choose .00093 with slack. No signed sampling used to determine either pad.



## Reproduce

Generate the original source bank with `node export_native_bank_for_medium_block.cjs > bank.json`. Run `node check_right_curvature_400over253.cjs bank.json "$PWD/certified_scalar_source_table.cjs"`. The two pad audits and `node check_right_third_derivative_collar.cjs` can run separately.

```json
{"rMS":45856,"zMS":62691,"nd":4339,"rPanels":562,"angMax":[0.00021012657542137628,0.0029963392665858395,0.27043975702971845],"radMax":[0.0005801783021346107,0.014620466310500865,2.215818155249228],"maxWidth":[0.00045973161104806426,0.01090540372154817],"pad":[0.00093,0.083],"I":[[-0.002738765384908717,0.00046574546445493506],[0.6055827300163881,0.6936061587817581]],"final":[[-0.003668765404982092,0.0013957454845283104],[0.522582729980856,0.7766061588172902]],"Fprime":[-0.0005583767245632655,0.0014677125501789507],"Fsecond":[0.08178009824550336,0.1249982817594125],"FsecondSign":"POS","scalarMS":1379,"sourcePrepMS":1403,"anchors":60,"elapsed":111332}
```
