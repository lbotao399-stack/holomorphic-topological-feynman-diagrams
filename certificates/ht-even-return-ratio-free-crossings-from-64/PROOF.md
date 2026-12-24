# Ratio-free pairwise crossing down to count 64

Every pair of integers s>r≥64 in the fixed-exterior even-path family has one transverse intersection of their upper positive-source branches on the common physical domain in g∈(.2,.5). No ratio restriction or convexity extension is claimed. The separate no-triples theorem still uses r≥400.

The same one-sided mixed derivative argument as the previous count-90 proof becomes stronger in the tilted chart h=x+8t, x∈[3.6,4.1], t∈[0,1/64], y∈[2,4.2]. For every derivative used below, first differentiate the original polynomial H(t,h,y) in its original variables, then substitute h=x+8t in that derivative. This is not differentiation at fixed x in place of fixed h. Exact affine tensor Bernstein gives positive and negative signs at the lower and upper tilted faces, respectively. Hence the smooth implicit solution h(t,y) exists throughout. It also gives H_t>0, H_h≤−3362, H_y≤0 and H_hh<0 throughout the chart.

The diagonal sample H(t,4.2,4.2) is strictly negative. For a t where y=4.2 lies above the tilted chart this already follows for the **root position** from the upper face being below y=4.2; otherwise the monotone H_h and signed sample locate the root below it. The lower tilted face is always below 4.2 and the h-root is always above 2. Thus h(t,y)−y has one zero between 2 and 4.2 because h_y≤0. By the accepted physical phase it is the actual upper entry. It increases strictly with t since H_t>0 and H_h+H_y<0 on the diagonal zero. Consequently when r<s, the lower count still has positive source when the larger count enters.

In the exact mixed derivative formula
  h_ty = −(H_ty+H_th h_y+H_hy h_t+H_hh h_t h_y)/H_h,
the final numerator term is nonnegative and may be omitted for a lower bound since h_t>0, h_y≤0 and H_hh<0. With absolute derivative bounds M_ab and L_t,L_y bounding h_t,h_y, the exact tested correction t_max (M_ty+M_th L_y+M_hy L_t)/3362 is <0.844<1. Therefore the auxiliary real-count derivative partial_R partial_y Xi=h_y−1−t h_ty is strictly negative for every R≥64 on the chart. Its value at y=2 has ordinary count derivative h−2−t h_t≥3.6−2+t(8−L_t)>0 by the exact lower bound. For any s>r the raw difference is thus strictly decreasing in y, positive at y=2 and negative at the larger-count axis entry, proving the unique transverse crossing. The physical high branch is absent elsewhere above its axis entry; no real noninteger count is given a physical interpretation.

The same fixed chart at r≥56 gives an unresolved one-sided mixed-derivative upper bound greater than one, while its face/axis signs still pass. That is a limitation of that sufficient certificate, not a contradiction of the physical statement.

Replay: PYTHONDONTWRITEBYTECODE=1 python3 certified.py | cmp witness.log -
Standalone standard-library exact scalar replay, pinned affine JSON, no raw grid, moment build, or quadrature.
