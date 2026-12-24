# Unique transverse crossings for all pairs s>r≥90

For the fixed-exterior physical family, any integers s>r≥90 have exactly one intersection of their upper positive-source branches in their common physical domain in g∈(.2,.5). The intersection is transverse. There is no ratio restriction on s/r. This is a sufficient cutoff for pairwise crossing only; the separate no-triples threshold remains 400.

Use t=1/r, h=xi/r+y, y=1/g, H(t,h,y) and the accepted correlated affine source model. Exact tensor Bernstein on t∈[0,1/90], h∈[3.6,4.1], y∈[2,4] proves H positive and negative at the two h-faces respectively, plus H_t>0, H_h≤−1900, H_y≤0 and H_hh<0 throughout. The diagonal sample at y=4 is negative. The simple smooth implicit solution h(t,y) therefore exists on the whole t,y rectangle, with v=h_t>0 and u=h_y≤0. Its unique high axis entry Y(t) lies in (2,4), since h(t,2)>3.6, H(t,4,4)<0, and h_y−1<0. It identifies the physical high axis by the accepted all-count phase. At the entry Y′(t)=−H_t/(H_h+H_y)>0, so if s>r then Y(1/s)<Y(1/r). Thus at the high-count entry the smaller-count upper source remains strictly positive. No additional common positive domain occurs at 4≤y<5 by the physical phase.

For fixed y, continue the raw source as Xi(R,y)=R[h(1/R,y)−y] for real R≥90. This is auxiliary, not a real-number loop count. On y=2, the count derivative is h−2−t h_t>0 by a strict rational lower bound. For all y∈[2,4], its y derivative is h_y−1−t h_ty. The exact implicit mixed derivative is
  h_ty = −(H_ty+H_th h_y+H_hy h_t+H_hh h_t h_y)/H_h .
Since H_hh<0, h_t>0 and h_y≤0, the final numerator term is nonnegative and can be omitted in a **lower**, not absolute, estimate. With M_ab an absolute upper bound on H_ab, and L_t,L_y absolute bounds on h_t,h_y, this gives
  h_ty ≥ −(M_ty+M_th L_y+M_hy L_t)/1900 .
The checker verifies the right-hand majorant times max t is <0.924. Consequently partial_R partial_y Xi<0 on the full rectangle. Thus, integrating in R between r and s, the raw difference Xi(s,y)−Xi(r,y) is strictly decreasing in y even as s/r approaches one. This one-sided estimate deliberately avoids a crude absolute h_ty bound that loses the sign of H_hh h_t h_y.

The raw difference is positive at y=2 by count monotonicity there and negative at Y(1/s), where the larger count has source zero and the smaller count remains positive. This proves a unique transverse positive crossing in the physical common domain. The proof makes no convexity-in-count claim at this lower cutoff.

Replay: PYTHONDONTWRITEBYTECODE=1 python3 certified.py | cmp witness.log -
Standalone standard library on the pinned affine JSON. No raw grid, quadrature, or moment build.
