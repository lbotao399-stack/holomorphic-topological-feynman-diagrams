# Uniform large-count upper and lower limits on the entire high-gauge half-ray

Use one shared physical exterior/source vector in the already verified 20-dimensional raw radius 10^(−1089), or any shared perturbation of its 36 normalized triangular monomial coefficients by at most 10^(−9). Put y=1/g, so 0<y≤2 is the whole physical half-ray g≥1/2, with y=0 its separate algebraic infinite-gauge endpoint. Let R=P_0 and S=∂_tP_t|_(t=0), t=1/r. Write z_lo<z_hi for the two positive simple zeros of R. Define the common correction functions
  A_i(y)=−[S(z_i)+(y²/12)R″(z_i)]/R′(z_i), i=lo,hi.
All constants below are uniform over y and the entire shared coefficient/exterior box. No new integration or estimates at a sampled gauge are used.

## Upper branch

For every integer r≥65536 the upper scaled raw source w_hi=ξ_hi/r exists throughout 0<y≤2 and
  |w_hi−(z_hi−y)−A_hi(y)/r| ≤ 7846/r²,
  6.891 < A_hi(y) < 36.432.
This gives uniform convergence to z_hi−1/g on the whole half-ray, and raw ξ_hi=r(z_hi−y)+A_hi(y)+error bounded by 7846/r. At y=0 use the true pure limiting root of P_t and precisely the same estimates. In particular the infinite gauge limit can be taken first or jointly with r→∞ at the scaled-root level. The positive first correction agrees with the proven above-limit count ordering. Upper raw values themselves grow, rather than converging to a finite limit, throughout this half-ray.

## Lower virtual and physical statements

For all formal y∈[0,2], including where the lower branch is absent, a unique small analytic continuation h_lo(t,y) is certified for 0≤t≤1/65536; its scaled raw source is w_lo^virt=h_lo−y. On the entire half-ray
  |w_lo^virt−(z_lo−y)−A_lo(y)/r| ≤ 65871/r²,
  −30.253 < A_lo(y) < −.010807.
This is a virtual algebraic branch, not permission to count a nonpositive value as a physical zero. Its positive part is physical only when positive.

A much sharper all-half-ray statement for the physical lower branch uses the nonnegative diagnostic W_lo equal to the physical scaled lower root **when present**, and equal to zero otherwise (zero here means missing root, not a counted axis zero). For all integers r≥50,
  |W_lo − max(0,z_lo−y+A_lo(y)/r)| ≤ 2.825/r².
Indeed for 0≤y≤1/250 we check a narrower lower tube to t=1/50 and have an unclipped virtual error ≤2.825/r² with −.013801<A_lo(y)<−.010807. The map v↦max(0,v) is 1-Lipschitz. For y≥1/250 neither a lower physical root nor a positive approximate expression exists: the entire actual low-axis entry family lies below 1/250, z_lo<.003962, and A_lo is negative on the full band by the direct check. This proves uniform convergence W_lo→max(0,z_lo−y) without pretending the physical positive-root domain is fixed in r; the second-entry onset law describes its moving boundary. At the separate y=0 endpoint the pure polynomial's lower root is positive with the same sharper expansion. For all sufficiently large r the formal root exists even beyond the physical domain; if it crosses the axis, this is a birth of a new positive branch, not a new sign for the virtual monotonic direction.

## Proof of explicit uniform remainders

Let F(t,h,y)=G_t(h−y,y). Its exact centered-polynomial representation has t-linear term S(h)+y² R″(h)/12, because μ₂=t/6 and μ₄,μ₆ start at powers t²,t³. At t=0 its derivative in h at the simple root is R′, proving the formula for A_i. Use the same exact affine source coefficients and inject a separate ±10^−9 symbol into each normalized triangular monomial. For each displayed parameter range choose closed rational h brackets:
* virtual low: [.003,.0041] on 0≤t≤1/65536 and 0≤y≤2;
* sharper low: [1191/327680,327/81920] on 0≤t≤1/50 and 0≤y≤1/250;
* high: [3.630,3.868] on 0≤t≤1/65536 and 0≤y≤2.

Directed tensor Bernstein bounds provide strict signed opposite endpoint heights and a uniform positive lower bound d for |F_h| of fixed sign throughout each box. Therefore the root exists uniquely in each bracket, is smooth/analytic up to all parameter faces via local implicit continuation, and those virtual-low and sharper-low roots agree in their overlap. With M=sup|F_t|/d one has |h_t|≤M, and implicit differentiation gives
  |h_tt| ≤ [sup|F_tt|+2M sup|F_ht|+M² sup|F_hh|]/d.
Use exact directed Bernstein extrema for the four partials on each full box. Dividing the right side by two gives an exact upper bound on the uniform Taylor remainder coefficient; the three certified padded bounds are respectively 65871, 2.825 and 7846. Separately isolate each limiting simple root and evaluate F_t and R′ on that limiting h bracket and the appropriate y strip, giving the strict intervals for A_i without numerical fitting. This derives the stated uniform rate on a closed bounded y interval, hence also for gauges tending to infinity without requiring a uniform expansion in unbounded g itself.

At each physical integer the upper h tube represents the upper positive root by the existing phase proof. The virtual low root has positive raw scaled w exactly before its low reciprocal axis zero: it starts positive at y=0, any zero w lies on the known axis, and there the crossing has derivative −B_y/F_h<0 in y. The other (high-y) axis zero is outside [0,2] for every certified count. This justifies the diagnostic W_lo without assigning physical meaning to unphysical negative roots.

Replay with standard-library Python: python uniform_gauge_limit_portable.py axis_exterior_portable.json. It uses the sibling portable common algebra modules finite_gauge_portable.py and axis_exterior_portable.py; the small affine scalar JSON is checksum pinned. No graph computation, quadrature, source evaluator or external publication.
