# Earlier, sharper uniform clipped lower-source expansion

Use the same shared physical exterior and old-source box (raw coordinate max radius 10^(−1089)), or the common triangular polynomial coefficients independently perturbed by at most 10^(−9). Let y=1/g0∈[0,2] (the separate y=0 pure/infinite-gauge endpoint is allowed algebraically), t=1/r, and z the lower positive limiting root. With the already defined first correction A(y)=−[S(z)+(y²/12)R″(z)]/R′(z), define the nonnegative diagnostic W_lo: the actual lower scaled source ξ/r when it is strictly positive, or 0 when the physical lower branch is absent. Zero in this diagnostic never counts an axis root.

The following uniform bound now holds at **every positive integer count** and every g≥1/2:
  |W_lo−max(0,z−y+A(y)/r)| < .471/r².
Stronger nested bounds are available:

| cutoff for all larger integer r | coefficient of 1/r² |
|---:|---:|
| 16 | .470 |
| 32 | .411 |
| 50 | .372 |
| 256 | .318 |

At actual r=1,2,3 the individual coefficients are .012,.021,.028 respectively. This supersedes the earlier uniform 2.825/r² bound only from r≥50. The estimate is robust right at a regime change: clipping is applied to the expansion as well as to the branch. Raw scale estimates follow by multiplying the displayed bound by r, not by assuming a positive branch at gauges where it does not exist.

## Twenty-three reciprocal cells, signed remainder, exact cumulative integration

Only y∈[0,1/250] needs an estimate. All observed physical lower-axis thresholds are below 1/250 even after the shared perturbation, while z<.003962 and A(y)<0 on full y∈[0,2]. For larger y both W_lo and the clipped approximation identically vanish. On the small y interval, begin with the already-certified widened small-root brackets for the twenty reciprocal-count cells from SECOND_GAUGE_COUNT_ORDER.md. Replace the largest-count tail [50,∞] by four rational cells [50,80],[80,128],[128,256],[256,∞] with tighter h brackets. At every t in each entire cell, exact affine Bernstein signs prove a unique h root within its bracket by F_h>0 and opposite endpoint heights. Neighboring brackets overlap, so their unique analytic branches join; this is the same lower virtual root as before on their overlaps. It is not counted as physical when h≤y.

On each box the analytic implicit derivative satisfies
  h_t = −F_t/F_h,     h_tt = −[F_tt + 2F_ht h_t + F_hh h_t²]/F_h.
In each cell set M=F_t/F_h with the exact signed enclosure (both F_t and F_h positive). Enclose the signed combination F_tt−2F_ht M+F_hh M² before taking the larger absolute endpoint of −that combination/F_h. This matters: independently bounding the sum of absolute derivative terms discards substantial cancellation. Let c_j be the resulting h_tt absolute majorant for t in the jth cell. All estimates are joint over y and affine coefficient uncertainty.

The Taylor remainder for h at t satisfies
  |h(t,y)−z−A(y)t| ≤ ∫_0^t (t−s)c(s) ds,
where c(s)=c_j on each directed reciprocal cell. For t in a cell [a,b] with current constant c, the prefix expression divided by t² is exactly
  c/2 + D/t + E/t²,
  D=Σ_(earlier I) (c_I−c)|I|,
  E=−Σ_(earlier I) (c_I−c) ∫_I s ds.
In the first cell this is simply c/2. In every later cell an extremum occurs only at an endpoint or at the one rational candidate t=−2E/D, when interior. The replay tests those points exactly and keeps the running largest prefix bound, obtaining .471 on the whole [0,1/4] formal interval and the nested sharper cutoffs above. This uses all earlier reciprocal intervals in each Taylor remainder; no local second derivative bound is falsely applied across untested intervals. Clipping the two scaled-source expressions with max(0,⋅) cannot increase the difference.

For the actual r=1,2,3 discrete values (not formal interpolation through t∈(1/4,1]), directed widened h brackets are checked on the full small y band. Together with the limiting z bracket (.003885,.003962) and signed correction −.013801<A(y)<−.010807, they bound r²|h−z−A(y)/r| by .012,.021,.028, respectively. The same 1-Lipschitz clipping applies. This extends the complete physical result to every positive integer without making an unsupported noninteger-count statement below r=4.

Replay: python lower_clipped_earlier_portable.py axis_exterior_portable.json with the existing sibling finite_gauge_portable.py and axis_exterior_portable.py. Directed candidate brackets and all input coefficients are checksum pinned via the compact 8KB source scalar projection. Standard-library exact arithmetic only; no new graph computation or quadrature. Proof is internal.
