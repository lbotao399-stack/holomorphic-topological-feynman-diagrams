# Earlier and sharper uniform upper-source expansion

On the same fixed signed even-path family, with any one shared physical exterior/source in the certified raw radius 10^(−1089) (or, more generally, under the sufficient 10^(−9) bound on shared triangular coefficients), the whole high-gauge half-ray y=1/g∈[0,2] admits the same upper scaled-source expansion
  w_hi = z_hi−y + A_hi(y)/r + error,
  A_hi(y)=−[S(z_hi)+(y²/12) R″(z_hi)]/R′(z_hi).
Here y=0 is the separate algebraic g=∞ endpoint, R and S are the limiting pure polynomial and its first reciprocal-count derivative, and w_hi=ξ_hi/r at physical r. The previously proved 6.891<A_hi(y)<36.432 remains valid. The expansion has the following **uniform** error bounds, with no new quadrature:

| all r at least | error bound |
|---:|---:|
| 16 | 1531/r² |
| 32 | 210/r² |
| 64 | 79/r² |
| 128 | 50/r² |
| 256 | 40/r² |
| 1024 | 34/r² |

Thus even the r≥16 cutoff improves both the previously certified r≥65536 applicability and its earlier overestimated constant 7846. At r≥64, for example, the normalized first-order remainder is strictly below 79/4096 throughout the gauge half-ray. For raw ξ the same constants divide r rather than r². This is not a finite-count crossing or gauge-threshold location result and does not replace the separate lower physical clipped estimate.

## Root-conditioned Taylor derivative

Set t=1/r, h=w+y and F(t,h,y)=G_t(h−y,y), as before. The entire upper-root tube has h>0, so dividing its equation by h^6 makes no algebraic change of zeros. For L=F/h^6 define
  E=hF_h−6F,
  E_t=hF_ht−6F_t,
  J=h²F_hh−12hF_h+42F.
On a zero of L,
  h_t=−hF_t/E,
  h_tt=−[hF_tt+2E_t h_t+(J/h)h_t²]/E.
These identities follow by implicit differentiation of L, using L_h=E/h^7, L_t=F_t/h^6, L_ht=E_t/h^7 and L_hh=J/h^8. In particular this is a root-conditioned estimate with the dominant height dependence canceled *before* independent derivative bounds, not a point-only division of numerical values.

For each proposed r cutoff take the full closed box t∈[0,1/r_min], y∈[0,2], h∈[h_lo,h_hi] with fixed rational witnesses as in the verifier. Exact signed endpoint height controls and E<0 on that full box give a root with downward F_h at each candidate zero. There is only one such root within the bracket: two downward simple zeros would force an intervening nondownward zero. This identifies the continued upper root (and the physical highest positive root at each actual count). Let d be the strict lower bound of −E. The exact tensor Bernstein upper bound
  M=h_hi sup|F_t|/d
controls |h_t| on the root. Then
  sup|h_tt|/2 ≤ [h_hi sup|F_tt|+2 sup|E_t| M+sup|J| M²/h_lo]/(2d).
The solver obtains the six exact uniform caps from these rational controls. The root at t=0 is z_hi, and its first derivative is A_hi(y); Taylor's theorem on the whole box yields the asserted remainder. Bounds apply to all physical integer counts and the specified formal reciprocal-count continuation, with no fictitious distribution at noninteger r.

Replay: python uniform_upper_earlier_portable.py axis_exterior_portable.json (the two existing sibling portable scalar modules provide common polynomial arithmetic). No graph-width integration, source-evaluator run, root fitting, or external publication.
