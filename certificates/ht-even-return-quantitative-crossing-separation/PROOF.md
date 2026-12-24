# Explicit separation of high-count crossing gauges and raw sources

The statements below hold uniformly over the direct36 shared monomial error tolerance 10^-9 and therefore over the previously proved physical 20-coordinate max-radius 10^-1089, with the same exterior/source conventions. Write y_ab=1/g_ab for the unique upper crossing of counts a<b, and U_ab for their common raw source there. At the possibly perturbed limiting first entry let z=z_H and A=h_t(0,z). For any integers 160≤r<s<q put
  d1=(q−s)/(r s q),  d2=(s−r)/(r s q).
Then
  (123/500)d1 < y_rq−y_rs < (87/5)d1,
  (123/500)d2 < y_sq−y_rq < (87/5)d2.
Equivalently the positive gauge gaps g_rs−g_rq and g_rq−g_sq are respectively between (41/2500)d_i and (87/65)d_i. The common raw source separation is likewise strict:
  (123/500)(q−s)/(s q) < U_rs−U_rq < (203/10)(q−s)/(s q),
  (123/500)(s−r)/(r s) < U_rq−U_sq < (203/10)(s−r)/(r s).
Each individual common source also lies above its limiting raw A by a controlled amount:
  (41/100)(1/r+1/s) < U_rs−A < 15(1/r+1/s).
These are uniform margins in the actual count gaps, not a false constant spacing as counts diverge.

## Quantified convex order and conversion

The portable direct36 check gives 41/50<h_tt<29 over the common critical strip of every relevant crossing. The auxiliary real-count continuation Xi(R,y) therefore satisfies 41/(50 R³)<partial_R² Xi<29/R³. Subtract (41/100)/R from Xi to get a convex function, and subtract Xi from (29/2)/R to get another convex function. Their short secants imply that at any fixed y in the strip the difference between consecutive normalized secants S_sq(y)−S_rs(y) is between (41/100)(q−r)/(rsq) and (29/2)(q−r)/(rsq). This follows exactly from the normalized secant of 1/R, which equals −1/(ab) between a and b. As the long secant S_rq is the weighted average of the two short secants with weights (s−r)/(q−r) and (q−s)/(q−r), its values at the two short-secant zeros are bounded with scales d1,d2 and opposite signs.

Uniformly along this strip each normalized secant has a y derivative with magnitude between 5/6 and 5/3. The checker uses the accepted chart and the implicit derivative bound at t≤1/160, integrating partial_R partial_y Xi=h_y−1−t h_ty. Its one-sided upper h_ty control gives the lower magnitude and the ordinary absolute estimate gives the upper magnitude. The mean value theorem between each short-secant zero and the long-secant zero proves the reciprocal gaps. Each product of the corresponding y coordinates lies in (13,15), yielding the displayed reversed g gaps.

For common raw sources, use the branch shared by those two crossings: count r for U_rs−U_rq, count q for U_rq−U_sq. Since H_y≤0 and H_h<0 on the chart, h_y≤0. The certified implicit derivative bound |h_y|<1/6 on the restricted t chart gives n≤−partial_y Xi(n,y)<7n/6. Multiplying the reciprocal gap bounds by these factors proves the two raw gaps.

Finally let t=1/r,u=1/s and write Xi(r,y)=r(z−y)+a1(y)+t K(t,y), where K is the integral remainder averaging h_tt with total weight 1/2. The exact pair crossing equation z−y=tu·D has D, K both in (41/100,29/2). Thus U_rs=a1(y_rs)+t K+u D. At t=0, a1′(y)=−y P_0″(z)/(6P_0′(z)) is strictly negative and satisfies |a1′|<11/2 by the exact scalar check, so a1(y_rs)>A and its increment is at most (11/2)(29/2)tu. Since tu/(t+u)≤1/320, these prove the claimed bound on U_rs−A.

## Leading factor without a bounded count ratio

Write F=h_tt(0,z)/2>0 for the same perturbed family. On the localized strip at the relevant pair crossings, |y−z|=O(r^-2) uniformly for all s>r and q>s. The compact chart with strict H_h sign gives bounded derivatives; hence partial_R² Xi=(2F+O(1/r))/R³ uniformly for every R≥r there. The same convex comparison now squeezes each reciprocal gap to (F+O(1/r))d_i. The secant derivative is −1+O(r^-2) by the exact reciprocal divided-difference formula and bounded h_tty, and the reciprocal-to-gauge factor is 1/z²+O(r^-2). Thus the leading universal factor for either gauge separation is F/z², i.e. (F/z²+O(1/r))d_i; the raw pair separation has leading factor F under the corresponding raw scales. This is uniform even with unbounded ratios or unit count gaps. No new source integration or periodic threshold drift is used.

Replay: PYTHONDONTWRITEBYTECODE=1 python3 check.py | cmp witness.log -
The included ratio.py and convex.py are the same pinned direct36 exact certificates. The checker suppresses their verbose diagnostics, verifies their bounds and evaluates only further scalar rational inequalities. Physical transfer dependency: https://github.com/lbotao399-stack/holomorphic-topological-feynman-diagrams/blob/research/ht-kernel-frontiers-20261220/certificates/ht-even-return-shared-exterior-threshold-drift/README.md .
