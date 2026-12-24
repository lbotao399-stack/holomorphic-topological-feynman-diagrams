# Exact c=1 apparent-divisor test: one prior loop is necessary and sufficient

For the three penultimate maximal units U_i of period_w6_full_analytic_weight_drop_by_forbidden_letter.md, c=1 is removable on the positive sheet. Set h(c)=c/(1+c) and write U_i as the fixed gamma integral of N_i(gamma) dgamma/(gamma+h(c)); the orientation is infinity to zero. Near c=1, Re h is uniformly positive. Subtract the same integral at a fixed c near 1: the difference of kernels is O((1+gamma)^(-2)). The N_i prefixes have at most polylogarithmic growth at 0 and infinity. Thus the difference is absolutely convergent and locally holomorphic by parameter domination, and the common gamma finite part adds only a c-independent value. Principal monodromy at c=1 vanishes exactly.

The analytic symbol database from the cited note has 244 words containing c=1; none start at c=1. Restricting to first two chronological letters (0,1) leaves 62 rows and already rank three, with exact rows:
(0,1, 1,-1, 1,-1, 1,-1) [-1, 0,1]
(0,1,-1, 1, 0, 1,-1,-1) [ 0,-1,0]
(0,1, 0,-1, 0,-1,-1,-1) [ 0, 0,1]
Determinant +1. For rational R_i(c) not all zero, taking successive monodromy differences Delta_0 then Delta_1 on sum R_i U_i gives a nonzero maximal length-six symbol. The other six ordered differences in one of those rows recover its rational coefficient times (2 pi i)^8. A contribution of total weight <=7 cannot cancel it. Since the principal branch's local Delta_1 is zero, this is genuinely nonzero c=1 monodromy on a branch reached by one c=0 loop. Hence the minimal number of preceding loops needed to detect the divisor in any nonzero rational combination is exactly one. Prefix (-1,1) also has 62 rows and the corresponding top rows are negatives.

Replay with `node scripts/period_w6_c1_apparent_single_prior_loop_replay.cjs`, which uses the existing exact generator. Filter its returned rows with w.startsWith("0,p1,"); assert length 62 and total returned rows 244; assert no raw row startsWith("p1,"); then find the three displayed vectors. Counts and rows were replayed exactly in JS.

This settles the complete top unit space for the shortest off-principal test and demonstrates a real gap between principal removability and descent. It does not compute the lower-weight constant of the full integrated W6 expression or close the ordinary-MZV filtration issue.