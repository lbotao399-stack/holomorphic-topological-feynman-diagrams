# Frozen moderate-p Taylor certificate (no execution)

Uniform rectangle lambda in [1,2], h in [1/5,1]. Each exact rational
whole leaf requires H>0, and then either strict J>0, strict J<0, or
strict DJ<0. The last case ensures any critical point there is simple
downward. If the entire cover passes, there can be at most one critical
point in this closed rectangle at fixed lambda. No assertion of
existence without endpoint signs, nor any claim across the omitted
1<h<27 region, follows from passing.

Use n<=40 in the same exact half-moment expansion. Split the omitted
Taylor degrees by parity. At odd n=41 the recurrence gives
|a_41| <= 2/20!, since c<2 and each (2k+1)/2 exceeds k. At even n=42
the bound is exact: a_42=1/21!. For 0<=h<=1 and derivative degree
m<=3, each term has absolute envelope (n+1)(n/2)^3 |a_n|. The
envelope ratio on increasing n by two is
 ((n+3)/(n+1))*((n+2)/n)^3*2/(n+2),
decreasing from n=41 and below 1/8. Thus the combined tail per mode is
 (8/7)*(2*42*(41/2)^3/20! + 43*21^3/21!) < 1e-12.
Summing modes costs <4, and the omitted j>=13 factorial tail stays
the same. The fixed-point arithmetic and modality source guards are
unchanged. No integration quadrature or sampled point admission.

Adaptive bisections from a fixed 16x16 rational cover, max depth 8
and 8192 visits. Stop at first unresolved terminal leaf/cap. Check
manifest and capture fresh log; only after Go run one process:
  (ulimit -v 524288; TIMEFORMAT='elapsed=%R'; time timeout -k 1s 20s python3 -I check.py)
No rerun, publication or extension.
