# Directed full positive Z,W integral at fixed raw X=Y=1

This is the actual signed physical n10 graph, with the fixed common phase/geometric factor stripped, original raw X=Y=1, and the seven independent positive axes integrated over their whole domains. See the companion `definite_wz_full_positive_signed_slice_x1y1.md` for simple strict pointwise sign independent of the present algorithm.

Exact directed interval:
```
lo = -25267247063613437431467454091191112829920397945646601
hi = -21323925212891233373585548270992254098570436280142731
denom = 10^12 × 95780971304118053647396689196894323976171195136475136
```
Approximately [−2.6381e−13, −2.2263e−13] with the written decimal endpoints intentionally rounded outward.

On a dyadic cell, restrict all Bernstein controls outward using the positive binomial blossom and exact rational coefficients. Bound positive and negative numerator parts separately against the monotone determinant extrema, then intersect with the local signed Taylor enclosure where useful. For its remainder use the dominating joint binomial of power 31/2 at displacement supnorm; the exact recurrence's geometric upper ratio bounds all subsequent terms. For dyadic Jacobi moments off the endpoint cube face, the fractional factor admits an alternating-at-zero binomial with all nonconstant coefficients negative and |λ|≤1/2, enabling rigorous geometric tails. At the endpoint face the beta moments are exact up to interval sqrt h. The product Bernstein moment contraction uses the binomial ratio exact. Integer outward interval scale 2^176 (times the physical 10^12 scaling) is applied **after** combining each huge signed numerator coefficient with the exact huge determinant normalization rationally. The split priority may use floating calculations since its only effect is subdivision order; no numerical predicate supplied to the enclosing intervals. No source/operator variation.

Standalone Node ≥18, no external dependencies. Builds original signed numerator from scratch, then exact enclosure, expected ~25 seconds.


Run `node definite_wz_full_positive_directed_interval_x1y1_replay.cjs`. The exact graph and both sign and interval checks were independently cold-replayed. The [full-axis analytic proof](definite_w_then_z_elementary_conic_dilog.md) supplies absolute Fubini at this fixed positive X,Y pair, not an evaluation integrated over X,Y.
