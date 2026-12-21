# Exact Bernstein bound for the complete lower normal core

Scope: actual signed endpoint numerator and physical absolute density, with angular factor 2π/1287 omitted; x=m(1+D), z=m(1−D), y=m(1+E), use the complement fold m≤1/2. Covers every (D,E) with r=max(|D|,|E|)≤1/2 in the lower chart, completely across its physical branch cuts (absolute values have no phase). It includes all four max-norm sectors, all m≤1/2 and their reflections. The exact bound is
∫core |H| ≤ 143370313/10^8.
It does not include lower r>1/2 or the upper y≥2m chart; no full-domain estimate is asserted.

## Compiler and verified data

From the canonical 718-row TSV, compile P=N/m^18 as a polynomial over Gaussian integers divided by 64 before sector substitution. Compiler hard-asserts every D,E monomial has total degree ≥10, so removal of r^10 is exact independently of prior order-ten machinery. Output has 903 sparse terms, m degree 6, maximum D+E degree 24. The upper normalized polynomial is also compiled (1362 terms; degrees 6,18,24; denominator 64) for subsequent work, not used in this bound. The TSV output begins with power-of-two exponent 6 and then records (three powers, Re numerator, Im numerator) in canonical sort order.

Lower output SHA256 1a8231b5af8473a04f43aa63892391b33f9e6472bfae4d60571de35c8ebf7833. Upper SHA256 46d85ca92be8d6d65e55e1d8d91c68390d51d2e0495b669f90ebca6431fb4d90. Both plain source files are in the shared directory as ht-h2-endpoint-normalized-{lower,upper}-20261221.tsv. Each compilation ran below a 65 s time cap, sequentially. The replay below does not rely on a pickle.

## Exact bound and work estimate

The sector polynomial P* is taken on m,r∈[0,1/2], j∈[−1,1]. Unit-cube affine substitution is done over integer coefficients with a common denominator. Convert power to Bernstein basis using b_i=sum_{k≤i} a_k binom(i,k)/binom(n,k); the replay uses n! as the common denominator on each axis. Every midpoint split is exact integer de Casteljau, clearing powers of two. Thus max of |Re Bernstein coefficient|+|Im Bernstein coefficient| upper-bounds |P*| on each cell. The normalized star rectangles come from exact real/imag elementary intervals, intersected with global |u*|≥1/2, |v*|≥1/4; two consecutive integer-square-root round-downs give a safe fourth-root lower bound for the physical product denominator. Exact positive factor 4m^(7/2) is integrated using upward/downward rational square-root brackets at the endpoints.

Depth 9 means 8 subdivisions per axis and 512 cells per sector (2048 total), triangular split work O(n_axis² times transverse coefficient count) per node, dense tensor at most 7×15×25×2. Cost was 3.084 s with one thread after compilation. Four upward ceiling bounds in units 10^-8 are 74434288, 54865606, 5821275, and 8249146. Aggregate ceiling on exact rationals (not sum of rounded numbers) is 143370313. Depth 6 is much weaker: aggregate 1410572648 in the same units. Both are hard-checked for their specified depths.

Compiler: nice -n17 python <compile.py> <original K0 TSV> lower <lower.tsv> (replace lower with upper to produce the unused upper artifact). Directed replay: OPENBLAS_NUM_THREADS=1 nice -n17 python <replay.py> <lower.tsv> 9. The remainder needs efficient rim adaptation and off-core/upper Bernstein totals. No whole-period inequality or noncancellation claim.