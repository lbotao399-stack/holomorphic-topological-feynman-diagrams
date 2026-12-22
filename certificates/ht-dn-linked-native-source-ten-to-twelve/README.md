# Separate directed Bernstein product candidate, [10,12], not run

Half-shift replay was quicker but hit the structural 4096-visit
cap, not a terminal sign failure. It accepted 2082 leaves in
13.384s through part of λ=[355/32,711/64]. Original timeout code
accepted 644 leaves in 25.007s. The stop outcomes are different
and the setup time is included in these wall-clock figures.
Previous half-shift log SHA 3cce9f8aefed68ad7103b177d156250e7e2c20234950cb9f69bf52996a04797c.

Here the four finite retained polynomials V,V′,B,B′ are first
combined in degree 86 at each source interval WITHOUT adding
the pointwise infinite-tail remainder to a row. Exact directed
Bernstein product of these retained polynomials gives C_r via
the degree-172 antidiagonal formula. Each pair contributes the
four signed endpoint product extrema in common scale S², with
positive integer binomial weights; only one outward division by
S*binom(172,k) per result coefficient is performed. No signed
favorable endpoint or integer overflow is assumed.

For the infinite profile each of the four retained polynomials
has true pointwise tail bounded by τ, with exact τ as before.
Let A_r be the audited pointwise bound on the sum of the four
absolute retained polynomials (sum of per-row max absolute
coefficient endpoint). Then |C−C_r|≤τ A_r+2τ² by expansion of
the two products. Add that independent signed constant to the
retained C coefficients. This is a bound on actual C, not an
assumption that the infinite tail has finite Bernstein degree.
Likewise add ±τ to the interval for retained V. Subdivide only
these two directed rows, with the earlier exact half-shift
algorithm. Whole cells qualify by V>0 or C<0; same endpoint
guards, same mode source, original source boxes, depth/visit caps.
No scan, run, or physical inference from the partial prior run.

After separate Go, manifest and one fresh process as before:
 (ulimit -v 524288; timeout -k 1s 25s python3 -IB check.py)
