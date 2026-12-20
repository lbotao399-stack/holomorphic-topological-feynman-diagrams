# A convergent endpoint IBP reaching five negative-deficit orbits

The [older all-integer span theorem](../three-stars/periods.md) already covers these periods. The five additional cases are additional to the screened reductions in this directory, not additional to that theorem.

Use the same scalar graph \(G=K_{3,3}+01\), label order, and exact position-projective normalization as in [weighted factorization](WEIGHTED_SEPARATOR.md). This is a finite \(q=4\) reduction beyond the nonnegative-deficit angular route. Each of the five additional graph periods reduces exactly to previously covered three/four-constant classes. No new class of constants, and no complete negative-deficit algorithm, is asserted.

## Position identity and convergence

Let \(b=\beta_{01}\), \(u_r=\beta_{0r}\), \(v_r=\beta_{1r}\) for \(r=3,4,5\), with \(\beta_f=q-\alpha_f\) the position powers. Fix vertices 3 and 4 at unit separation and integrate the divergence of \((x_0-x_1)F\), where \(F\) is the product of the position propagators. Since
\[
2(x_0-x_1)\cdot(x_0-x_r)=|x_0-x_1|^2+|x_0-x_r|^2-|x_1-x_r|^2,
\]
the exact relation on position periods is
\[
 (2q-2b-\textstyle\sum_r u_r)J(\beta)
   =\sum_r u_r\left[J(\beta+e_{0r}-e_{01})-J(\beta+e_{0r}-e_{1r})\right].
\]
There is a second relation swapping 0 and 1. Each shifted graph in this note is separately absolutely convergent. If a power reaches zero, delete the edge **before** multiplying by gamma factors; no \(\Gamma(0)\) appears. Otherwise all powers are strictly between zero and \(q\). Convergence is checked by exact subset power counting for the original graph or the positive retained graph, not by rank or an analytic continuation of a divergent summand.

To justify the divergence integration, first use a compact cutoff in the overall position radius and cutoffs around each singular edge diagonal. At infinity the derivative of the overall cutoff multiplied by \(x_0-x_1\) is uniformly bounded, so the resulting term vanishes by the absolute original integral. For an incident diagonal \(0r\), the derivative term is bounded by the integral of \(F|x_0-x_1|/|x_0-x_r|\) over a shrinking annulus. By Cauchy–Schwarz this is bounded by square roots of the original integral and the integrable positive shifted integral \(J(\beta+e_{0r}-e_{01})\), both restricted to that annulus. These go to zero by absolute continuity. The diagonal \(01\) has a bounded ratio; nonincident cutoffs have zero differentiated contribution. Thus there is no ignored boundary term. The same argument covers the swapped identity.

Deleting edge \(01\) leaves \(K_{3,3}\). Deleting any cross edge allowed by these shifts leaves a right bivalent vertex; ordinary Schwinger series reduction turns the retained graph into the four-spoke wheel \(W_4\) with a rational beta factor. The existing integer-index \(K_{3,3}\) and \(W_4\) reductions have values in \(\mathbb Q+\mathbb Q\zeta(3)+\mathbb Q\zeta(5)\). For every used row, the conversion \(I_q=(\prod_e\Gamma(\beta_e)/\Gamma(q))J\) uses only retained positive powers and follows the fixed-distance normalization. Every pivot and conversion coefficient is rational.

## Exact finite rank and normalized isolated rows

At \(q=4\), the 4457 convergent labelled powers give 429 orbits under the pair of left endpoints and the three right vertices. Prior exact positive-star and nonnegative-deficit results cover 227 orbits. The 300 absolutely convergent position relations restrict to a rational matrix of rank 140 on the remaining 202 orbit columns. Fraction elimination isolates these five further orbits; the exact normalized rows are emitted by the replay.

| Schwinger power tuple | Number of convergent relations in the certificate | Previously known \(G\) leaves | \(K_{3,3}\) leaves | \(W_4\) leaves |
| --- | ---: | ---: | ---: | ---: |
| \((3,1,1,3,2,2,3,3,1,1)\) | 12 | 3 | 7 | 6 |
| \((3,1,1,3,2,3,3,2,1,1)\) | 14 | 4 | 8 | 6 |
| \((3,1,2,2,1,3,2,3,2,1)\) | 17 | 6 | 4 | 13 |
| \((3,1,2,2,2,2,1,3,2,2)\) | 9 | 10 | 4 | 3 |
| \((3,1,2,2,2,3,1,3,2,1)\) | 17 | 6 | 4 | 13 |

All five have a strictly negative endpoint deficit and fail the previous positive-star screen. All \(G\) leaves are certified by one of the earlier routes, so the five periods belong to \(\mathbb Q+\mathbb Q\zeta(3)+\mathbb Q\zeta(5)+\mathbb Q\zeta(3)^2\). The result is a reduction onto that span, not a claim that its four displayed values are independent. The q=4 exact coefficients in the output are coefficients on previously reducible periods, not a new full table of expanded transcendental coefficients.

Run `python3 explore/circuit-general/k33e-nonpositive-stars/verify_negative_deficit.py` from the repository root. The replay validates convergence at every shift, rank arithmetic, deleted topology, beta factors, and denominator conventions. It explicitly verifies isolation in the normalized \(I_q\) frame and prints the shortest normalized row in full.
