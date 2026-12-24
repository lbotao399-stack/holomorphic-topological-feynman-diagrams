# A one-dimensional, nonzero next-to-top ordinary ray for odd independent-star count

Use the normalized measure d²z/π, b=z̄, A=z b, B=(z−1)(b−1), X=log A, Y=log B, and the imaginary single-valued dilogarithm F of the ordinary simple-pole theorem. Write A0=1/A, A1=1/B, C=1/(A B), M=1/[z(b−1)]. For even n≥2 define the absolutely convergent master
```
W_n = ∫ A0 F^n Y d²z/π .
```
All other same- or mixed-pole linear-log masters lie on this ray:
```
∫ A0 F^n X=0,  ∫ A0 F^n Y=W_n,
∫ M F^n X=W_n, ∫ M F^n Y=W_n.
```
Indeed under inversion z↦1/z the measure A0 d²z is fixed, F^n is fixed and X→−X, so the first integral vanishes. Swap z↦1−z to get ∫A1 F^n X=W_n and ∫A1 F^n Y=0. Inversion takes A1 d²z to C d²z and sends (X,Y) to (−X,Y−X), so both ∫C F^n X and ∫C F^n Y equal −W_n. Finally conjugation permits replacing M by its symmetric part (A0+A1−C)/2. All transformations are on absolutely convergent integrals: F vanishes at 0, 1 and infinity with first-order logarithmic control, and n≥2.

The sign is exact. The previous identities combine to give
```
6 W_n = ∫ F^n [3(A log A+B log B)−(A+B+1)(log A+log B)]/(A B) d²z/π.
```
For (a₁,a₂,a₃)=(A,B,1), the bracket equals Σ_{i<j}(a_i−a_j)(log a_i−log a_j). It is nonnegative and vanishes only when A=B=1. Also F^n has constant sign (−1)^(n/2), and F is nonzero on an open set (e.g. at i, from the elementary alternating series for Li₂(i)). Thus (−1)^(n/2) W_n>0 without any period independence theorem.

For an odd independent-star count N≥3, ordinary cells have weight 2n+p+q+1. The ordinary and diagonal Stokes steps preserve n+p+q≤N, except that the simple-coordinate-pole diagonal log primitive can emit an already ordinary cell with n+p+q=N+1. In this exceptional emission the F degree is even: the diagonal step applies only to odd F degree, and taking the F derivative lowers it by one. The other contribution from that primitive is the universal diagonal term or the F^{n+1} ordinary correction with degree at most N, and the two indicated simple-pole cells require no further pole reduction. Now 2n+p+q+1=2N forces n=N−1 with p+q=1 in the usual degree range. The only additional possibility with n+p+q=N+1 would be n=N−2, which is odd and so cannot arise in the exceptional emission. Thus the total component is a rational multiple of W_{N−1}. For a universal diagonal term the even F degree m and log degree d satisfy m+d≤N and its ordinary weight is 2m+d. Equality to 2N would force m=N,d=0, impossible for odd N. Rational boundary terms have weight zero. Thus the possible weight-2N component is at most one-dimensional in this regime and lies on the displayed strictly nonzero ray, directly below the known weight-(2N+1) ray. The ray statement does not assert a nonzero coefficient in a specific graph.

## Exact occurrence at seven stars

The previously fully evaluated strict q5 K3,7 graph with all three unit hub edges and identical leaf powers (4,1,1) attains this ray. Its three weight-14 simple-pole coefficients in period_q5_K37_full_hubs_scalar_Fourier_replay.py are −11/17280 for A0 F^6 Y, −27382711/89392343040 for A0 F^6 X, and 11167027/8939234304 for M F^6 Y. Hence its homogeneous weight-14 component is exactly (27382711/44696171520) W6, strictly negative by the sign theorem. W6 has 204 exact ordinary words with digest 59b14f63199a5efa26ef54711c1788a4a51c217b2f5756e5c752a8e3392f0d2e; the eight BBV coordinates are (3981312/7) ζ(2)^3ζ(3)ζ(5) − (5971968/5) ζ(2)^2ζ(3)ζ(7) − 44789760 ζ(2)ζ(3)ζ(9) − 1105920 ζ(3)^3ζ(5) + 79312392 ζ(11)ζ(3) − 995328 ζ(3)ζ(5,3,3) + 7348800 ζ(5)ζ(9) − 11336220 ζ(7)^2. Thus this nonzero actual subleading component is nevertheless entirely decomposable. By contrast the exact weight-14 diagonal B21 component realized in the q4 bare eight-star pair is genuinely new modulo products; the two phenomena are distinct.

## Exact occurrence at nine stars

For the actual strict q6 nine-star graph with three unit hub edges and leaf triples (1,1,5), the exact rational coefficient of W8 is −27088112253109/2646523296668160000. An independent filtered Stokes reducer, period_nine_star_q6_next_ray_exact_replay.py, computes this from 2,339 raw top-two-grade polynomial terms without carrying the lower scalar sectors. The input with eight F factors and one logarithm contributes +1/96768; the one-F-derivative correction from the nine-F input contributes −54437269998109/2646523296668160000. The same executable cross-checks both contributions for q5 N7 separately: −11/17280 and +11167027/8939234304, reproducing the earlier full unfiltered q5 plane arithmetic.

The filtered projection keeps only two-coordinate simple poles for ordinary weight 18 and only simple b coordinate poles at diagonal order one. For even F power the latter reflect to one-half the corresponding same-pole ordinary cell; the higher b poles cannot leave both exponents simple in that reflection. In the top nine-F sector, powers above order one on the diagonal require exactly one holomorphic F derivative to descend; an order-one polynomial diagonal uses the tangential primitive; an order-one simple-coordinate diagonal only emits already-simple weight-19 ordinary cells and contributes nothing to weight 18. A coordinate simple pole in z paired with a higher or polynomial b power descends by interchanging z and b, integrating the rational b factor and differentiating F once. The one-F-derivative projection therefore gives the full weight-18 coefficient without any lower-weight approximation. Direct finite Laurent projection check: 10,000 arbitrary low-degree rational inputs reproduce the corresponding projected cells of the generic rational decomposition exactly.

Multiplying the coefficient by the exact interval for W8 places this graph's homogeneous weight-18 component strictly between −0.1177829826129852861041022689361013005467530428140 and −0.1177829826129852861041022689361013005467530428133. This component is nonzero but is a product of lower-weight periods, by the single-valued theorem or the exact 57→57 decomposable rank. Its comparison with the positive weight-19 component and tiny full positive scalar is a comparison of different sectors, not a net-value claim.


See also the [single-valued arithmetic and exact weight-18 check](period_simple_pole_single_valued_even_decomposability.md).
