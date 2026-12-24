# Large-count source roots and the critical gauge windows

Keep the fixed-exterior all-count physical family and its accepted normalization. Set t=1/r, y=1/g0 and w=ξ/r. The stretched coordinate h=w+y locates the limiting roots; it is not the raw source ξ. Let R(z)=P_0(z) and S(z)=∂_t P_t(z)|_(t=0) in the common 10^28 normalization. The two simple positive limiting zeros are z_lo<z_hi. They correspond to the **second** and **first** limiting gauge entries respectively: g_second∞=1/z_lo and g_first∞=1/z_hi.

The normalized source equation can be continued in t using exact moment polynomials:
  0=G_t(h−y,y)=R(h)+t[S(h)+(y²/12)R″(h)]+O(t²).
Indeed the centered first moment vanishes, the centered second is t/6, and the centered fourth and sixth start at orders t² and t³. This is an expansion of the actual graph-source polynomial at integer r, not an approximation by an invented noninteger probability density. The analytic implicit root near z_i therefore satisfies
  h_i=z_i+t A_i(y)+O(t²),
  A_i(y)=−[S(z_i)+(y²/12)R″(z_i)]/R′(z_i),
  ξ_i=r(z_i−y)+A_i(y)+O(1/r).
The labels refer to low/high raw-source branches wherever they are positive. At fixed g strictly between the limiting entries only the high branch is positive for sufficiently large r. At fixed g>g_second∞ both are positive. For g strictly below g_first∞ neither is eventually positive. These statements refer to fixed g with all exterior widths fixed, not comparison between finite-count curves at gauges that vary with r.

## Signed correction at every admissible fixed gauge

The exact rational replays check separately the numerator at y=0 and y=z_i. At zero it is S(z_i); at the axis endpoint it is ∂_t B(0,z_i) for B(t,y)=G_t(0,y). Both are strictly positive on both directed limit-root brackets. It follows by affineness in y² that the numerator stays strictly positive on 0≤y≤z_i. Thus A_lo(y)<0 and A_hi(y)>0 over the entire respective admissible range. Both are strict decreasing quadratics in y there (coefficient of y² is negative, directly checked). In particular for fixed 0<y<z_i:
- The normalized low ξ/r approaches z_lo−y from below and eventually strictly increases with r.
- The normalized high ξ/r approaches z_hi−y from above and eventually strictly decreases with r.
- Both raw positive ξ grow for all sufficiently large r, since they have strictly positive linear slopes in r. Analyticity implies the same for the derivatives of these formal continuations in large real r, so strict integer ordering follows. This is an eventual statement and says nothing about the already observed early pairwise upper-branch crossings.

## Nonzero finite raw threshold at the limiting first gauge

The implicit root is analytic jointly in (t,y) near (0,z_i), since the derivative in h there is R′(z_i)≠0. At g0 exactly the limiting first entry (y=z_hi), the high positive raw root tends not to zero and not to infinity but to
  A_hi(z_hi) ∈ (5.748098,26.385484).
It is present for every finite integer count by strict motion of g_first toward that limit from below; neither the estimate nor the monotonicity gives the direction of approach of this particular raw critical-gauge source value. At y=z_lo the extrapolated lower root tends to A_lo(z_lo)∈(−.013769,−.011009), so it is not positive; strict motion of the second gauge entry from above independently excludes it for every finite count. The physical high branch still exists there and grows linearly.

More generally for y=z_i+λ/r+O(r^−2) with fixed real λ, ξ_i=A_i(z_i)−λ+O(1/r). This is the exact critical-width law. If λ is strictly below the critical constant, that branch is positive eventually; if λ is strictly above, it is absent eventually. Equality requires the next term. The derivation is joint analytic continuation, not a uniform-limit claim in all gauges.

## Independent compact replay

Run:
~~~sh
python3 replay.py ../ht-all-even-return-physical-phase/phase_inputs.json
~~~

The replay independently encloses both limiting pure zeros, the first derivative and curvature of the pure polynomial, and both endpoints of the affine-in-y² correction numerator using exact shifted-power Bernstein arithmetic. It reproduces the critical-gauge source bounds with the fixed shared affine input and does not recompute any source quadrature.
