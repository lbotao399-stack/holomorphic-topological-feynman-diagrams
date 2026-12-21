# Complete q5 nine-star fixed-unit-edge scalar

In dimension ten, put \(0,1,z\) at the hubs, the sole unit hub edge \(01\), and nine independent three-arm leaves of positive powers \((1,1,4)\), with the fourth power at \(z\). The normalized position sum \(1+9(1+1+4)=55=5(12-1)\) is balanced. All proper cuts are strict: three hubs and \(k<9\) leaves have degree \(1+6k<5(k+2)\); two hubs plus \(k\) leaves carry at most \(1+5k<5(k+1)\) (or \(5k\) if including moving hub); one hub plus leaves has at most \(4k<5k\), and leaf-only cuts have zero degree. Use graph-to-position normalization \(\prod_e\Gamma(\beta_e)/\Gamma(5)\) with plane measures \(d^2z/\pi\).

The full centered plane sweep gives **226** nonzero canonical ordinary cells, an exact rational boundary term, and nine diagonal masters. The ordinary term plus the diagonal expansion yields **8,089** nonzero convergent descending ordinary MZV words, canonical ordered SHA-256
\[
 \mathtt{bd6a86cddbeb793cf23d7a541b053ddba8e75ab46a98bc8af6c6508f4961789f}.
\]
The same nine individually evaluated diagonal masters already used for the separate q6 nine-star full graph enter. Their lower ordinary product inputs are explicit in the replay; the non-diagonal Fourier word vector is directly recomputed and never queries an external MZV table. The highest weight is seventeen, already independently isolated in period_q5_fixed_anchor_weight17_isolation.md; present statement concerns the complete scalar, with no ungraded independence claim.

## Rigorous all-band interval

Using exact outward rational bounds,
\[
4.6506883137455369785544034566299817975466758\,10^{-8}
<P<
4.6506883137455369785544034566299817976164677\,10^{-8}.
\]
The standalone replay `period_q5_nine_star_full_fast_Holder.py` includes the complete raw plane coefficient records and reconstructs the ordinary word digest. For each admitted word it then uses the usual split at \(1/2\) of the ordinary iterated integral (prefix dualized, suffix unchanged). Its positive half-period expansions use strict harmonic tails. To use bounded resources, compute the finite harmonic tails through \(N=383\) using integer fixed-point units \(2^{-320}\) and floor division after each summand. At depth \(d\), the deficit is at most \((N+1)^d-1\) units by induction in the nested recurrence; final half-period summation adds at most \(N\) further units and hence fits the deliberately generous \((N+1)^{d+1}\) allowance. Beyond \(N\), the geometric tail is at most \(4\,2^{-\lfloor N/2\rfloor}\), because \(n^{38}\le2^n\) at the first omitted \(n\) and propagates by ratio, and the number of inner terms is at most \(n^{19}\). Positive products use endpoint multiplication; the external signed rational coefficients select the appropriate endpoint. The script prints the exact interval using decimal output and checks the above outward rational constants.

## Independent strictly positive position check

The independent `period_q5_nine_star_full_position_quadrature.py` integrates each star using the positive simplex integrand and includes the edge Gamma factors intrinsically. For a simplex variable \(t=\lambda_z\) and \(x=\lambda_0/(1-t)\), its normalized weighted leaf is \(\int_0^1dx\int_0^1dt\,t^3/[(1-t)x(1-x)+t(Ax+B(1-x))]\). The \(t\) integral is elementary and the replay switches to its stable Taylor series where the two denominator coefficients almost agree. The final angular density is \(2(4r^2\sin^2\theta)^4/(8!\pi)\), multiplied by \(r^2\,d\log r\,d\theta\). The independent result is \(4.6506883137455\,10^{-8}\), numerically consistent with the exact enclosure. A previous trial number \(1.00282438\,10^{-7}\) omitted the polar Jacobian \(r^2\) and is superseded; it is not a Stokes discrepancy.

`period_q5_nine_star_full_plane_replay.py` regenerates the complete centered geometric raw data. Compare its 226 ordinary rows, rational term and nine diagonal rows directly to the raw records embedded in the exact arithmetic replay.
