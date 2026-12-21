# Uniform asymmetric upper-source first correction at every integer count

Keep the same shared 20-parameter physical neighborhood and signed even-path family. More generally, in the scalar proof, permit every shared normalized triangular coefficient to change independently by at most 10^(-9). Let y=1/g∈[0,2], with y=0 the separate algebraic infinite-gauge value, t=1/r, and z the higher limiting pure-polynomial root. If w_hi=ξ_hi/r is the upper scaled source, then
  w_hi = z−y + A(y)/r + e_r(y),
  A(y)=−[S(z)+(y²/12)R″(z)]/R′(z),   8.770 < A(y) < 23.990,
  −37/r² < e_r(y) < 77/r²  for every positive integer r.
All inequalities are uniform over the entire gauge half-ray g≥1/2 and the shared parameter perturbation. The upper root is physical and present for every count there, even once a lower root is also present. The correction A(y) is the same exact function as before; only its directed range is tightened.

The replay also provides smaller asymmetric constants, uniformly on all counts at/above each listed cutoff:

| cutoff | lower bound on r² e | upper bound on r² e |
|---:|---:|---:|
| 4 | −37 | 77 |
| 8 | −33 | 56 |
| 12 | −29 | 33 |
| 16 | −29 | 29 |
| 32 | −29 | 25 |
| 64 | −28 | 21 |
| 1024 | −25 | 16 |

For the three earliest physical integer counts the direct intervals are r=1:(−11,6), r=2:(−22,13), r=3:(−34,20). They are not estimates of second derivatives between those counts. The signed raw ξ errors are these same constants divided by r. This improves both the cutoff and asymmetry of the preceding root-conditioned uniform upper expansion.

## Signed root conditioning and accumulated Taylor envelope

Put h=w+y and F(t,h,y)=G_t(h−y,y), using exact centered cube moment polynomials. Define E=hF_h−6F, E_t=hF_ht−6F_t and J=h²F_hh−12F_h h+42F. The equation of interest is also F/h^6=0, since h>0. On a root put D=−E>0 and M=h_t=hF_t/D. Then
  h_tt = [hF_tt+2E_t M+(J/h) M²]/D.
This is the same Euler normalization as in the earlier asymptotic proof, but here the numerator is enclosed as a **signed** combination before a separate negative/positive second-derivative bound is taken. Near the limiting root, A=h_t(0,y)=z F_t(0,z,y)/D(0,z,y); the Euler denominator enclosure removes the large uncertainty lost by expanding F_h alone. The strict bounds for A in this note are directly checked on the limiting-root bracket [3.629,3.865].

For the entire formal range r≥4, subdivide 0≤t≤1/4 into the verifier's 15 reciprocal count cells. Each uses a rational h bracket with opposite exact endpoint height signs and E<0 throughout, so the zero there is unique and simple. The brackets at common cell interfaces choose the same higher physical root at each shared integer endpoint. Analyticity in y gives the same matching at y=0. The verified branches thus glue across the full formal interval without interpreting noninteger r as a probability law. The exact signed expression above bounds h_tt on each root tube separately. No local derivative is silently used across an adjacent wider count cell.

For fixed t, subtracting the first Taylor term yields an integral ∫_0^t(t−s)h_tt(s,y)ds. Bound the positive side and the negative side separately by integrals against their respective nonnegative piecewise constant envelopes. On each reciprocal cell, after dividing by t² its prefix integral is an exact function c/2+D0/t+E0/t², so its maximum is at an endpoint or the rational candidate t=−2E0/D0 when interior. Compute those maxima separately for both signs and accumulate the nested cutoff table. This method is the same cumulative signed argument used for the clipped lower branch, but here combined with upper Euler conditioning. At r=1,2,3 use direct upper-root brackets on the full y band and the Euler-improved A interval; no missing reciprocal segment is filled by an interpolation assertion.

Exact portable replay: python upper_clipped_earlier_portable.py axis_exterior_portable.json. Siblings finite_gauge_portable.py, lower_clipped_earlier_portable.py, uniform_upper_earlier_portable.py and axis_exterior_portable.py are source-only arithmetic dependencies (the upper source itself is not clipped). All scalar coefficients, candidate root bounds and affine shared symbols come from the frozen checksum-pinned compact projection; no new raw evaluator or integration is run. This internal result does not address any gauge below 1/2 or near the first-entry crossing.
