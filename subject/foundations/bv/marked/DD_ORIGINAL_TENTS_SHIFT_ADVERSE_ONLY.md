# Shift stability improves to one-tenth of Gaussian width

For exactly the two original physical named DD tent labels of the all-width bridge, shift only the center of the old1 Gaussian by ξ. In the same positive calibrated physical normalization, for every L>0 and |ξ|≤L/10,
  K_±(L,ξ) > (1/32000) min(L/A,1).
This improves the independent absolute-error estimate for |ξ|≤L/25. No other labels, exterior profiles, or markers are asserted.

## The shift adds a positive ratio kernel after a common multiplier

Let a=ξ/L and d=L/A. By the same exact simultaneous sign reflection as the original shift proof, after pairing both Gaussian centers the old1 radial marker is
  h_a(r)=e^(−a²)e^(−r²) cosh(2ar),   r≥0.
Write the normalized tent marker as e^(−a²)[G_d(w)+R_d(w)], with R_d the normalized tent integral of e^(−r²)[cosh(2ar)−1], r=w x/d. This correction is nonnegative on every physical ratio. It cannot harm the positive active part, and on the conditional mixed part only its already certified adverse positive measure ν is needed. In normalized exterior mass the shifted named signal is therefore bounded below by
  e^(−a²)[K_±(L,0)/(5/48)−2∫ R_d(w)dν(w)].
This is stronger than controlling the entire signed shift by absolute variation.

For d≤1, extend the correction integral to all r≥0 and bound the nonnegative tent polynomial by 1. The exact Gaussian whole-line identity gives its half-line integral (√π/2)(e^(a²)−1). Hence
  ∫R_d dν ≤ (12/5)√π · d(e^(a²)−1)∫w^−1 dν.
We already have ∫w^−1 dν<.008 in both labels. If a²≤1/100, then e^(a²)−1≤1/99 by the exponential series against the geometric series. Using (12/5)√π<21276/5000 gives exact rational corrected normalized lower
  e^(−a²) d [1/1000−2(21276/5000)(.008)/99].
At a²≤.01 use e^(−a²)≥.99. Restore 5/48; the resulting coefficient is strictly greater than 1/32000.

For d≥1, instead bound the nonnegative additive profile uniformly. For b real, cosh b−1≤ b² e^|b|/2 by the integrated second derivative. Use 2|a|r ≤ r²/4+4a² to obtain
  e^(−r²)[cosh(2ar)−1] ≤ 2 a² e^(4a²) r² e^(−3r²/4) ≤ a²(25/24).
The last step uses max_{s≥0} s e^(−3s/4)=4/(3e), e>8/3, and e^(4a²)≤1/(1−.04)=25/24. The actual adverse total of ν is <.021 for both labels: previous width bare/Wick normalized mass comparators give bounds .009768+.001211 (minus) and .017212+.003061 (plus), respectively. Therefore the adverse additive loss after both mixed copies is <2(.021)(25/24)(.01)=.0004375. Subtract this from the centered normalized lower .001, then multiply by e^(−a²)≥.99 and 5/48; this also exceeds 1/32000. Equivalently the same simple lower holds uniformly in both width regimes.


[Exact directed replay](DD_ORIGINAL_TENTS_SHIFT_ADVERSE_ONLY_REPLAY.js).
