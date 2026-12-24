# Whole actual k=2 by directed hyperbolic side cubature

The signed k=2 contribution 3^5(A_2−E_2)/120 lies strictly in (−.004185,.001738). This is an independent whole-mode sign enclosure, not an assertion of either sign; the old k=2 upper .011155872 is superseded. With the actual remaining signed prefix it proves −.213510<R_E−R_A<.015745. All other verification and tail scope remains unchanged.

## Eliminate all placement and regularize the exact relative sides

Use the accepted invariant placement-Haar envelope 3/(1024π) for the product of the actual three centered site weights. The physical signed score retains the true side inequalities |X|≤(P+Q)/2, |Y|≤D. In normal polar coordinates the relative volume before integrating the common Haar orientation has density 2π sinh P sinh Q dP dQ dγ, with γ on [0,2π). Change γ to D using the hyperbolic cosine law and the two monotone branches. With r=(P+Q+D)/2 and triangle deficits α=r−P, β=r−Q, ζ=r−D,
 sin²γ = [cosh(P+Q)−cosh D][cosh D−cosh(P−Q)]/(sinh P sinh Q)^2
       = 4 sinh r sinh α sinh β sinh ζ/(sinh P sinh Q)^2.
The linear deficit-to-side determinant is 2. Thus the relative shape density becomes
 4π sinh P sinh Q sinh D /sqrt(sinh r sinh α sinh β sinh ζ) dα dβ dζ.
Set α=r t², β=r(1−t²)sin²ω, ζ=r(1−t²)cos²ω, with r≥0, t∈[0,1], ω∈[0,π/2]. The simplex Jacobian cancels the four square-root zeros including all side equalities and gives
 16π sinh P sinh Q sinh D /sqrt(sinhc r sinhc α sinhc β sinhc ζ) dr dt dω.
Finally use s=tan(ω/2)∈[0,1], so sin²ω=(2s/(1+s²))² and dω=2ds/(1+s²). This is a full chart up to null sets. No ideal placement is removed by the radial shape cut.

## Positive directed suppliers for both signs

Write A=cosh((P+Q)/2) locally for a geometric envelope, not the orbit weight. From nonnegative cosh series, cosh(3y/2)≥1+(9/4)(cosh y−1). Thus the true A−E score is bounded above by
 (A−1) +(A−9/4)_+ (cosh D−1).
In the other direction E−A is at most cosh(3D/2)−cosh D, since cosh X≥1, and the latter envelope is increasing in D. Both are positive and can be used independently even where the actual score changes sign. The exact sharp cubic maximum is not required.

For k2 use J_2≤2/35+(1−e^(−2D))/14 from sqrt interpolation. Combine exterior e^(−2L−P−Q−D/2) with shape numerator; the resulting radial factor is
 e^(−4r) (1−e^(−2P))(1−e^(−2Q))(e^(D/2)−e^(−3D/2))/8.
Dropping the inverse product of sqrt(sinhc) increases both positive envelopes. For r≤6, sum exact positive upper rectangles on a uniform 96×12×12 grid. Each geometry upper uses the endpoint bounds of the displayed rational expressions for P,Q,D and P+Q. Initial exp(1/512) enclosure is direct Taylor with a geometric-tail bound; the 24-digit fixed-point recurrence and argument rounding direct every exp enclosure. Final positive rectangle sums use only outward Fraction arithmetic, no floating integral error estimation.

For r>6 use the old one-sided Haar estimates, keeping the exact angular (1−d)^2 factor 76/165 on the A−E side and using 5/9 of the former unsigned bound on the E−A side. Both are integrated only on L=2r>12 by the same convex true-radial change. Integer Gamma tail ratio at b=k−1/2=3/2 is exactly e^(-18) times the finite exponential sum of degrees n−1 for n=6,7. Dropping the favorable Jacobian denominator here is allowed and already included in the tail formula. This completes the entire physical mode, not just the retained boxes.

Run nice -n 17 python ht_mixed_K5_EA_whole_k2_Haar_side_cubature.py. The complete exact replay ran in ~3.1 s. Diagnostic whole k2 endpoints −.004184325186889373 and .0017377037283146687. Reoptimize the carried A mass budget now over k0..1 only, reserving existing A k2..6 lower masses, combine the direct signed k2 and preexisting signed k3..6, then add the unchanged k≥7 absolute charge once. This yields whole diagnostic endpoints −.21350925888253489 and .01574478008346671. The previous compact/complement elbow had mixed k1,k2 bounds, so do not simply subtract its old k2 line: this independent replacement rebudgets rather than reuses a joint objective.
