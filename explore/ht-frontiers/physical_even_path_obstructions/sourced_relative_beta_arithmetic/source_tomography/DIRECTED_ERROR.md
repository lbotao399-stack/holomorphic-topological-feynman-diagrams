# Sharp deterministic directed-interval amplification for original-width tomography

Write x=q₁=g₁/(g₁+t₁). As in the fixed-source tomography reduction, a bin [a,b] integrates exactly the signed amplitude ∫_a^b H(x)dx, with H the exact cube-averaged source polynomial of degree ≤d. Multiplying the recovered coefficient by y^(−d) obtains the leading coefficient of the unaveraged source polynomial at y=1/g₀>0. All bins are genuine original-width ratio slabs, and the physical source and graph normalization are held fixed.

If each bin value is known only in a directed interval [L_j,U_j], summing the signed, directed scaled intervals gives enclosure diameter Σ|w_j|(U_j−L_j). Given only these independent interval assertions, this is the exact diameter of the possible weighted sum over their Cartesian product (no Gaussian or probabilistic assumptions). If every radius ≤ε, total radius ≤ε Σ|w_j|. The following solves the minimax total factor for common absolute interval radius, not the already studied bounded-density or volume-scaled variance models.

Set n=d+1. Test any universally exact signed interval extraction against H=R′ with
  R(x)=T_n(2x−1)/(n 2^(2n−1)).
Then H is monic of degree d, while every interval integral of H has absolute value at most the oscillation of R, 1/(n 4^d). Consequently Σ|w_j|≥n 4^d.

This bound is attained by n disjoint slabs between shifted Chebyshev extrema
  x_j=(1−cos(jπ/n))/2,  j=0,…,n.
Indeed, write a primitive A with A′=H. Its leading coefficient is obtained by interpolation at these nodes and [x^d]H=n[x^n]A. The evaluation weights are c_j=n/∏_(k≠j)(x_j−x_k). Their signs are (−1)^(n−j) and magnitudes 2^(2n−1) for interior nodes, half that at each endpoint: in t=2x−1 the nodal polynomial is proportional to (t²−1)U_(n−1)(t), whose derivative at an interior extremum is nT_n(t) and at an endpoint is 2nT_n(t), by the Chebyshev differential equation and derivative relation. Its leading coefficient is 2^(n−1), yielding the advertised scaling. Telescoping A(x_j)=A(x₀)+Σ_(l≤j)∫_(x_(l−1))^(x_l)H gives slab weights w_l=Σ_(j≥l)c_j=(−1)^(n−l)4^d. These saturate the deterministic lower bound.

Among n-bin partitions, the attaining nodes are forced. Any feasible step weight annihilates moments up to d−1. If it has fewer than d sign changes, a polynomial with roots at the change positions (one placed inside each zero gap if needed), oriented to match sign, gives a strictly positive integral, a contradiction. Thus with n=d+1 positive-length bins every weight is nonzero and they alternate. Saturating the test on R requires each bin to have endpoints at opposite extrema of R. With n consecutive bins this forces precisely all n+1 ordered extrema. For d=7 these nodes are not all rational. Rational partitions nevertheless approach the optimum by taking rational approximations of distinct nodes and using the same exact interpolation formula, whose denominators stay nonzero.

For a ready rational d=7 design use denominator 10000 and numerators
  0, 381, 1464, 3087, 5000, 6913, 8536, 9619, 10000.
Exact rational arithmetic verifies all constraints and Σ|w_j| < 131073, within a factor 1.000001 of the optimal 131072. The equal-bin exact rule instead gives 2^7·8^8/7! > 426088, so the recommended rational design improves the guaranteed amplification by more than 3.25. A finer rational denominator-10^6 fixture, included in the replay, yields Σ|w_j| < 131072·(1+3·10^−11). The actual error bound for unequal computed interval radii is the exact weighted sum, not necessarily optimized by these common-radius designs.
