# Matched finite lower for the actual all-ordinary 3243333342 spectral tail

Let C be 3π^(5/2)/224 in J/4, or π⁴/56 in original Schwinger I.
For every integer K≥1, with a=K+1/2 and M_K=30+20[(K+1)/K]^7,
the full positive spectral tail satisfies

  R_K ≥ C/a⁴ − C[5/6+(2/3)M_K]/a⁶.

For very small K one may take the maximum with zero. This is a
whole-domain lower matching the previously established centered upper
to relative O(K^-2), not a derived exact next coefficient.

Use the same hyperbolic normal-coordinate chart as the exact limit.
For j=k+1, denote tangent distances P=|Y|, Q=|U|, D=|Y−U|,
and T=P+Q+D. The straight segment between Y/j and U/j stays in
the Euclidean normal ball of radius r=max(P,Q)/j, on which the
pulled-back hyperbolic metric stretching is ≤sinhc(r).
Thus j h_yu≤D sinhc(r), while root distances are exact. The elementary
bound sinhc(r)−1≤r² e^r/6 follows from sinhc(r)=∫_0^1 cosh(rt) dt
and cosh(v)−1≤v²e^v/2. Therefore the distance exponent error
is at most T³e^(T/j)/(6j²).

A log-Poisson power sum of total weight 3 has second derivative
along unit-speed geodesics ≥−3, by the hyperbolic Busemann Hessian.
Taylor's theorem along the two root geodesics bounds the two
combined moving site exponents below by their linear tangent
term minus 3(P²+Q²)/(2j²). After simultaneous antipodal averaging
their linear exponent contributes a cosh ≥1. The common shape
distance and volume factors are invariant under this negation.
The Jacobians sinhc(P/j)sinhc(Q/j) are ≥1. Hence the full averaged
integrand is at least the exact tangent carrier e^-T times

  exp[-( (3/2)T² + (1/6)T³ e^(T/j) )/j²].

Use e^-v≥1−v (the potentially negative lower causes no issue).
By degree-four homogeneity, the exact tangent moment ratios are
∫T^m e^(-βT) / ∫e^-T = (4)_m β^(-4-m), where
(4)_m=4·5···(m+3). The integrands on the left are over both
tangent vectors. For j>1 the loss ratio is bounded by
[30+20(1−1/j)^(-7)]/j² ≤ M_K/j². The full positive root star
factors and is not restricted. In the exact normalization of the
prior limit proof the original mode is bounded below by
4C (j^-5−M_K j^-7).

For the centered discrete sum, Laplace integration gives
 Σ_(j≥K+1) j^-5
   = (1/24) ∫_0^∞ t³e^-at [t/(2 sinh(t/2))] dt
   ≥ 1/(4a⁴)−5/(24a⁶).
Indeed x/sinh x≥1−x²/6: when x²≥6 the claim is immediate,
otherwise compare the coefficients of sinh(x)/x with the
geometric series 1/(1−x²/6), using (2n+1)!≥6^n.
Finally Σ_(j≥K+1) j^-7≤1/(6a⁶) by convex midpoint integration.
Recombine with signs as written to obtain the finite lower.
