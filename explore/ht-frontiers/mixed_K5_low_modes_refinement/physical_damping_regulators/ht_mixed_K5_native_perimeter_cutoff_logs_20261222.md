# Native hard shape-perimeter cutoff is not Abel-equivalent

Keep the exact physical original shape carrier and omit the set
L=h_xy+h_xu+h_yu≤δ (there is no angular mode damping).
In normalized J/4 the omitted contributions are:

 * ordinary, either pinned orbit:
     (C_ord/6) δ⁴ log(1/δ)+O(δ⁴),
     C_ord=3π^(5/2)/224;
 * mixed, any of the verified four paired orbits:
     (√π/45)δ⁴ − (4√π/675)δ⁵ log(1/δ)+O(δ⁵).

Thus the retained hard-cutoff scalar J−omitted does not share the
leading-log coefficient of the retained Abel scalar. The signs
are opposite in both cases under this convention. Even comparing
magnitudes, the mixed native coefficient exceeds the mixed Abel
one by 32/21. This is a counterexample for this specific natural
regulator, not a classification of all possible smooth cutoffs.

## Full root and tangent calculations

Take hyperbolic exponential coordinates y=Exp_x(δY), u=Exp_x(δU)
and T=P+Q+D with P=|Y|,Q=|U|,D=|Y−U|. The polar metric comparison
used earlier gives L/δ≥T, and L/δ≤T+O(δ²) on T≤1 uniformly in
the root. Thus the native scaled domain is between T≤1−O(δ²)
and T≤1; its boundary difference has Euclidean volume O(δ²)
by exact dilation homogeneity. The two Jacobians are
δ⁴[1+O(δ²)], and by log-Poisson Lipschitz the true three
site profiles divided by their common collision product are
1+O(δ) uniformly on this entire domain, including all ideal
root points. The collision products are integrable by the
exact earlier star calculation.

Write V=vol{T≤1}. By homogeneity,
 V=(1/24)∫exp(−T)dYdU=π²/42,
 ∫_(T≤1)T=(4/5)V.
The invariant permutations of the three sides preserve this
measure, so ∫(P+Q)/2=(4/15)V.

For the ordinary carrier the angular shape factor including
its exterior three pair factors is exactly −log(1−exp(−L)).
It equals log(1/δ)−log T+O(δ) uniformly up to the integrable
radial log, using L/(δT)=1+O(δ²) on the tangent unit ball.
The product of the true prefactor and collision star times
V is C_ord/6. This proves the ordinary statement.

## Mixed: a uniform boundary-fiber calculation

Use the normalized positive paired beta factor J(m,n) with
m=exp(−2h_yu), n=exp(−L).
After v=1−w² its integrand against dv/[2sqrt(1−v)] is
 sqrt[v(v+(1−m)(1−v))]/[v+(1−n)(1−v)].
Uniformly on the actual tangent domain, 1−m=2δD+O(δ²) and
1−n=δT+O(δ²). On v≤δ the integrand is between zero and one:
this is the verified physical paired bound n≤sqrt m, or follows
by squaring and comparing with (1−nw²)^2. Thus replacing this
subinterval's integrand by 1 costs O(δ). On v≥δ Taylor expansion
of sqrt(1+a)/(1+b) at a=b=0 gives
 1+[(1−m)/2−(1−n)](1−v)/v +O(δ²/v²);
the constant is uniform because a,b lie in a fixed bounded
nonnegative rectangle, with denominator ≥1. The error integrates
to O(δ) including the v=1 weight. The linear term integrates
to [(1−m)/2−(1−n)] log(1/δ)/2+O(δ). Consequently
 J(m,n)=1+δ(D−T) log(1/δ)/2+O(δ)
uniformly, with no separate ideal cutoff. Exterior moving-edge
factors are 1+O(δ), so they cannot change this log coefficient.
By the side symmetry above the tangent log multiplier integrates
to −(4/15)V. The physical prefactor 128√π times collision star
7/(960π²) times V is √π/45. Multiplying gives the stated log
coefficient −4√π/675. Errors from the domain band and true root
carrier are of smaller or allowed order.
