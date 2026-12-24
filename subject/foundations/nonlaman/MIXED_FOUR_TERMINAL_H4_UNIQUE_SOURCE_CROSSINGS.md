# Unique h=4 matched-log source crossing and nonzero connection derivative there

Keep the same h=4 physical pins (1,2,3), orientations, and normalization as the corrected h=4 matching-jet note. For any real source beta>=0, the normalized source kernel is G_beta(K)=integral_0^1 exp(beta t K)dt. The matched divided-jump log row is R0(beta)+e R1(beta)+O(e²), e=h−4. The increasing-v convention has actual CCW defect −2πi times this row.

**Theorem.** There is exactly one beta>0 at which R0(beta)=0. It is simple, and
1.781791855968 < beta* < 1.781791855969.
R0 is positive before beta*, and negative after. At beta*, R1 is strictly negative, more precisely
−2.06459642 < R1(beta*)/[π sqrt(7)/(16 sqrt(2))] < −2.06459641.
Thus every nonnegative beta has a nonzero h=4 monodromy germ in this fixed normalization. At the exceptional beta*, the defect has a simple zero at h=4 and nonzero h derivative ≈+4.765 i (not an entire degenerate branch). More generally this is only a statement of nonzero germ at h=4, not parameterwise full ODE order.

## Unique crossing via one Taylor-sign variation

Put x=1−r, w=(3−6x)/7. Write V_j(x) for the corrected h=4 R0 multipliers of G_beta^(j)(3x/2), j=0,1,2,3. Define
P^(j)(x)=(5−3x)^2 (2/(3x))^j V_j(x),
P_m(x)=sum_{j=0}^3 (m)_j P^(j)(x), with (m)_j the falling factorial.
At x=0 take the polynomial extension. The explicit four polynomials are
P^(0)=(3780x^5−6885x^4−5526x³+9107x²+3840x−3200)/96,
P^(1)=(1512x^5−4905x^4+3942x³−1033x²+3840x−3200)/48,
P^(2)=x²(36x²−135x+109)(3x−5)/24,
P^(3)=−x²(3x−5)^2/12.
These follow by collecting the corrected row, not by numerical sampling. In particular P^(2),P^(3)<=0 on [0,1] since 36x²−135x+109 decreases to 10 there.

Integrating the source exponential termwise (uniform convergence on each compact beta disc), the coefficient of beta^m in R0 normalized by π sqrt(7)/(16 sqrt(2)) equals the positive factor (4/49)(3/2)^m/[m!(m+1)] times the arcsine mean of x^m P_m(x)(1+w)^(-3/2). All coefficients at m>=5 are strictly negative: the maxima of the degree-five Bernstein lists of P5 and P6−P5 are respectively −211/24 and −301/12. Moreover
P_(m+1)−P_m=P^(1)+2m P^(2)+3m(m−1)P^(3),
so the difference is pointwise nonincreasing in m>=5. Exact arcsine enclosures in the replay show signs +,+,+,−,− for m=0,1,2,3,4. Thus R0(beta)/beta² is strictly decreasing: terms m=0,1 contribute negative derivatives, m=2 contributes zero, and every m>=3 contributes a negative derivative. It runs from +∞ to −∞ and the crossing is simple. This avoids quadrature-based sign claims and does not require the previously known boundary asymptotic.

## Rational isolation and R1 at the isolated source

The R0 replay uses exact arcsine moments binom(2n,n)/4^n, the binomial expansion of (1+w)^(-3/2) through N=64 and source Taylor expansion through M=48. For |w|<=3/7 the binomial tail is bounded by 2(N+2)^2(3/7)^(N+1) using |binom|<=(n+1)^2 and a geometric ratio <1/2. The coefficient l1 norms of the four P^(j) are each less than 500. For the source tail beta<=2 use |P_m|<=2000(m+1)^3 and (1+w)^(-3/2)<3, then majorize by twice the first omitted absolute bound (term ratio <1/2). The certified signs at the two bracket endpoints are positive (normalized interval [7.91766,7.91778]×10^-13) and negative ([-1.01310,-1.01308]×10^-12).

The second replay derives V_j for R1 from the exact rectangular matched jet, evaluates the beta interval as a whole, and avoids cancellation-dependent numerical quadrature. After multiplication by (5−3x)^d in each j (d=0,1,2,3), the coefficient is polynomial. Expand (1+w)^(1/2−d) through 64 (same tail) and source jet through 48. The rescaled source jet is beta^j sum_n ((3/2)x beta)^n/[n!(n+j+1)]; the coefficient of each beta^(j+n) is an exact rational arcsine mean. Evaluate each by its sign at the endpoints and add uniform binomial and source tails (partial exponent bounded by exp(3)<27, absolute binomial sum <8). Output before coarse rational rounding is approximately [−2.0645964178934504,−2.0645964178875813]. This certifies R1<0 throughout the root bracket.

Replays: h4_source_crossing_r0.py (stdlib only); h4_source_crossing_r1.py (SymPy for exact rational jet), both individually pass. Neither repeats the fixed-beta=1 checks; these are new bounds on a whole interval. No user/GitHub sends from this lane.

## Additional result: R1 has its own unique positive crossing at a different source

The very same exact method applied to the already matched first h jet proves a simple crossing of R1 at beta_1 with 6.860192636447 < beta_1 < 6.860192636448 (negative before, positive after). This supplies an independent global reason that R0 and R1 have no common nonnegative source zero. Divide R1 by beta^12 for the monotonicity argument; exact Taylor-coefficient signs are negative for m=0,…,12 and positive thereafter. To verify the infinite positive tail, define its P^(j) as above but clear denominator (5−3x)^3 and take j=0,…,5. Then for each difference index d=0,…,5 the degree-seven Bernstein minima of Δ^d P_13 are [21315/512, 973673/2304, 68539/288, 650/21, 0, 0]. The forward Newton expansion P_m=sum_d binom(m−13,d)Δ^d P_13 for m>=13 gives strict positive pointwise density, because the zeroth block is strictly positive. Exact finite arc terms m<=12 use the binomial exponent −5/2. The dedicated replay h4_source_crossing_r1_unique.py uses truncations N=100, M=80 and checks the same geometric tails with |3 beta/2|<=21/2; its certified normalized endpoint signs are approximately −8.11048×10^-9 and +1.38373×10^-9. It passes independently. No further threshold jets or parameterwise ODE order are inferred.
