# Exact minimal nonnegative polynomial mass at fixed degree; graphical ζ5 obstruction

Consider real polynomials W of degree at most d, nonnegative on [0,1], with W(0)=1. The exact unweighted minimum is
inf ∫₀¹W(x)dx = 1/(r+1)² if d=2r,
inf ∫₀¹W(x)dx = 1/[(r+1)(r+2)] if d=2r+1.
Consequently the verified graphical functional P[W]=(2/5)∫₀¹K(x)W(x)dx has the corresponding lower bounds multiplied by 2/5, even under the exact lower-zeta cancellation constraints, because its positive density K from the squared Fourier modes satisfies K(x)≥(1−½log x)²≥1. These are exact unweighted extrema and explicit graphical lower bounds, not a claim that the weighted constrained extremum has exactly that value.

## Square representations on the interval
Set x=(1−cos θ)/2. The real even nonnegative trigonometric polynomial W(x(θ)) has a spectral factor |R(e^(iθ))|² with R a real polynomial of degree ≤d. An elementary proof is to multiply the Laurent trigonometric polynomial by the suitable z power to get a real reciprocal polynomial; zeros off the circle occur in conjugate/reciprocal groups, choose the inside roots; zeros on the circle have even multiplicities by nonnegativity, choose half of each conjugate multiplicity. The selected factor has real coefficients, and the remaining constant is positive by evaluating at any nonzero value of the trigonometric polynomial. Use the actual degree first if d is only a ceiling.

Now multiply R(e^(iθ)) by e^(−idθ/2), which does not change its modulus. For d=2r its real part is a polynomial A(x) of degree ≤r, and its imaginary part is sin θ times a polynomial of degree ≤r−1 (cosine and sine multiple-angle identities). Thus W=A²+x(1−x)B² with harmless factor two absorbed into B and A(0)²=1. For d=2r+1 the half-integer cosine and sine polynomials factor cos(θ/2) and sin(θ/2) respectively, with remaining factors polynomial in cos θ of degree ≤r. Thus W=(1−x)A²+xB² with A(0)²=1. The degree ceiling need not be attained; the Fourier frequency bounds still apply.

## Endpoint reproducing kernels
For even degree the second square is nonnegative, so minimize ∫A² over deg≤r with A(0)=1 (a minus sign gives the same square). The orthogonal basis P_j(1−2x), j=0,...,r, has left endpoint value 1 and squared norm 1/(2j+1). Cauchy–Schwarz for the endpoint evaluation gives ∫A²≥1/Σ_(j=0)^r(2j+1)=1/(r+1)². Equality is attained by
A_r(x)=[Σ_(j=0)^r (2j+1) P_j(1−2x)]/(r+1)²,
and W=A_r², B=0. Thus this is the exact unweighted minimum, not just a test polynomial.

For odd degree use weight (1−x) for the first square. The shifted Jacobi basis P_j^(0,1)(1−2x) has A basis value 1 at zero and squared norm 1/[2(j+1)] against (1−x) dx (substitute y=1−2x in the standard Jacobi norm, or its elementary Rodrigues integration by parts). Endpoint Cauchy–Schwarz gives ∫(1−x)A²≥1/Σ_(j=0)^r2(j+1)=1/[(r+1)(r+2)]. Equality is attained by the analogous endpoint kernel normalized by that sum, and W=(1−x)A², B=0.

## Graphical weight, lower-zeta constraints and denominator scope
The Fourier density is K(x)=Σ_(n≥1) x^(n−1)[1/n²−log(x)/(2n)]², so
(1−½log x)² ≤ K(x) ≤ ζ(2)(1−½log x)².
For the even unconstrained extremizer W=A_r², |P_j(y)|≤1 on [−1,1] (e.g. the elementary Legendre integral representation), hence 0≤W≤1. Set h=1/(r+1)² and S=1−½ log h. Splitting at h, use W≤1 on (0,h) and log weight ≤S² on (h,1), together with ∫W=h. This gives the explicit graphical bound
P[W] ≤ (2ζ(2)/5) h(2S²+S+1/2)=O(log²(r+2)/(r+1)²).
Thus the unrestricted positive graphical problem is constrained between an inverse-square lower scale and an inverse-square times logarithms upper scale; no exponential error decay in degree is compatible with W≥0,W(0)=1.

The minimizer above does not satisfy the additional lower-channel cancellation. From the exact shift formula the ζ(4) coefficient equals (2/5)∫₀¹(W(x)−1) dx/x. It is strictly negative for every nonconstant W with 0≤W≤1 and W(0)=1. Hence even cancelling this first lower channel forces genuine overshoot above 1 (and also undershoot somewhere if nonconstant); all-three cancellation requires the analogous log-moment conditions as established by the quartic example. The inverse-square lower bound still applies under these extra constraints, but the unconstrained kernel is **not** a candidate upper bound in the cancelling subclass. There is no claim here that the constrained extremum reaches inverse-square order.

For arithmetic use, if positive normalized weights of degree d produce linear forms ζ(5)+R_d after lower-channel cancellation, their values are bounded below by c/(d+2)². In particular multiplying by any chosen denominator-clearing scale growing at least proportionally to d² cannot give values tending to zero. This does not prove that the *minimal actual denominators* of R_d grow that fast, nor eliminate special cancellations or signed integrands; the interpolation proves no irrationality or numerical independence. It supplies a precise obstruction to exponentially small errors from this positive polynomial weight method in the degree parameter.
