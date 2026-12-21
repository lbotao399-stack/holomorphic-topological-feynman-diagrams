# Independent exact integrated collision slope for actual E−A

Use E=1344344331 and A=2244343341 in normalized physical J/4,
with j=k+1. Independently of the earlier tail coefficient table,

     lim_(j→∞) j^8 (a_E,j−a_A,j) = (6/35) sqrt(π) >0.

This calculation retains the true unequal half-edge collision
distance and integrates all ideal root sites. Consequently the
weighted tail Σ_(j>K) j^5(a_E,j−a_A,j) is asymptotic to
(3/35)sqrt(π) K^-2. This gives a sharp positive LATE-tail
asymptotic, not a signed finite remainder bound or a sign of
the complete weighted sum.

## Local limit and domination

Use the actual common centered mixed carrier with exact signed
score cosh(3Y_s/2)−cosh X_s cosh Y_s. Root at x and use normal
vectors Y/j,U/j. Write P=|Y|,Q=|U|,D=|Y−U| and T=P+Q+D.
The limiting mixed beta profile is

 j² J_(j−1)(e^(−2h_yu)) → 2 φ(D),
 φ(D)=∫_0^∞ exp(−2a) sqrt[a(a+D)] da.

This follows by w=exp(−a/j) and the true j h_yu→D,
not by replacing the half-edge detuning by a common distance.
For pointwise inner convergence the integrand after scaling is
bounded by a fixed integrable exponential times sqrt[a(a+P+Q)]
using 1−exp(−x)≤x. For full root/tangent domination the
previous elementary beta bound gives j² J≤C(1+j h_yu)
≤C(1+P+Q). The mixed n^(j−1) factor is bounded by
exp[−(1−1/j)T], since the hyperbolic normal metric dominates
the Euclidean one. Site-weight ratios and sinhc Jacobians
cost at most exp(C' T/j) uniformly in the root. Finally j²
times the exact score is bounded by a polynomial in T times
exp(C'' T/j), from the true global s Lipschitz inequality
and h_yu≤(P+Q)/j. For large fixed lower j these give an
integrable tangent exponential times the full positive
collision root star. No ideal cut is imposed.

The quadratic score is 5Y_s²/8−X_s²/2. Euclidean tangent
rotational averaging gives the exact limiting factor
 [|grad s|²/8] · (3D²−P²−Q²).
The actual common root collision product is
P0^(7/2)P3^(7/2)P5³ with the measured site constants.
Its normalized root expectation of |grad s|² is 36/49:
|grad s|²=4P0P3, and the ideal-star Gamma ratio for simultaneous
+1 in the two opposing powers is 9/49.

## Exact independent tangent moment

The tangent density is exp(−T) φ(D). Its integral is π²/4,
and its expectation of 3D²−P²−Q² is exactly 4.
Here is a direct evaluation that does not use the previous
signed D table or its general moment formula. Relabel the
distinguished side D=d as baseline in R², with the third
point in elliptic coordinates μ≥0, 0≤ν<2π. Put A=cosh μ.
Then P+Q=d A, P−Q=d cosν, and the third-point Jacobian is
(d²/4)(A²−1+sin²ν). For the inner beta variable set
B=1+2a/d=cosh b. The d²/4 factor from sqrt[a(a+d)]da
leaves measure sinh² b db. Along with baseline polar
2π d dd, the angular integration in ν gives π(2A²−1)
for the denominator normalization, and π(−A⁴+6A²−21/8)
for the quadratic insertion divided by d².

After integrating d, put
 Q_q(f)=∫_(μ,b≥0) f(cosh μ) sinh² b /
                       (cosh μ+cosh b)^q dμ db.
Then Q_6(2A²−1)=1/60 and
Q_8(−A⁴+6A²−21/8)=1/630. The normalization is
(π²/8) Γ(6) Q_6=π²/4; the moment ratio is
Γ(8) Q_8/[Γ(6)Q_6]=4.

For an exact rational evaluation of either Q, extend evenly
in μ,b to the full plane, then set x=(μ+b)/2,y=(μ−b)/2.
The denominator separates as 2 cosh x cosh y, and every
numerator cosh-power term expands into a finite sum of
exp(i μ+j b) with INTEGER exponents i,j (not imaginary
frequencies). The two integrals are products of
 ∫_R exp(m x) sech^q x dx
 =2^(q−1) B((q+m)/2,(q−m)/2).
All beta arguments in these finite sums are positive integers.
The accompanying Fraction script checks both exact rational values.

With full exterior 128√π and actual root star 7/(960π²),
the leading unsigned mode coefficient is independently
128√π · [7/(960π²)] · 2 · [π²/4]=(7/15)√π.
The relative signed quadratic factor is
 (36/49)·4/8=18/49, giving (6/35)√π as stated.
This agrees with, but did not use in the tangent evaluation,
 7(D_E−D_A)/√π=7(−1439/14700+257/2100)=6/35.

## Consequence for the weighted Abel slope

The already proved order remainder in the actual mode table
gives b_j=a_E,j−a_A,j=(6/35)√π j^-8+O(j^-9).
Define W(t)=Σ j^5 b_j exp(−jt). Then the absolutely convergent
constant W(0) and first derivative W'(0)=−Σ j^6 b_j exist.
Removing (6/35)√π Li_3(e^-t) leaves a C² remainder, so

 W(t)=W(0)+tW'(0)+(3/35)√π t² log(1/t)+O(t²).

Thus W is C¹, not C², from the positive real side. This does
not assign either finite value or infer their signs. The
late-tail positivity follows from the exact limiting slope,
but no explicit cutoff index is obtained from the asymptotic.

Replay the exact tangent moments with `python3 replay.py`.
