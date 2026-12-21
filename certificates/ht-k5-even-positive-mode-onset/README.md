# Even collision error sharpens actual positive mode onset to j=470

In normalized physical J/4, E=1344344331 and A=2244343341,
put b_j=a_E,j−a_A,j, j=k+1. The exact leading result is
j⁸ b_j→(6/35)√π. The following sharper whole-domain bound holds:

 |j⁸ b_j−(6/35)√π| < 37836√π/j²      for every j≥470.

All j≥470 are therefore positive. The finite weighted tail
from any J≥470 is bracketed by
 (6/35)√π Σ_(j≥J)j^-3 ±37836√π Σ_(j≥J)j^-5.
This does not decide the finite prefix or the sign of W(0).

## Exact cancellation of the apparent first geometric order

Use normal tangent vectors Y/j,U/j rooted at x, write
P=|Y|, Q=|U|, D=|Y−U|, T=P+Q+D, d=j h_yu.
The true moving exterior and n^(j−1) weight is
exp[−P−Q−d+d/(2j)]. With exact w=exp(−a/j) the j² β
density equals

 e^(-2a−d/(2j)) · 2sqrt[a(a+d)]
       sqrt[sinhc(a/j) sinhc((a+d)/j)].

Multiplication cancels the d/(2j) factor EXACTLY even with
unequal true detuning. All geometry/beta terms left are even
in the simultaneous tangent antipode. Against the tangent
density B=exp(−T−2a)2sqrt[a(a+D)], their ratio B_j^0/B is

 exp[−(d−D)] sqrt[(a+d)/(a+D)]
 sqrt[sinhc(a/j)sinhc((a+d)/j)]
 sinhc(P/j)sinhc(Q/j).

Use D≤d≤D sinhc(T/j), d≤T and
sinhc v−1≤v² exp(v)/6. For upper estimates each square root
can be replaced by the whole positive factor; the five
sinhc arguments sum to at most (2a+3T)/j. Telescoping their
product (all ≥1) therefore bounds its excess by
 exp[(2a+3T)/j](3T²+2a²+2aT)/(6j²).
For the lower, only exp[−(d−D)] can decrease the ratio and
d−D≤T³ exp(T/j)/(6j²). Consequently

 |B_j^0/B−1|≤exp[(2a+3T)/j]
                   (3T²+2a²+2aT+T³)/(6j²),
 B_j^0/B≤exp[(2a+3T)/j].

The positive reference B here does not contain the separate
actual site-profile ratios to the fixed collision root.

## Antipodal bound for the true site profiles and score

Write W_± for the actual centered y/u site ratio product
on the two antipodal tangent shapes. The two site rows have
total positive power 7/2. Their log-tangent linear terms
are negatives ±ℓ, |ℓ|≤(7/2)T/j, and the log remainders lie
between −7 T²/(4j²) and 0 by log-Poisson concavity/Hessian.
Thus the even part obeys
 |W_even−1|≤8T² exp(3.5T/j)/j²,
 W_even≤exp(3.5T/j).
The odd part is bounded by
 |W_odd|≤(7/2)T exp(3.5T/j)/j,
using the uniform first derivative along simultaneous normals.

Let Q_± be j² times the exact signed score
cosh(3Y_s/2)−cosh X_s cosh Y_s on these shapes, and Q the
common quadratic tangent limit. In particular |Q|≤T².
The axial function s is half a difference of two log-Poisson
functions. Along any unit-speed geodesic these have first,
second and third derivative bounds 1,1,2 respectively,
from g''=(g')²−1. Therefore for jY_s its odd part deviates
from the linear tangent term by ≤T³/(3j²), and its even
part is ≤T²/(2j), in signed magnitude. For jX_s the same
two bounds are halved. Also |jY_s|≤T and |jX_s|≤T/2.
Averaging the squares gives a quadratic-score error at
most (11/16)T⁴/j². The exact cosh remainder in the score
is ≤(27/64)T⁴ exp(1.5T/j)/j², using
cosh X cosh Y=(cosh(X+Y)+cosh(X−Y))/2.
It follows that
 |Q_even−Q|≤2T⁴ exp(1.5T/j)/j²,
 |Q_odd|≤(3/4)T³/j+(27/64)T⁴ exp(1.5T/j)/j².
Combining W_even Q_even+W_odd Q_odd for the actual average
gives the convenient coarse bound

 |(WQ)_even−Q|
    ≤ exp(5T/j)(14T⁴+2T⁵/j)/j².

## Integrate the full explicit error

Combine the last inequality with the geometric B ratio.
For j≥J=470 the integrated absolute error in j⁸b_j is
bounded by the exact collision root star times the integral
of

 B exp[(2a+8T)/j]/j² ·
 [ (29/2)T⁴ + (2/J+1/6)T⁵ + a² T²/3 + a T³/3 ].

This bound uses no tangent or ideal cutoff. Replace
2sqrt[a(a+D)]≤2a+T and exponential rates by
α=2−2/J and β=1−8/J. The true star times external constant
times ∫exp(−T)dYdU equals (8/15)√π as in the independently
evaluated collision slope. The remaining four positive
moments are exact products of
 Γ(m+1)/α^(m+1) and (4)_n/β^(4+n).
The Fraction checker gives rational multiplier
37835.3693546311... of √π/j², strictly less than 37836.
At j=470 the latter is already strictly smaller than
(6/35)√π. No numerical phase, orientation, or arbitrary
relative-coordinate cutoff enters this certificate.

Replay the exact remainder moments with `python3 replay.py`.
