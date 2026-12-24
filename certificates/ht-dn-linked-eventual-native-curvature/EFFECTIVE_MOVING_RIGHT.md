# Fully explicit (conservative) right-moving cutoff

**Claim.** For the exact positive linked native density, on
1/2≤X<1 put u=1−X and t=λ√u. Whenever t≥10^16,
  u² D_X² log(Xρλ(X)) < −t/10.
This is a certified bound for the right-moving region only,
not a practical numerical λ threshold for the full physical
problem. In particular it does not quantify the bounded
right-edge y=t² transition up to this enormous t.

## Finite ratio bounds and a uniformly controlled Bessel tilt

Use κ=X/(2−X)∈[1/3,1], N=2j+3 and the actual mode formula
 g_j=C_j N K_j(0)(1+κ)^2 F_j(κ), where
 F_j=Σ_(m=2)^4 (a_(4−m)/N) ℓ_m, ℓ_m=L_m/K_j(0).
Write a/N=A_m+B_m/N, with A_m and B_m nonnegative
on this κ strip. The exact polynomial sum identities give
 Σ A_m κ^-m=F∞=2κ^-3,
 Σ B_m κ^-m / F∞ ≤ 3:
 B_4=(1−κ)(1−κ²), B_3=(1−κ)(2+κ), B_2=0, and the ratio
is bounded by (κ^-1+3)/2≤3.

Since 0<K_j/K_j(0)≤1, ℓ_m≤κ^-m. For j≥1,
 0≤1−ℓ_m κ^m≤m(m+1)/[4(j−1/2)κ²]≤45/(j−1/2)
from the exact Gamma mixture. For all j including 0,
ℓ_2(1)≥1/32: on 0≤s≤1/2, K_j(s)/K_j(0)≥1/2
(for j=0 directly e^-s, otherwise the Gamma estimate)
and e^-s≥1/2. At κ=1 the exact denominator F_j(1)/F∞(1)
is ℓ_2(1). Thus for all j and κ,
 0 < R_j=(g_j(X)/g_j(1))/[(2−X)/X³] ≤ 64.
For j≥100 its deviation obeys the much stronger
 |R_j−1| ≤ [45/(j−1/2)+3/N+ (3/2)/(j−1/2)]
                /[1−(3/2)/(j−1/2)] ≤ 50/(j−1/2).
The denominator estimate uses m=2, κ=1, and the upper
bound 64 follows from (1+3/N)/(1/32)≤64.

The reference posterior w_j(t) is proportional to
(t²/4)^j/[j!(j+2)!]; the true posterior is its R_j tilt.
For t≥10^8, on j≥t/4 one has |R_j−1|≤210/t. On j<t/4,
the sharp Bessel mgf bound gives P_w≤90 exp(−t/10):
use 1/√2<71/100, log 2<3/4 in exponent
1−1/√2−(log2)/4, and prefactor (135/4)2^(5/4)<90.
Hence E_w[R_j]≥1−211/t. Indeed |R_j−1|≤64
on the low event, and for t≥10^8,
 64*90 exp(−t/10) ≤ 64*90*720*10^6/t^6 < 1/t
by retaining the sixth Taylor term of the exponential.
The same bound times t or t² controls the first or second
low-event absolute moments around the old mean μ, since
0≤μ≤t/2 and 0≤j<t/4 there.

Reference μ lies in [t/2−5/4,t/2] and σ²≤t/4+35/16
by the explicit monotone Gamma bounds. Thus the tilted
mean differs from μ by less than 1 for t≥10^8:
use (210/t)σ plus the controlled low-event first
moment, divided by 1−211/t. Its variance is at most
its second moment about μ, bounded by
 [(1+210/t)σ²+1]/(1−211/t) < t/4+120.
Here (1+210/t)/(1−211/t)≤1+422/t on this range.
In particular the true E[j] exceeds t/2−3, and the true
Var(j) is less than t/4+120, with no asymptotic implicit constant.

## Explicit mode derivative bounds

For all j including 0 and κ∈[1/3,1], one has F_j≥1/144
using the positive coefficient a2/N=2κ² and ℓ_2≥1/32
(the same restrict-to-s≤1/2 estimate at any κ≤1).
Since K_j/K_j(0)≤1, the derivative bounds for each ℓ_m are
 |ℓ_m|≤81, |ℓ_m'|≤972, |ℓ_m''|≤14580
(flank m=4, κ=1/3). For the three a/N coefficients on
this interval the sums of absolute value, first derivative
bound, and second derivative bound are respectively at most
12, 100, 220. To check: the values are bounded individually
by 3,7,2; for higher derivatives use expanded coefficient l1
bounds 10,14,2 and respective degrees 4,3,2.
Product differentiation yields |F_j'|<20000, |F_j''|<400000.
Combining with F_j≥1/144 gives |∂_κ log F_j|<2.9·10^6,
|∂_κ² log F_j|<8.4·10^12. The factor (1+κ)^2 adds at most
2 to each κ log-derivative bound. Use D_X κ=κ(1+κ)≤2,
D_X² κ=κ(1+κ)(1+2κ)≤6 to obtain, conservatively,
 |D_X log g_j|<7·10^6, |D_X² log g_j|<4·10^13
for every j and X≥1/2.

## Explicit sign

For m_j=X u^(j+2) g_j, the weighted slope is
 u D_X log m_j = −jX+ε_j, with |ε_j|≤4·10^6 because u≤1/2.
Its weighted curvature is ≤−jX+10^13 by the last second
derivative estimate. Mixture curvature is posterior mean
of the latter plus variance of the former; the covariance
is bounded by Cauchy–Schwarz. Combine the explicit posterior
bounds at t≥10^8 to get
 u² D_X² log(Xρλ)
 ≤ −t X(2−X)/4 + 3·10^13 + 8·10^6 √t.
Indeed the mean lower bound t/2−3 loses at most 3, the
variance upper bound t/4+120 loses at most 120, the bounded
ε variance loses at most 16·10^12, and sqrt(t/4+120)≤√t.
For t≥10^16 the total errors are ≤(83/1000)t, while
X(2−X)≥3/4. Therefore the right-moving curvature is
<−t/10 as claimed. All constants came from analytic inequalities;
no finite numerical test or publication.
