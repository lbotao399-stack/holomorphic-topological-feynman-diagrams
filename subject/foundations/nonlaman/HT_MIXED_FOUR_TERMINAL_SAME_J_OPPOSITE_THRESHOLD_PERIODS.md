# Identical elliptic curve and real cycle do not determine the physical middle-threshold period

At normalized zero source, use the actual increasing-v middle-threshold matching coefficient R0 for the ordered pins (a,b,c), so that the physical CCW defect value at h=b² is -2πi R0. Pick the two shapes (1,6/5,16/5) and (1,2,4). They're not related by overall scaling. Both have lambda=(a+b)/(c−a)=1, same j=1728 and the literal same displayed angular curve Y²=r(1−r²) with distinguished interval [0,1] and the same positive orientation. Nevertheless the exact physical coefficients have **opposite** sign. The first shape can equivalently be given with integer pins (5,6,16).

Use I_j=∫₀¹ r^j dr/Y and C_b>0 from the lemniscatic pin-family proof. The ratio I1/I0 is strictly less than 1/2: the symmetric arcsine measure tilts by the strictly decreasing positive factor (1+r)^(-1/2), so pair r and 1−r in the integral of r−1/2 to get a strictly negative integral. The previously derived exact zero-source Hermite formula gives
- at b=6/5, R0/C_b = −(6777 I0 − 13419 I1)/6000 < 0, because 6777 − 13419/2 = 135/2 > 0;
- at b=2, R0/C_b = (23 I0−13 I1)/48 > 0.
For the first, substituting b=6/5 in the polynomial numerators A=b⁴−8b³−28b²+8b+75 and B=b⁴+2b³+10b²−22b−15 gives A=20331/625, B=−13419/625; this is a finite-pin threshold coefficient, not a cusp limit. Hence equality of j, equality of the curve model, and even equality of the real interval cycle does not determine the period of the actual source-dependent matching form. The different rational insertion multipliers are essential.

## Scale-invariant check without a sign comparison

At β=0, uniformly scale all pins by τ>0 and h by τ². The direct v-chart density C scales as τ^−2: the fixed prefactor c_* scales τ^−2, epsilon scales τ², sqrt(v−epsilon T) and (v−V)^(3/2) together τ², Q^(−5/2) scales τ^−5, and dv scales τ. The Kprime density scales as τ^−4, so the divided combination C+4h C'+(4/3)h² C''−(2/3)h Kprime scales uniformly as τ^−2. Analytic continuation preserves that scaling; the additive shift of log(−e) by 2log τ changes only the nonlog part. Thus h0 R0=b² R0 is a scale-invariant way to compare the dimensionful threshold-period values. In particular replacing (1,6/5,16/5) by (5,6,16) multiplies R0 by 1/25 and preserves the contrast signs.

There is a second exact comparison using only integer triples (1,2,4) and (1,3,5), both sharing lambda=1. Prior exact coefficients are
R0(1,2,4)=(23 I0−13 I1)/(384 sqrt(6)),
R0(1,3,5)=(I0−3I1/2)/(48 sqrt(6)).
The scale-invariant difference is
4 R0(1,2,4)−9 R0(1,3,5)=(5 I0+14 I1)/(96 sqrt(6))>0.
This comparison avoids inferring inequality from different displayed coefficients in an unproved period basis: positivity alone gives strict inequality. Likewise the opposite-sign example does not require any discussion of transcendence or independence or normalization by a sign-ambiguous quantity. Both hold with the same explicitly chosen physical orientations; no claim about generic h-order, finite β, or full amplitude equality follows. No numerical dependence assumptions or new heavy calculation are used.
