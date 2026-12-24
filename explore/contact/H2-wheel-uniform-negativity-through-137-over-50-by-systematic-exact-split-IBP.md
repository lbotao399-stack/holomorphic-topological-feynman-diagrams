# Systematic exact split-IBP narrows the uniform wheel sign threshold to less than 0.001852

Fix the same physical reflection projection S_+⊗A_−, pinned short rim 1, and split-spoke total 2. The common fused rates are p=q=b, and the outer short spoke rates t,c are arbitrary positive. The fully middle- and split-integrated stripped kernel is now strictly negative for
    **0 < b <= 137/50 = 2.74 and all t,c>0.**
This is not a sign of the full projective integral and does not cover unequal fused rates or variable split total.

## Rational null polynomial hierarchy

After middle-rate Beta integration and split reflection, clear the positive denominator U^6 P^7, where u=y² is the even split variable, P=T(y)T(−y), and U does not depend on u. Multiply the raw numerator J by the prior positive integer 4084080. The split sign scalar is proportional to the integral of J/(U^6 P^7) against w(u)=u^(−1/2)(1−u)^(1/2)du.

For a split polynomial S(u) the exact null numerator is
    L(S)=P[(1−4u)S+2u(1−u)S_u]−12u(1−u)P_u S.
Indeed w L(S)/P^7 = 2 d/du[u^(1/2)(1−u)^(3/2) S/P^6], whose boundary values vanish for positive rate shapes. U^6 is independent of the split, so adding L(S) to the cleared numerator changes no integrated coefficient. The previous constant-in-u correction is a special case.

Use these 24 explicit candidate source polynomials:
    S_(m,e,k,h)=(t^(17−2k)+c^(17−2k)) b^e (4b−9)^h u^m P^k.
The ordered list consists of (m,e,0,0) for m=0,...,8 and e=0,8; (m,0,2,0) for m=0,1,2; and (m,0,0,1) for m=0,1,2. Their null corrections have split degree at most 13 in u. Choose one fixed integer coefficient vector for each of the three closed intervals
    [5/2,27/10], [27/10,273/100], [273/100,137/50].
The exact integer vectors are directly embedded in the standalone replay, in the displayed candidate order. They are in the integer-cleared numerator convention and may have either sign. Numerical linear programming was used solely to propose coefficient vectors, followed by integer rounding. The proof and standalone verification do not depend on a solver, floating-point margins, or a sampling argument.

## Exact verification

For each interval add the explicitly supplied integer combination of the 24 null polynomials, convert u to degree-13 Bernstein exactly, keep ordinary positive powers in t and c (represented as t and g=c/t), and convert the remaining b coefficients to the Bernstein basis on that closed interval. Every resulting mixed coefficient is nonpositive, exactly over Q. For each of 14 u-Bernstein indices the unchanged t^0c^0 row is strictly negative throughout its b interval, including the endpoints. Thus the corrected numerator is strictly negative for all positive outer rates and every u in the closed split interval, while the exact integral is unchanged. This extends the earlier proved range through 5/2 across all three intervals, which meet at their endpoints. The certificate intentionally permits the *uncorrected* numerator to take positive pointwise values in parts of the split.

Consequently the unknown global uniform threshold within this fixed common-fused family is bracketed by
    137/50 <= b_uniform <= b_infty < 89845/32768,
a gap of at most (89845/32768−137/50)=1517/819200<0.001852. The upper bound is from the previously verified joint extreme-asymmetry limit, not a hypothetical positivity of a coefficient row. Neither equality is claimed. The separate nonzero-residue argument explains why a bounded-complexity rational pointwise-IBP hierarchy cannot reach the exact boundary threshold simply by holding its degree and pole orders fixed.

Pure exact replay: ht-contact-H2-wheel-uniform-negativity-through-137-over-50-exact-ibp-replay-2026-12-21.py. Dependency for the range through 5/2: ht-contact-H2-wheel-uniform-negativity-through-five-halves-by-split-ibp-2026-12-21.md.
