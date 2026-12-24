# Explicit positive late-mode onset in the actual signed E−A difference

For physical normalized J/4, let b_j=a_E,j−a_A,j (j=k+1) with
E=1344344331, A=2244343341. From the true collision kernel one obtains

 |j⁸ b_j − (6/35)√π| ≤ (5462√π)/j          (j≥64).

In particular every b_j is strictly positive for j≥31862.
The bound is deliberately coarse; it is not a claim that earlier
modes are negative. It yields a finite signed-tail estimate, not
an order for the complete Abel regular coefficient.

## Explicit normal density comparison

Use the exact whole-domain symmetrized signed phase already verified.
At root x put ε=1/j, normal vectors εY,εU, with lengths P,Q and
D=|Y−U|, T=P+Q+D. Set d=j h_yu. The normal metric and the straight
normal segment show
 D≤d≤P+Q≤T and d≤D sinhc(T/j).
Thus d−D≤T³ exp(T/j)/(6j²).
After w=exp(−a/j) the scaled β kernel j²J is the integral of
 e^(−2a+a/j) j sqrt[(1−exp(−2a/j))(1−exp(−2(a+d)/j))] da.
Compare to the exact tangent β density e^(−2a)2sqrt[a(a+D)].
Using x e^(−x)≤1−e^(−x)≤x, this quotient lies between
 exp[−(a+T)/j] and exp[(a+T/2)/j].
The upper also uses sqrt[(a+d)/(a+D)]≤sqrt(sinhc(T/j))
≤exp(T/(2j)). Null degeneracies of the density can be discarded.

Write B=e^(−T−2a)2sqrt[a(a+D)], and B_j for the full positive
scaled collision density before the signed score, relative to the
same root product. True pair attenuation including mode k=j−1
is exp[−(P+Q+d)+d/(2j)]. The two site ratios cost at most
exp[±(7/2)(P+Q)/j], and the two normal volume ratios lie between
1 and exp[(P+Q)/j]. Consequently

 exp[−(a+(9/2)T)/j − T³ exp(T/j)/(6j²)] ≤ B_j/B
                                      ≤ exp[(a+(11/2)T)/j].

All inequalities are global in the tangent vectors, so no fixed
finite normal cutoff is inserted. The exact full root star is
the same as in the independent integrated collision slope.

## Signed score control and explicit integrated error

Let Q_j be j² times the exact signed score and Q its quadratic
tangent limit. If Y_s and X_s are the two axial differences, then
|jY_s|≤T, |jX_s|≤T/2. Their deviations from the linear tangent
values are bounded by T²/(2j),T²/(4j), since the covariant
Hessian of s has norm at most one (half the difference of two
log-Poisson Hessians). The quadratic term is (5/8)Y_s²−X_s²/2
and hence |Q|≤T². Use cosh X cosh Y as the mean of cosh(X±Y)
and cosh Taylor remainder ≤|v|⁴ exp(|v|)/24. This gives
 |Q_j−Q|≤T³/j + T⁴ exp(2T/j)/(2j²).

Combine via B_j(Q_j−Q)+(B_j−B)Q. For the lower-bound
comparison use 1−e^(−u)≤u, and for the upper use e^u−1≤u e^u.
The absolute error is bounded by

 B exp[(a+8T)/j]/j · [7T³ + aT² + T⁴/(2j) + T⁵/(6j)].

For j≥64 replace the exponential in the product by
exp(−127a/64−7T/8), and bound 2sqrt[a(a+D)]≤2a+T.
The exact tangent mass baseline is ∫exp(−T)=4π²/7;
hence every T^n moment at rate β multiplies it by
(4)_n β^(-4−n). The exact root star times external
normalization times this baseline is (8/15)√π. Thus
integrating the error reduces to four positive rational
polynomial moments in a and T. The Fraction replay shows
the resulting multiplier of √π/j is <5462. In particular
(6/35)−5462/j>0 for j≥31862.

For any integer J≥31862 the weighted late tail consequently
has the explicit bracket

 (6/35)√π Σ_(j≥J)j^-3  ± 5462√π Σ_(j≥J)j^-4.

Each remainder is absolutely controlled without a radial
cutoff. This is a quantitative onset and tail estimate,
not a near-range conjecture. A controlled finite prefix
through even much smaller j may remain the practical
bottleneck for the whole fifth regular comparison.

Replay the exact remainder moments with `python3 replay.py`.
