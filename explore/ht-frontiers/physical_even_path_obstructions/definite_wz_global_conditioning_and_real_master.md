# Global old WZ conditioning and a stable one-dimensional real dilog master

This applies to the original raw physical X,Y,Z,W old widths of the signed n10 graph, not to a sampled slice or to a modified source. The only input is the fixed old cycle matrix and old positive held weights. The determinant convention is a=a0+a1 W, d=d0+d1 W, a0=A+B Z, d1=C+D Z and h=h0+h1 Z, with a1d0−a0d1=h². In particular X,Y,Z are each their raw physical variables, not the normalized old width variables used elsewhere.

## Exact global old geometry and improved width-master conditioning

The standalone replay definite_wz_global_conditioning_exact.py reconstructs the determinant polynomials by rank-one multilinearity from the eight zero/one tuples in X,Y,Z and the four W/return determinant controls at each point. It separately reconstructs h by the cofactor cross and verifies the full polynomial identity. Every coefficient of h0,h1, A,B,C,D is strictly positive. On the entire nonnegative outer quadrant this gives h>0 along the physical Z axis. The zero Z_h=−h0/h1 is always negative and the following three bivariate polynomials have strictly positive coefficients:
   C h1−D h0,   A h1−B h0,   C B−D A.
Hence S_h=sqrt(d1(Z_h)) and T_h=sqrt(a0(Z_h)) are real positive, and the simultaneous rationalization has strictly positive Δ=C−DA/B throughout. No physical h=0 splittings or degenerate W→Z conics arise at any positive X,Y.

For polynomials with the same monomial support and positive coefficients, their ratio on nonnegative coordinates is a convex combination of the corresponding coefficient ratios. Applying this to the actual 27 coefficient entries in h² and a0 d1 produces the exact all-X,Y,Z bound
   9011955938044080025000/169845674547333876323249009
       ≤ κ=h²/(a0 d1) ≤
   505523675305404756125000/127170138329141730511251.
The lower bound exceeds 1/20000 and the upper bound is strictly below 4. In particular the prior W-only positive series parameter κ/(1+κ) is now uniformly <4/5 in every actual W fibre. This bound uses paired coefficients of the actual graph and replaces the much looser product-of-separate-maxima estimate.

For q0=D h0/(C h1), a second paired coefficient test gives
   1765742282461414257/1013821556618045057257
       ≤ q0 ≤
   24143729375329854248965000/28213595198689751305453997.
In particular 1/600<q0<6/7. The same method certifies the positive dimensionless ratios a0(Z_h)/A and Δ/C in the exact replay. These inequalities include X=0 or Y=0 by continuity and remain regular on the product compactification boundaries.

## A compact real master suitable for certified quadrature

Let v=(S−S_h)/(S+S_h). It increases from v0=(sqrt C−S_h)/(sqrt C+S_h) to one over the entire positive Z axis, and
   v0=q0/(1+sqrt(1−q0))²,   1/2400 < v0 < 1/2.
The canonical W→Z weight-two master from definite_wz_single_dilog_master.md is exactly 2i times
   A_master(X,Y)=∫_(v0)^1 atan(R(v)) dv/v,
   R(v)=4 h1 S_h v / [D(1+v) sqrt(T_h²(1−v)²+4 (B/D) S_h² v)].
This is obtained by substituting S=S_h(1+v)/(1−v) and Z=Z_h+(S²−S_h²)/D. The integrand is real, positive and regular, with no removable or genuine poles along its interval. The formula remains stable near small positive v by evaluating atan(R)/R separately from R/v. Also 1/142<R<2 from κ, hence a global crude rigorous enclosure is
   log(2)/143 < A_master < atan(2) log(2400).
A practical pointwise directed evaluator needs only square roots, one real arctangent, and one smooth compact integral. The arctangent can be reduced by the exact half-angle u=R/(1+sqrt(1+R²))<2/(1+sqrt 5) and bounded by its alternating Taylor series. The separate elementary rational/log terms and signed outer residual still need certified evaluation; positivity of this canonical master is not positivity of the total graph.

## Actual signed residue witness at raw X=Y=1

The supplied actual 196 P* coefficients are in definite_wz_signed_raw_xy11_coefficients.md (rows in Z, columns in W). The exact Fraction replay definite_wz_single_master_exact_xy11.py checks the determinant identity, then performs the finite Laurent coefficient sum for the fully signed numerator. Its receipt definite_wz_single_master_exact_xy11_receipt.json contains the full exact fraction. It gives c/(-i S_h)<0 and nonzero reductions 422008 mod 1000003, 416397 mod 1000033. Since S_h>0, the canonical definite contribution c·(2i A_master) is strictly negative at that fixed outer point. This also proves that c is not identically zero as an old-shape algebraic function, so the single nonzero dilog master is generically present. Its nonzero indefinite logarithmic symbol follows from global Δ>0, h nonzero, plus the disjoint divisors of L and B as in the prior note. This statement does not decide arithmetic independence at definite algebraic endpoints or the sign of the total outer integral.

## A genuine elementary old-shape locus within the positive domain

The exact same signed Taylor residue formula, applied to period's independent actual rational fixtures X=Y=25/9 and X=Y=5, gives opposite signs for c/(-iS_h): negative at 25/9 (modular receipts 903824 and 752732) and positive at 5 (484012 and 27625). The full exact rational values are staged in definite_wz_real_elementary_locus_exact_bracket_receipt.json. Because the old geometry is nondegenerate everywhere on the positive diagonal, c/(-iS_h) is a continuous rational function of t=X=Y there. It follows that at least one **real algebraic** fixed outer shape t lies strictly in (25/9,5), where the exact coefficient vanishes and the whole W→Z indefinite inner integration reduces to elementary functions (and its definite endpoint values to their limits). This is a genuine exception to generic necessity of the single dilog channel, not a singular geometry or change in physical source. It does not identify the full set or count of elementary shapes.

A safe algebraic degree bound for this witness is 184. On the diagonal each old determinant Z coefficient and h0,h1 has t degree ≤2; let L=d1(0)h1−d1'h0, a degree≤4 positive polynomial. Each p_n coefficient in Z has t degree≤26. In the exact c/(-iS_h) Taylor formula write a+b+c=28−2j for the differentiation orders on p_n, on d0^(n−j)a1^(6−j), and on the d1 factor respectively. In the evaluated numerator, the first group after clearing h1^(13−a) has degree≤52−2a, the second after clearing h1^(n+6−2j−b) has degree≤4(n+6−2j)−2b. The last gives (d1')^c(L/h1)^(7−n−c). Combining the explicit h1^(2j−29), the common denominator is bounded by h1^27 L^34: the residual h1 denominator exponent in a single term equals 27−2j. After multiplying up, the numerator degree is at most
    (52−2a)+(4(n+6−2j)−2b)+2c+4(41−n−c)+4j =184.
Both clearing polynomials are strictly positive at positive t. This is just a coarse degree certificate for a real algebraic elementary locus without requiring a new diagonal grid.