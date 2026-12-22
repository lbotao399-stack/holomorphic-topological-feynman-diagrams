# Sharper analytic KAK radial window by even coefficient majorants

Use the same fixed true triangle and exact double orientation mean Phi(tau) in KAK_DOUBLE_PARSEVAL.md, with all original mark beta factors and with only its common positive placement normalization, true phase, and pi removed. The single authorized circle evaluator, source SHA-256 302db7398aef30dfb76ebdf931f532538591c7cfc053d87ab9a669cf6eb700e3, gave unphased outward mark intervals

    outer each: [-.0000637439650445065764620, -.0000637439650445065764619],
    middle:     [ .0000020793311037274924069,  .0000020793311037274952735].

Their upper sum is < -.000125. At tau=0 the second KAK angle is redundant, so this is also the upper for Phi(0). The actual double-angle mean Phi is even in tau, by conjugating the boost by a rotation through pi and integrating both angles.

At the same base configuration the absolute monomial sum is bounded above by
    B = 6 * (7/27) * (176/25)^5 / 4096 < 33/5.
Indeed the true P5 product of apex and its near-antipodal base is at most exp(1/28)/4 <= 7/27, the remaining P5 is <=A/2, A=176/25, and the axial tilt is <=A^3. The original (P0P3) product is <=1/128, and f_1/pi<=A/16. All quantities and true distances are those in the fixed template. These bounds hold at every combination of angles at tau=0.

For its exact Poisson row write each analytic denominator as L(0)(1+tau Lambda), with |Lambda|<=A. Conjugate angular coefficients are continued analytically in tau, not conjugating the parameter itself. Each paired denominator has the exact positive exponent data of the KAK proof, total power 20 across both conjugate halves. The row numerator is (1-tau^2)^10. Therefore a coefficientwise absolute power-series majorant for the multiplier relative to its base row is
    H(t)=(1+t^2)^10 (1-A t)^(-20).
Although an individual multiplier need not be even, the actual Phi is even; retain only the even coefficients in bounding Phi(tau)-Phi(0). Its quadratic majorant coefficient is 10+210 A^2 <10418. Also
    H(1/100)=(10001/10000)^10 (625/581)^20 <5.
By positivity of majorant coefficients, each coefficient [t^n]H <= 5*100^n. With B<33/5, the resulting exact bound at real |tau|<=1/23500 is
    |Phi(tau)-Phi(0)|
     <= (33/5) [10418 tau^2 + 5(100 tau)^4/(1-(100 tau)^2)]
     < 68766 tau^2.
The last strict comparison away from tau=0 follows by bounding the remainder-to-tau-squared at tau=1/23500 in the corresponding rational expression; at zero the difference is zero. In particular 68766/(23500)^2 < .0001246 < .000125. Thus the exact original double angle integrand stays strictly negative throughout 0<=tau<=1/23500, more than twice the radius of the earlier disk-Cauchy bound.

The Haar radial density is 4 tau d tau/(1-tau^2)^2 up to the same positive 2 pi convention described earlier. Since the sign is fixed on this interval, the magnitude in the stated stripped unphased units is strictly greater than
    integral_0^(1/23500) 4 tau (.000125 -68766 tau^2) d tau
      = 2*.000125/(23500)^2 - 68766/(23500)^4
      > 2.2e-13.
All displayed comparisons are rational inequalities. The true phase is positive and constant for the fixed shape and does not preserve this prephase magnitude if reinstated.

For comparison, direct Cauchy-disk optimization of r/sqrt((1+r^2)^10 (1-Ar)^(-20)) gives the unique positive stationary root of 1-11 A r-9 r^2-A r^3=0, already near the previously used 1/80. The improvement here comes from the even Taylor coefficient majorant, not increasing the analytic disk radius. The conclusion remains a small partial Haar band, not a sign of the radial complement or the full graph.
