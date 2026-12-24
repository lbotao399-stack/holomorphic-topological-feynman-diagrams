# Exact global outer-rate thresholds for two anisotropic physical outgoing corners

Use the globally twice-reduced Q/8 wheel numerator, with b=1. The two anisotropic outgoing rays u=(lambda^10,lambda,lambda²) and u=(lambda^10,lambda²,lambda) have distinct actual leading sign transitions as the surviving rate a varies over its entire positive axis. For the first direction the unique leading threshold is
    a_* in (150568217/16777216, 75284117/8388608), approximately 8.974565;
for the second the unique leading threshold is
    a_** in (145023967/4194304, 9063999/262144), approximately 34.57641.
The density has strictly negative leading coefficient below its threshold and strictly positive above it. At the exact threshold the leading coefficient vanishes (the higher lambda terms are not classified here). For any fixed outer a off a threshold, these are actual asymptotic signs of the physical unpaired density, not signs of the full split integral. The complete unit survivor fibre is separately known to stay negative throughout these outer transitions.

The two unique Newton exponents are e=(0,6,5) and e=(0,5,6), respectively, both of weighted degree 16; this is explicitly verified in the pure outgoing support. Evaluating v at (a,1,1), the two signed coefficients have common positive denominator and numerator P_e(a)+Q_e(a)Phi(1+2a). All four exact rational polynomials P_e,Q_e are emitted by the whole-source replay; no coefficient is fitted from a sign scan. They are obtained by taking Newton terms only after both global star factors have been removed, then contracting the remaining angular labels exactly.

## Exact one-variable proof

Set x=sqrt(1+2a)>1 and write the sign as the sign of
    x Q_e((x²−1)/2) [R(x)+atan(1/x)],
where R=P_e/(x Q_e) after substituting a=(x²−1)/2. The derivative of the bracket is rational, R′−1/(1+x²). Exact real-root isolation shows for each ray a single simple pole and exactly two simple critical points, in the order critical maximum, pole, critical minimum. The coefficient multiplying the bracket changes sign only at that pole and has no common zero with P_e there. Directed interval Horner bounds and the alternating atan series verify that the first maximum is strictly negative; the derivative signs start positive and alternate at the two critical points. The bracket tends to zero at infinity, so after the final critical point it increases from negative values and cannot cross. On the interval from the pole to the second critical point it decreases strictly, and the rational threshold bracket gives a directed sign change, hence exactly one simple zero. The potential pole itself is not a zero of the signed kernel coefficient (the unfactored P_e there is nonzero). This proves the global classification.

All root locations are rationally isolated; the approximate decimals above are explanatory only. The standalone regenerates the signed physical Q, both global star divisions, Newton antichain extraction and exact directed one-variable tests.

The [standalone replay](ht-contact-H2-wheel-anisotropic-outgoing-corner-axis-thresholds-2026-12-21-replay.py) was independently run from the signed source with no cached numerical data and completed all assertions.
