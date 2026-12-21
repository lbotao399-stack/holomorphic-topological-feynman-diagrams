# Optional tighter intercept enclosure without recomputing its quadrature

Actual accepted center about 0.5311558024, old radius 4.35774216957e−4. Its arithmetic allowance is 3.18704715373e−5 (7.314%); analytic remainder accounts for 92.686%. The two 95-point middle directions each contribute 1.52120377668e−4 (34.908%). Thus improving arithmetic alone cannot materially reduce this receipt's total radius.

## Exact sharper analytic rectangle, same nodes/moments/center

In the prior one-axis ellipse proof use the **actual maximum** of each adjacent determinant ratio and its reciprocal; the maxima are exact positive fractions from measure_audit.py, independently verified on polynomials for both a and d. The proof needs inequalities at their endpoints, so non-strict equality in selection of the cap R is harmless while eta>0 stays strict. For ellipse parameter rho set
    M=(rho+1/rho)/2, e=(M−1)/2,
    eta=(1−e(R−1))/(1+e(R+1)).
The existing derivation before coarse bounding already gives a varied-axis analytic envelope multiplier M^(-5/2) eta^(-37/2), not just eta^(-19). Retain it as M^(-2) eta^(-19) sqrt(eta/M) and rationally bound the square root from above with denominator 10^12. Exact integer sqrt comparison shows the upward rational safely encloses it. The other three positive Gauss/integral masses remain bounded by (6/L_j) each by the original Hermite minorization; no simultaneous multicomplex assumption is used. Chebyshev truncation and its tensor telescope then give exactly
    576 C L_i M^(-2) eta^(-19) upper_sqrt(eta/M) rho^(1−2 N_i)/(rho−1).
It applies to unchanged Q_N and hence to the same accepted signed center; optimizing an analytic certificate parameter is not requadrature or a numerical fit. Every selected rational ellipse separately checks eta>0. Use outward arithmetic and keep the *original* accepted arithmetic term unchanged.

For the actual intercept envelope C≈54077.08956, rationals rho=(1371/1000,669/500,669/500,1287/1000) give directional error caps approximately (9.912e−6,2.644e−5,2.570e−5,1.854e−5). Total radius falls to 0.00011244799521764541 (about 3.88× improvement) without reading the signed merged P, saved moment tensor, or recomputing any center. Exact fractions and input receipt pins are in choices.json/design.py. This is a separate proof budget on the same accepted center; the original sealed box remains unchanged. If a later new certified contraction is warranted, all-110 nodes are already in the pinned node file; recompute their positive moment tensor and reuse same proof ratios/ellipses under the original ≤160 per-axis arithmetic ledger. Candidate analytic radii would scale by rho^(-2(110−N_i)); then arithmetic and last axis dominate. No such rerun occurred.

## Stronger optional positive numerical rounding

For filtered exact signed coefficients, the factor multiplying a pathwise relative error should be the discrete positive absolute-control contraction Q_abs = Σ |p_I| M_I, not the signed center and not necessarily the coarse C·6^4. Filtering must be an exact identity on signed Bernstein coefficients before interval arithmetic; do not drop numerical terms or change the chart. The algebraic basis weights are nonnegative and the already verified moment-array pathwise ledger can be applied to each individual positive moment. If a future independent exact binary64 audit certifies
    |hatQ_abs−Q_abs| ≤ gamma Q_abs+delta_abs,
then Q_abs ≤ (hatQ_abs+delta_abs)/(1−gamma). Consequently the signed rounding allowance is safely at most
    gamma·min(C·6^4, (hatQ_abs+delta_abs)/(1−gamma)) + delta_signed.
Use gamma=4096·2^-53/(1−4096·2^-53) conservatively on both paths, and separate proven underflow allowances. Compute hatQ_abs from the same pinned converted signed coefficient dyadics and existing pinned positive moment dyadics using exact integer mantissa alignment (or rigorously upward interval summation), never from abs(signed center). The exact conversion and each componentwise relative premise must be recorded, along with permitted normal/underflow ranges. If that extra certified positive contraction is not available, retain old arithmetic bound; do not replace it by an estimate. This only reduces arithmetic (about 7.3% of old radius); the no-rerun ellipse improvement above is the principal gain.

All experimental work here is exact arithmetic on frozen small receipts only. No masked access, signed/absolute physical dot product, new moment evaluation, or quadrature launch.


Independent cold replay reproduced both the exact adjacent-ratio audit and every rational error term. With unchanged accepted arithmetic allowance, the sharper certified interval is `(0.5310433544, 0.5312682505)`, rounded outward. Run `python3 rebudget_intercept.py --accepted . --measure measure_receipt.json` from this packet. This re-estimates a proof bound; it does not change nodes or rerun a moment computation.
