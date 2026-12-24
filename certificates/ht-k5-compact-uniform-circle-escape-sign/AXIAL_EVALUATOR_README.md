# Frozen one-grid axial coefficient evaluator, not run

This candidate implements BOUNDED_AXIAL_COEFFICIENT_CERTIFICATE_DESIGN.md using the compact polynomial interval oracle instead of evaluating Euler primitives. Its sole target is the sign enclosure of the original mode-one leading axial placement coefficient at the already pinned rational template. It has not been executed, imported, compiled, or smoke-tested. Do not run it until authorized.

## Shape, weights, and fixed scope

The script reconstructs the rational disk positions from h=log(101/100), transverse b=(24/25,-24/25,24/25), and c=7/25, asserting the explicit rational template
    a_L=(-201+19392 i)/25857, a_M=-3i/4, a_R=(201+19392 i)/25857.
It also reconstructs the true three cosh(D_i) and ensures the two legs are equal and strictly greater than the base. This matches the authored fixed-circle evaluator (source SHA-256 302db7398aef30dfb76ebdf931f532538591c7cfc053d87ab9a669cf6eb700e3) but imports no file. Rotation by i gives the reference Cayley points; the script checks the rational middle point, outer conjugation, strict Re and Im bounds, and the exact old beta power-series recipe for J_1(exp(-2D))/pi with positive remainder. All 18 original tilt rows are regenerated and the e/n sums and rationalizable parity condition asserted.

Fixed numerical budget: P=256/7, the exact 40-cell compact grid, degree 32, 160-bit directed interval coefficients, and 192 true beta terms. No adaptive budget or shape option. The --smoke flag, if independently authorized, checks rational geometry, the integer recurrence at a constant series, an elementary diagonal matrix identity, and one positive cell; it deliberately does not compute or print a coefficient sign. The default single pilot does not require a preceding smoke run and must obey any separate issued bound.

## Exact arithmetic and coverage

For each cell and positive density, normalize quadratics at their exact real center. The relative analytic Taylor series is computed by an integer recurrence: scale the Taylor variable by twice the common coefficient denominator, then the polynomials D and H in D F' = H F are integral even for half-integer powers. The coefficients of the scaled series times n! satisfy an exact integer recurrence. Separately bound the positive algebraic center on dyadic intervals. Coefficient rounding and the analytic Cauchy tail are accumulated in a uniform cell error. The lower and upper shifted polynomials are proved nonnegative on each cell by a direct true-density lower bound; if this check fails the process fails rather than silently assuming positivity.

On off-diagonal compact cells |p-s|^5 is the known degree-five polynomial from the relative order. Prefix/suffix first six exact moments replace repeated rectangle work. On the single diagonal cell per outer cell the triangle beta identity produces the exact normalized kernel matrix
    (B(i+1,6)+B(j+1,6))/(i+j+7).
Positive lower and upper density polynomials multiply these nonnegative kernels, and the diagonal dot products use one exact integer denominator. Each moment carries its correct sign when an odd moment lies at negative coordinates.

All four exterior strips and two opposite-sign corners use exact polynomial contractions of compact/tail moments. Tail moments use exact inverse coordinate Taylor coefficients and a uniform rational Cauchy remainder on the compactified first variable. Only the two same-sign exterior corners receive the safe positive cap from the fifth moment inequality; the code verifies the raw per-row cap <3e-8. This is attached as [0, cap] before multiplying by each original signed row coefficient. No dependence on an approximate sign or on midpoint sampling is present.

The final printed interval is for sum of actual 18 row integrals with their signed axial coefficients, their true f_1/pi, and the appropriate product of positive Cayley powers. It therefore strips only a common positive factor from the actual fixed-shape leading axial coefficient, plus the constant true phase. The code reports a strict sign only if the final exact interval excludes zero; otherwise it reports STRADDLE. Even a strict result has no implication for the full placement Haar integral, finite-radius sign, or full K5 contrast.

Resource estimate is prospective only: cache reused row densities, perform 40 diagonal matrices per row for each bound, and use 32-degree integer polynomials. A single externally capped 30s/512MiB trial is a plausible target, not a benchmark. No automatic retries, shape changes, rounding changes, or degree increases are permitted on an initial Go.
