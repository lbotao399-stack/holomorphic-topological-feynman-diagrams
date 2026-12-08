# Independent review of all-angle cubic Wilson exchanges

This internal AI review was performed separately from the implementation on
8 December 2026. The reviewed files are
[`angular-exchanges.md`](../../explore/line-defects/4d-cs-crossing/angular-exchanges.md)
and
[`angular_exchanges.py`](../../explore/line-defects/4d-cs-crossing/angular_exchanges.py).
The previous perpendicular integration and its color conventions were
independently replayed before this extension was reviewed.

## What is new

The earlier all-angle double trace fixed only
\(p_0(\theta)-p_0(\pi-\theta)\). The perpendicular calculation fixed one
value of the remaining symmetric function. The new calculation determines
\(p_0(\theta)\) itself for every \(0<\theta<\pi\), hence all six individual
ordering integrals and both coefficients of their complete color operator.
The new information is the full symmetric angular dependence needed by the
untraced graphs, rather than further isolated angle values.

## Derivation checks

The positive-quadrant Gaussian integral follows directly by setting the two
radial variables to polar coordinates. Its remaining angular integral is
\(\int_0^{\pi/2}d\phi/(1-h\sin2\phi)\); the tangent substitution gives
\((\pi/2+\arcsin h)/\sqrt{1-h^2}\). Differentiation with respect to the
correlation argument supplies the required product of radial variables.
Restoring the original Gaussian normalization gives exactly the conditional
triangle-angle density in the report.

Both antiderivatives were checked: differentiating the stated conditional
cumulative distribution gives that density, and differentiating
\([b^2-\arccos(-\rho\cos b)^2]/(2\pi)\) gives the cumulative distribution.
The conditional positive-part expectation has the correct derivative and
vanishes at the upper endpoint. Averaging it over the existing correlation
measure therefore gives the original no-inversion probability, including
the factor of three from the three triangle angles.

The mixing-ratio density is positive and normalized. Its series expansion
and two elementary beta integrals produce the stated integer and
half-integer moments. The displayed partial fractions telescope exactly;
the recurrence holds at general positive real order. Combining this
recurrence with the exact arcsine Taylor coefficients gives the two
expectation differential equations at every coefficient order. Both
elementary expressions satisfy these equations. The first expectation's
oddness and fixed first derivative, and the second expectation's evenness,
exclude the only possible homogeneous term. This establishes the analytic
solutions, not just agreement of finitely many coefficients. Bounded
convergence supplies their endpoints.

Substitution of these expectations into the original angle integral gives
the printed elementary formula. It uses neither determinant fusion nor the
old parity formula as an input. The scalar coefficients include exactly
the original first-line ordering factor \(1/6\).

All six positive ordering chambers are nonempty at any transverse angle.
The original product measure is finite. These facts establish convergence
and strict positivity before cancellations in the closed expressions.

## Independent checks and reproducibility

The full default analytic replay was run independently and passed. It covers
the Gaussian density and both primitives, all-order coefficient recurrences,
both expectation equations and initial conditions, the scalar sum, mean
inversion count, reflection identities, both endpoint limits and derivatives,
and the original perpendicular values. The independently derived old
parity relation with the two-vertex integral also agrees exactly.

The complete symbolic-rank color sum agrees with a separate manual
contraction of the six displayed tensors. Every matrix entry of every
color tensor passes at ranks two, three and four. Thus the extension
retains both color coefficients; it does not infer them from their trace.

The implementation's independent 96-term series integrations give rational
enclosures for four original-measure probabilities, at
\(\theta=\pi/3,2\pi/3,\pi/4,3\pi/4\), with interval width less than
\(10^{-27}\). The elementary values lie strictly inside those intervals.
The same rational intervals certify all twenty-four individual positive
ordering weights at these angles. These enclosures support the analytic
proof; interval agreement alone would not prove the formula.

A second, separately written reviewer program,
[`verify_angular_exchange_measure.py`](verify_angular_exchange_measure.py),
uses only the Python standard library and twenty terms. It integrates the
original correlation measure by the positive arcsine series, with separate
rational interval arithmetic, a different tail bound and independent
Machin and integer-square-root bounds. It gives

\[
\frac{175474084311}{500000000000}
<p_0(\pi/3)<
\frac{350948168623}{1000000000000},
\]

\[
\frac{78552041409}{1000000000000}
<p_0(2\pi/3)<
\frac{7855204141}{100000000000}.
\]

Both candidate elementary values are strictly enclosed. The exact values
being checked are

\[
p_0(\pi/3)=\frac79+\frac1{\pi^2}
+\frac2{\sqrt3\pi}-\frac{40\pi}{81\sqrt3},
\]

\[
p_0(2\pi/3)=-\frac59+\frac1{\pi^2}
-\frac1{\sqrt3\pi}+\frac{32\pi}{81\sqrt3}.
\]

Successful replay commands:

```sh
python3 explore/line-defects/4d-cs-crossing/angular_exchanges.py
python3 notes/reviews/verify_angular_exchange_measure.py
```

## Score assessment and scope

Under the existing A4 criterion, a further partial increment of
\(1/16\), from 3.3125 to 3.375, is supported. The previous \(1/16\) for
the perpendicular graphs remains separate: this increment completes their
previously unknown angular functions. There is no second increment under
A1 for the same six graphs. No change to the rubric or its full-mark
conditions is justified.

Together with the already reviewed imported results, this gives

\[
88.1875+\frac1{16}=88.25.
\]

Any separate higher-dimensional sign result has its own evidence and score
assessment. Individual interacting bulk graphs, four-exchange graphs and
the other unresolved defect sectors remain open. No full-crossing
subtraction receives direct-integration credit. This is an internal review
and adds no external peer-review or publication credit.
