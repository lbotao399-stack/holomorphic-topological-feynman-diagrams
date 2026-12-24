# Calibrated gain reduces signed K5 shape recovery to four caps

At the true right critical source, with unknown additive offset but KNOWN gain, four signed-cap readings (.001,.160,.461,.999) recover the full local unordered triangle (r,gamma,q=e²). Adjacent differences remove the offset, leaving three exact physical shape observations. Four is dimension-minimal (three shape coordinates plus one unknown raw offset), so the old five readings are not needed under genuine gain calibration. The same four-level design is independently certified for two distinct conventions of gain; they are not interchangeable.

* **Known reduced gain** means the coefficient multiplying the normalized signed cap integral used in the Fourier checker is known and shape-independent. At the reference, interval determinant of the three adjacent reduced-difference derivatives lies in (−.000795947,−.000795944). First-order raw inverse row upper bounds (34.936,156.669,20.784), in units of the reciprocal reduced gain.
* **Known actual external gain** means calibrated external gain in the original pinned prephase normalization, with known source factor C_src=beta(H)[(1−r_M²)(1−r_F²)]^(7/2) times a universal constant restored. The adjacent derivatives divided by G_external C_src(reference) are ΔI′+(∂ log C_src) ΔI; the exact source log-gradient in (r,gamma,q) is enclosed near (−7.876620545,.742335084,−14.279604858). Determinant lies in (−.000316426,−.000316423), raw inverse row uppers (42.519,152.206,28.781) in reciprocal reference physical gain units. If an additional source-only factor or phase is unknown, it is not magically calibrated; use the earlier unknown-gain five-cap experiment.

Thus real gain calibration gives substantially better coefficients than the unknown-gain five-cap design (roughly 1248,288,444 in comparable reference units), despite fewer readings. The two gain conventions produce different tradeoffs because even knowing the original source factor does not make it constant along physical shape deformations. As a fallback subset of the prior five levels, discarding .080 and retaining (.001,.204,.487,.999) is also exact full rank, with row uppers (38.364,173.039,21.915) and (41.655,169.457,30.909) in reduced and restored conventions respectively (separate author directed checker).

## Exact calibrated continuum lower benchmarks

For each calibration convention we used physical shape paths with gain fixed and only offset adjusted. Tangents in (r,gamma,q) with their harmless offset in the reduced cumulative convention are:
   reduced radius (1,2.47131,−.54894), offset .0105405;
   reduced opening (.18613,1,−.13254), offset −.0063842;
   restored radius (1,−.26514,−.25668), offset .0294530;
   restored opening (.05258,1,−.18897), offset −.0065714.
For restored convention add the exact ell·v times the reduced baseline cap derivative; this is mandatory to keep physical external gain fixed. Reverse each whole path if needed to enter q≥0 from equality, preserving absolute response. Directed Fourier antiderivative supremum guards over ALL cap levels are, respectively, <.031554, .006386, .029835, .006574. They use an exact dense-grid polynomial bound with maximum second derivative Σ k|s_k| and linear interpolation remainder M2 Δ²/8; the true previously bounded Fourier alias/tail is added. Thus no fitting of extrema from scouts or sample subsets enters the lower bounds.

The usual actual-physical two-hypothesis midpoint argument converts each continuum supremum M to deterministic local minimax error coefficient ≥|v_component|/M, in normalized raw gain units. Opening tangents also benchmark q via their nonzero q components. The certified common four-cap design above is therefore within factors
   known reduced gain: (1.103, 1.00049, 1.00141) for (r,gamma,q);
   known restored physical gain: (1.269, 1.00061, 1.00126).
In both cases opening and split-variable errors are within 0.15% of the continuum lower benchmark, whereas radius is a deliberate design tradeoff (roughly 10% or 27%). This is near-optimality with quantitative witnesses, not equality to the continuum optimum. The physical leg-magnitude q^(1/2) rate at the symmetric wall inherits square roots of the q constants as in earlier minimax argument.

For interpretation, the local linear design dual is min total-variation of a signed unbiased contrast μ (integrating the sensitivity functions to the target vector), versus max target pairing with a tangent v whose cap response has sup ≤1. Weak duality is immediate from the signed integral; equality at a specific design would require its contrast signs supported on actual dual saturation points. Here directed sup bounds give tight inequalities, not an assumed exact saturation. Local deterministic lower bounds additionally lift the tangents to genuine K5 state pairs, so they are not restricted to linear estimators. No nonlinear finite-noise radius, remote shape inverse, or global cap optimum is asserted.


Independent cold check `python signed_calibrated_four_caps_and_continuum.py` reproduces the directed Fourier enclosure and all physical comparison inequalities. No unknown phase is treated as calibrated. The [joint max-norm stability bound](102-CALIBRATED-FOUR-JOINT-STABILITY.md) gives a deliberately small explicit nonlinear neighborhood.
