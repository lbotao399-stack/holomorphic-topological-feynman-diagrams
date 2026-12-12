# Independent review of the recovered all-order period proof

## Decision

Accept the recovered [period theorem audit](../../explore/circuit-general/period-theorem-audit/README.md) within its stated scope. Its arguments prove the square-zero identity for the original topological Gaussian form at every positive loop number and the sharp positive-integer wheel span at every wheel size. The finite checks provide normalization and sign controls; the unrestricted conclusions follow from the displayed proofs.

This is an independent internal review of the recovered files. It does not assert that the earlier unpublished files survived. The default, read-only verifier was rerun separately and reproduced the newly generated receipt exactly. The two textual issues identified below were corrected and inspected before this decision.

The existing C3 deduction was for statements recorded only as derivations checked through finite loop order. This proof closes that stated deduction, so restoring **C3 from 3.875 to 4** is supported. No other score increment is recommended by this review.

## Files reviewed

| File | SHA256 |
|---|---|
| `explore/circuit-general/period-theorem-audit/README.md` | `67832c847d99b1efa956a7f57ad0a11bd7cf8c414ac543ab7cd16e9f6af027a6` |
| `explore/circuit-general/period-theorem-audit/verify.py` | `cc867a231a08660cf93b2d61ce59ee2d836332411f0e92fd876517c24afe28cb` |
| `explore/circuit-general/period-theorem-audit/checks.json` | `345159065d992316ece7c4ee5a2885baa223fcd67bbe71605ec297b0019db835` |

The linked [Paper I wheel proof](../../papers/I_circuits/sections/periods.tex), [sharp-wheel proof](../../explore/circuit-general/wheel-sharp/wheel_sharp.tex), and [complete Fourier boundary proof](../../explore/circuit-general/bulk-fourier/README.md) were read in the relevant ranges. Every input digest recorded by the verifier agrees with the current file.

## Gaussian form and external momenta

The covariance is the original antisymmetric matrix of two-forms

\[
-\frac12 dM\,M^{-1}\wedge dM,
\qquad M=CtC^{\mathsf T}.
\]

The factor and sign agree coefficient by coefficient with the original graph implementation. The proof uses graded cyclicity for the odd entries of `M⁻¹dM`, so every positive even power trace is zero. The entries of `(M⁻¹dM)²` are even and commute. Newton's identities therefore apply over the rational exterior algebra, including its nilpotents, and give zero determinant. The Pfaffian-square identity then gives the square-zero statement for the full original Gaussian form. Odd loop number is covered separately by the centered odd Gaussian moment. No implication that the individual even-loop Pfaffian itself vanishes is used.

Independent real directions multiply these forms. Every finite word of original holomorphic currents is a scalar factor, so the conclusions for at least two topological directions, and for odd loop number with one topological direction, follow at arbitrary size.

At real external Fourier momentum the proof correctly concerns the local lower-boundary limit. The full finite-cutoff form can be nonzero. The cited boundary argument retains every ordered edge-time sector and every mean term. A term with `j` means has the exact scale `r^(j/2) exp(−rP)`; the energy bound absorbs this factor uniformly in the largest edge time. The nonzero cycle minors and original admissibility inequality give an exponent plus one of at least `1/2` for each successive ratio. Consequently the complete integrand has an integrable majorant even with infinite upper cutoff. The original-current tree bound also covers subdivided edges and repeated current insertions.

## Angular reduction and complete wheel span

The normalized Rodrigues identity and all endpoint conditions are valid for integer `q≥2`. After the `ν` integrations by parts, the beta normalization supplies exactly the ratio written in the audit. Expanding the remaining zeroth angular coefficient and applying the finite Vandermonde identity gives the displayed terminating sum. The Vandermonde step is justified first by a convergent beta integral and then by equality of rational functions, so it remains valid when the substituted parameter lies outside that initial integral range.

The finite link identity compares every simple pole and the behavior at infinity. The fan convergence inequalities bound all spectral pole locations. Their multiplicities and the zeros of the spherical multiplicity give the stated maximum orders. Opposite-pole parity cancels the even zeta coefficients. Positivity of the original unsplit harmonic eigenvalues, together with convergence, excludes a polynomial spectral part and the residual divergent simple-pole sum. The finite lower-limit corrections are retained as rational terms.

The `q=3` node classification realizes every required multiplicity pair by permitted cyclic transitions, with no extrapolation from a finite list. The two-node generating function retains the infinity residue, including its contribution to the highest weight before cancellations.

The even-polynomial lemma is valid uniformly. The first homogeneous degree forces all Taylor coefficients from `ceil((n−1)/2)` through `n−1` to vanish. The specified box monomial then gives induction through degree `2n−2`. Upon writing the polynomial as an even part plus its odd part, the difference of the two squares has degree at most `2n−2` and vanishes to order at least `2n−1`. It is identically zero; root multiplicity at `−1` eliminates the odd part. The nonzero highest odd coefficients of the generating polynomials then eliminate every coordinate of an annihilating functional.

This proves full rank of the **formal** coefficient vectors. Passing to the actual real periods proves equality of the stated rational spans without assuming arithmetic independence of the zeta values. The positive cotree identity supplies nesting for larger integer denominator powers, with every summand separately convergent.

## Read-only replay

The following command completed with exit code zero:

```bash
OPENBLAS_NUM_THREADS=1 python explore/circuit-general/period-theorem-audit/verify.py
```

Its final output was:

```text
exterior: passed
original_graphs: passed
angular: passed
wheels: passed
All period-proof controls agree exactly.
```

| Control | Exact coverage |
|---|---|
| Generic odd matrices | Sizes 1 through 4; every required even power trace |
| Positive period matrices | Sizes 2, 4 and 6; nonzero forms whose squares vanish |
| Original graph comparisons | 20 graph records; 846 nonzero original coefficients |
| Missing covariance factor | 17 nonzero normalization mutations detected |
| Original angular expansion | 924 exact spherical beta-moment coefficients, including coefficients beyond termination |
| Even-polynomial and formal-span checks | Every wheel size 3 through 12; formal rank `n−1` |
| Two-node period comparisons | 360 recorded multiplicity comparisons, against the separate residue implementation |
| Highest odd coefficients | 29 weights, from 3 through 59 |
| Complete original radial wheel integrals | 36 values, at sizes 3 through 10 and all tested convergent integer powers |
| Other negative controls | Commuting-entry replacement, omitted rational period and incorrect opposite-pole sign |

The verifier computes its own exterior products, Pfaffian recursion, angular beta moments and binomial coefficient expansion. The original graph and complete radial wheel comparisons retain the established source normalization.

## Corrections closed during review

1. The ordered-chart variables are successive ratios. The actual lower boundary is `r=ε/(x₁⋯x_{E−1})`; the earlier expression with the minimum of those ratios was replaced. The cited source proof already had the correct expression in normalized edge times.
2. The infinity residue has weight `2(N₀+N₁)−5`. It equals `2n−3` at `N₀+N₁=n+1` and can exceed it. The amended paragraph explains the cancellation above the allowed period space and why the annihilating functional sees no contribution in either case.

Both amended paragraphs were inspected after the changes. Neither correction changes the executable coefficient receipt.

## Scope retained

The acceptance covers the original centered Gaussian identity, its stated admissible local Fourier extension, and strictly convergent positive-integer wheel periods. It does not establish a finite-cutoff vanishing statement, a half-integer wheel theorem, new physical assembly, or any unfinished historical census entry. The twistor census is progressing independently and receives no credit from this audit.
