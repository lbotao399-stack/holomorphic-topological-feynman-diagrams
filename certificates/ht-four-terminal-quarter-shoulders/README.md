# Both ratio shoulders exclude a finite real fold through quarter time

For the corrected physical four-terminal family, the two ratio ranges
- 1 < b ≤ 100/99, and
- 59/50 ≤ b ≤ 6/5

each have exactly two real roots for every 0<t≤1/4. Both roots are positive in phase and simple. The previous [full ratio strip through 2/25](../ht-four-terminal-t080/README.md) covers the early portion of both shoulders. The independently replayed density and source guards here cover the added layer.

If the first finite real discriminant in the whole ratio strip occurs at or below t=1/4, its ratio is strictly in (100/99,59/50). If the root there is an ordinary double, the stationarity condition F_b=0 follows by the implicit-function exclusion of an earlier nearby time. Higher multiplicity remains a separate possibility. The global lower bound on the first discriminant remains 2/25, not 1/4.

The exact mass and sign guards give strict concavity of the source after removing its positive endpoint exponential on the whole real line. Combined with the two positive-side witnesses and the negative right-end behavior, this excludes negative-phase roots by the positive secant from the origin to the positive witness. On the low-ratio shoulder, covariance under increasing pin tilt improves the conditional angular moment bound; see LOW_PROOF.md. The separated-pin faces b=1 and t=0 are excluded throughout.

Run the four Python source and density files (SymPy and NumPy). Both original and independent cold invocations finished with exact sign guards and exit zero. The printed decimals are diagnostics.
