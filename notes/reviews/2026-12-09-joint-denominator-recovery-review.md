# Independent review of the joint simplex denominator

## Decision and exact scope

Accept the new denominator and coefficient-height certificates for the original five-loop twistor reconstruction. The proof applies to the complete bare numerator at the original integer sources. It retains every coefficient in the complete interpolation support. It does not establish an uncomputed case, a higher-current denominator, or a score increase by itself.

The independent review read the source and the established series-coordinate derivation. A separate read-only run of `denominator_controls.py` reproduced `denominator_controls.json` exactly: 12,460 bounded monomial moments, 1,188,012 coefficients of five complete earlier polynomials, ten original grounded-Laplacian density comparisons, and rejection of all three altered certificates.

## Degree and integrality proof

The original Kirchhoff polynomial depends only on the sum of the edge resistances along each maximal chain. It is independent of every internal chain fraction. Eliminating the constant source columns leaves a current determinant of size equal to the number of chains minus one. Its remaining columns are affine in all fractions together. The total fraction degree is consequently at most nine for this census. Multiplication by the original Kirchhoff power and the series-coordinate Jacobian does not change that fraction degree.

Independently, the original cycle-column rank bound gives degree at most four on each complete chain. Eliminating the last barycentric coordinate is an integer affine substitution, preserving this bound and integrality. The original Kirchhoff numerator has integer coefficients for integer sources: its rational-current determinant is divided only by monic polynomial factors whose divisibility is proved in the series derivation. The linear-minor implementation may exhibit a rational prefactor, but its complete polynomial is this same integer numerator; the prefactor is not an additional unaccounted denominator.

The denominator enumerates every monomial with joint degree at most nine and each simplex-block degree at most four. The exact factorial simplex moment proves coefficientwise denominator clearing. This argument is over the original integer polynomial before conductance interpolation. The conductance transformation reverses coefficient exponents without dividing coefficients. Thus the same denominator clears the full polynomial reconstructed by `complete.py`.

## Separate prime-valuation check

Besides replaying the independently implemented repeated beta integration, this review computed the common denominators by maximizing prime valuations separately. For each block and each total degree from zero through four, all exponent partitions are included. A dynamic program combines the block degrees with total at most nine. The largest factorial is six factorial in the four census patterns, so only the primes two, three and five occur.

| Positive simplex dimensions | Exponent of 2 | Exponent of 3 | Exponent of 5 | Complete denominator |
|---|---:|---:|---:|---:|
| 1,1,1,1,1,1 | 7 | 4 | 2 | 259200 |
| 2,1,1,1,1 | 8 | 5 | 2 | 1555200 |
| 2,2,1,1 | 9 | 5 | 2 | 3110400 |
| 2,2,2 | 9 | 5 | 3 | 15552000 |

These independent prime maxima reproduce every new denominator. They also show that each denominator is the least common multiple for the stated complete degree domain, not a guessed divisor from sampled polynomial values.

## Unimodular bound and strict reconstruction

The integer row and column transformations are checked to have determinant one or minus one. Every coefficient of the transformed linear matrix is reconstructed from the original matrix and checked. The adjusted prefactor contains both determinant signs. On the unit polydisc in core resistances and the real fraction simplices, each matrix entry is bounded by the sum, over chains, of its largest absolute edge coefficient. The row and column Hadamard products give two valid squared determinant bounds; their minimum remains a valid bound.

The simplex volumes and the complete rational prefactor are retained. Substituting the smaller proved moment denominator changes only the scaling of the integer coefficient bound. The implementation takes the exact integer ceiling of the square root using integer arithmetic. Its inequality is strict where required: the accepted prime product must exceed twice the bound before centered reconstruction is accepted.

The updated certificate embeds all previous denominator and height fields. Verification first restores and rechecks the earlier certificate against the original graph, sources and matrix. It then recomputes the entire joint-moment certificate and improved bound. Altering the denominator, the bound, or the complete moment digest is therefore rejected. Existing certificates without the new fields continue to use their original verification path.

`complete.py` reconstructs every entry of its full lower interpolation set, checks the exact homogeneous support, and rejects a coefficient outside the proved height. Its inherited inspection retains the original rational fibre checks, density comparisons and final scalar-period sum. No stable-digit criterion replaces the proved stopping bound.

## Reviewed files

| File | SHA256 |
|---|---|
| `explore/circuit-general/twistor-completion/joint_denominator.py` | `f782308f07baa2fcfe6497129637ad95d012a00fb1557d7a10070d5faf4cff16` |
| `explore/circuit-general/twistor-completion/denominator_proof.md` | `d7ea9706bd6fab964675e8320ea7452bee4b330527b173e2ad880bb6969a5682` |
| `explore/circuit-general/twistor-completion/denominator_controls.py` | `9930f3fe2702cbe59b5ec7c67d5977aff9080e9d76fb1cfaa227cc95d54f7087` |
| `explore/circuit-general/twistor-completion/denominator_controls.json` | `4dd62f5971537e14f5dcac91d5bee98600689fc57065c9ee9a93991ecb5ff4da` |
| `explore/circuit-general/twistor-completion/unimodular_height.py` | `147d827c6faa83c3bf1ae56ad22ede3d7612d97a5b2f1c14293b3bda651dfb84` |
| `explore/circuit-general/twistor-completion/complete.py` | `e02a156cd0a52b8bc4f1eca959f5f5fe1c1ff04e178cc8b51cf02f638aedfaef` |
