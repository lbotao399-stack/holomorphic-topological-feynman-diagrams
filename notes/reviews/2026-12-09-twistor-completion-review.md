# Independent review of the exact twistor completion algorithms

Date: 2026-12-09. Reviewer: `independent_audit`.

## Decision and scope

The new arithmetic, cubature reduction and coefficient-bound algorithms are
accepted. All three archived control suites were independently rerun, without
`--write`, and returned exit status zero with exact agreement with their
receipts. The review found no mathematical error in these algorithms.

This is an algorithm and control review. It does not certify that all remaining
419 historical kernels have finished. A completed-family claim requires the
final per-case records and a fresh census audit. No score increment is awarded
by this review; completed-family credit remains conditional on that evidence.

The files reviewed are in
[`explore/circuit-general/twistor-completion/`](../../explore/circuit-general/twistor-completion/README.md).
The review also followed the implementations they call in
`twistor-linear-height`, `series-fibres`, and `code/htk`, including the exact
rational fibre integrator and its simplex rules.

## 1. Exact cubature reduction

The original series reduction contracts constant source columns. Its remaining
current matrix is affine in the chain fractions, with dimension equal to the
number of chains minus one. The new implementation passes that actual
dimension to `compressed_rule`; it does not infer the total degree from the
separate degree bound. The historical six-fraction geometry has matrix
dimension nine, and the existing chain bound is four for each chain.

For a simplex block the implementation uses the exact rules already present
in `htk.dirichlet`: `Q_0`, `Q_1`, `Q_2` have exact degrees one, three and five.
Their nodes are nested. Their weights include ordinary simplex volume. Thus
the differences `D_0=Q_0`, `D_1=Q_1-Q_0`, `D_2=Q_2-Q_1` annihilate block
polynomials of degree below twice their positive level. The interval block
uses the midpoint and the original three-node Gauss rule, with difference
weights `5/18, -5/9, 5/18`.

For any monomial surviving a product of differences, each block degree is at
least twice its chosen level. A product with level sum at least five therefore
annihilates every monomial of total degree at most nine. Expanding the original
tensor rule into its differences and deleting precisely those products is an
identity on the entire determinant polynomial space. `product_cubature.py`
performs this expansion over exact `Fraction` values, combines coincident
nodes, and checks the original tensor geometry before the sampler uses the
result. Lower-dimensional volumes are retained in every difference.

For six interval blocks the further orbit reduction is also exact. The total
weights, indexed by the number of noncentral coordinates, are

| Noncentral coordinates | Nodes | Total weight |
|---:|---:|---:|
| 0 | 1 | `-1184/6561` |
| 1 | 12 | `680/729` |
| 2 | 60 | `-1000/729` |
| 3 | 160 | `10000/6561` |
| 6 | 64 | `625/6561` |

They solve, exactly, the five displayed binomial moment identities in the
README. Odd centered moments vanish by sign symmetry. A nonzero even centered
monomial of total degree at most nine has at most four noncentral coordinates.
For a fixed such support, every noncentral displacement has the same squared
value, `3/20`; matching the support probabilities therefore also matches
higher even powers on that support. This proves the claimed reduction from
729 to 297 nodes. Merely dropping the dense orbit would not give this rule.

The independently rerun complete moment checks were:

| Simplex dimensions | Tensor nodes | Reduced nodes | Monomials per prime |
|---|---:|---:|---:|
| `1,1,1,1,1,1` | 729 | 297 | 3,745 |
| `2,1,1,1,1` | 810 | 474 | 3,325 |
| `2,2,1,1` | 900 | 468 | 2,905 |
| `2,2,2` | 1,000 | 460 | 2,485 |

At three splitting primes this is
`3*(3745+3325+2905+2485)=37380` exact monomial residues. For simplex blocks,
the reference moments are the exact Dirichlet factorial formula, including
the volume. The tests cover the complete spaces with total degree at most
nine and separate block degree at most four, not a collection of random
monomials. All 51 rational orbit systems also passed. The negative control
which removes the six-coordinate orbit failed the fourth mixed moment as
required.

`VectorSampler` disables this compression for fraction-moment insertions and
checks the original cubature node count before replacing nodes and weights.
Its scalar fallback uses the same correctly updated node arrays. The full
graph-83 dictionary was freshly reconstructed during this replay and agreed
in all 174,684 coefficient slots with the earlier archive.

## 2. Integer arithmetic and determinants

The prime range used by the accelerated path is
`p=2^31-c`, `1 <= c <= 32767`; inputs are residues below `p`. Each initial
product is strictly below `2^62`, and `_mm512_mul_epu32` retains its full
unsigned product.

For the first fold of an initial product `v`,

\[
 (v\bmod 2^{31})+c\lfloor v/2^{31}\rfloor
 \leq (2^{31}-1)(c+1)<2^{31}(c+1).
\]

The high part entering the second fold is consequently at most `c`. The
second result is at most `2^31-1+c^2`. At the largest allowed value,

\[
 c^2+2c\leq32767\cdot32769=2^{30}-1<2^{31},
 \qquad 2^{31}-1+c^2<2(2^{31}-c)=2p.
\]

One conditional subtraction is sufficient. Both folds preserve the residue
because `2^31=p+c`. All fold multipliers fit in unsigned 32-bit operands and
all intermediate products fit in unsigned 64-bit words. Addition produces a
value below `2p`; subtraction uses unsigned wrap followed by the correctly
masked addition of `p`.

The determinant code was read independently of the arithmetic control
output. Each of the eight lanes chooses its own pivot row and determinant
sign. A missing pivot sets only that lane's determinant to zero. A dummy unit
replaces that pivot in the batched inversion, so the nonzero pivot product
can be inverted with Fermat's theorem and each actual pivot inverse recovered
by prefix multiplication. A singular lane remains zero through subsequent
steps. Swapping only the current row tails is legitimate after previous
columns have been eliminated. Padding has zero integration weight.

The scalar core solve rejects a singular cycle-Gram matrix before accepting
a sample. The Python wrapper checks prime splitting and nonzero conductances;
unsupported instruction sets or moduli use the established scalar path.

The independent replay compared 16,580 products with unrestricted Python
integer remainders, including the boundary `c=32767`. It compared 1,206 lane
determinants with exact integer determinants, at dimensions 1, 2, 3, 5, 9 and
11. Independent lane permutations, zero rows, repeated rows, initially zero
pivots and padding all passed. All 555 historical original-source graphs
also agreed with the scalar sampler at three points and three primes:
`555*3*3=4995` residues. Both samplers rejected the explicit singular-core
and zero-conductance controls.

## 3. Unimodular coefficient bound and strict reconstruction

The new bound starts with the original 24-by-24 linear current minor and its
algebraically fixed prefactor. Integer source scaling is performed before this
minor is formed. The prefactor is determined by the exact constant-column
elimination, not calibrated using sample values.

Every proposed integer row or column transformation is checked to have
determinant `1` or `-1`. The final transformed matrix is independently
reconstructed from the original edge coefficient matrices, coefficient by
coefficient. If `M'=LMR`, the archived prefactor is

\[
 a'=\det(L)\det(R)a,
 \qquad
 a'\det M'=(\det(L)\det(R))^2a\det M=a\det M.
\]

The sign convention is therefore correct for either determinant sign. The
absolute prefactor used in the coefficient bound is unaffected. The
certificate verifier recomputes both determinant signs and rejects changes
to the original source, normalization, denominator or coefficient matrices.

On `t_e=R_c x_e`, with `|R_c|=1`, nonnegative `x_e` and chain sum one, the
entry bound in the README follows from the triangle inequality:

\[
 |M'_{ij}|\leq\sum_c\max_{e\in c}|m_{ije}|=B_{ij}.
\]

The smaller of the row and column Hadamard bounds bounds the determinant.
Integration over the original simplices introduces precisely the reciprocal
of `prod((chain.length-1)!)`. The multivariate Cauchy coefficient inequality
then bounds every coefficient of the integrated resistance polynomial. The
reciprocal-variable monomial change preserves coefficient absolute values.
Multiplication by the established exact moment denominator gives the integer
bound used by reconstruction.

`modulus_certificate` computes the ceiling of the resulting square root with
integer division, `isqrt`, and a final exact squared comparison. Its validity
does not depend on the quality of the lattice reduction. Selecting the best
of finitely many verified bases can only lower a valid bound.

The height replay independently checked all small full-source reference
dictionaries for integer and rational sources, and every coefficient in the
five archived historical dictionaries:

| Graph | Original bound bits | New bound bits | Original required primes | New required primes |
|---:|---:|---:|---:|---:|
| 56 | 107 | 82 | 4 | 3 |
| 58 | 92 | 76 | 3 | 3 |
| 83 | 115 | 85 | 4 | 3 |
| 245 | 104 | 81 | 4 | 3 |
| 437 | 125 | 99 | 5 | 4 |

Nonunimodular and altered-bound certificates were rejected. Dependent
constant columns gave the exact zero numerator.

`complete.reconstruct` interpolates the complete established lower set. Its
Chinese remainder accumulation uses unrestricted Python integers. It stops
only after the product of accepted primes is strictly greater than twice
the proved integer coefficient bound, then checks all symmetric integer
representatives against that bound. Distinctness, primality, denominator
invertibility, coefficient support and the strict product inequality are
checked again by inspection. The NumPy residue multiplication has factors
below `2^31`, hence product below `2^62`.

Cached modular arrays are checked against the original graph/source/core-code
fingerprint, shape, type, residue range and byte checksum, and then against a
fresh homogeneous evaluation. A fresh scalar control is also required in
every reconstruction prime before a case record is committed. These sample
checks supplement the proved coefficient bound; they do not replace its
strict uniqueness inequality.

## 4. What is independent in the fibre controls

`series-fibres/run_core.py::replay_fibres` evaluates the original rational
fibre integral at two different core conductance vectors: all ones, and the
repeating sequence `1,2,3`. Both calls use `htk.fibres.integrate_fibre`.
That routine uses exact rational sparse simplex cubature of the complete
total-degree-nine polynomial, and exact rational `SeriesReduction.density`.
It does not use the finite-field three-point interval rules, the new vector
determinants, the compressed tensor subrule, or modular interpolation.

These are two independent checks of the finite-field reconstruction at
different points. They are not two mutually independent implementations of
the rational integrator. They share the established series-reduction
identity. The additional original grounded-Laplacian density controls check
source normalization against a different density implementation. The README
now states this distinction explicitly; the mathematical receipts required
no change.

The replay also checks the exact removal of the series-coordinate Jacobian
and the `U^(n+H)` and conductance factors before comparing with the
reconstructed reciprocal polynomial. The scalar-period controls exercise up
to 31 original period integrals per completed case. Those controls and the
full archived graph dictionaries support the implementation; this review
does not reprove the previously established scalar-period reduction library.

## 5. Independent replay receipts

The following commands were run sequentially, with the suites' one-CPU
samplers and without modifying their JSON receipts:

```bash
python explore/circuit-general/twistor-completion/height_controls.py
python explore/circuit-general/twistor-completion/cubature_controls.py
python explore/circuit-general/twistor-completion/controls.py
```

All exited with status zero. The last two commands freshly reconstructed
graphs 83 and 58 respectively, each in three primes, and reproduced all
174,684 slots of its previous integer dictionary. The exact values of graph
83 and graph 58, respectively, were

\[
 \frac{41039865431}{11110659840000}
       -\frac{203770369}{68584320000}\zeta(3),
\]

\[
 \frac{290848156241}{4938071040000}
       -\frac{37390357}{762048000}\zeta(3).
\]

These controls concern historical entries already credited; they are not new
family-completion credit. The receipt SHA-256 values at this review are:

| File | SHA-256 |
|---|---|
| `controls.json` | `5f937c723b12cd1fffaa02fd2d4b340d3e508b8194c589a34ae644c45a347a17` |
| `height_controls.json` | `ab79c75e4a458699ee3cbd79092f94921b92379ac642c695ee9bf6da0411a7f1` |
| `cubature_controls.json` | `054ef852917231163474442252c84899552b52b21289db26ce47a3828bc3be7a` |

The final census must separately account for all original 555 entries: 136
previously completed or identically zero, and the remaining 118 `K4`, 185
`W4`, 116 `W5` entries. The new census implementation rejects duplicated or
misidentified cases, changed full sources, incorrect coefficient checksums,
invalid bases, non-strict reconstruction bounds and unsupported coefficient
support. Its partial snapshot cannot establish final coverage. A claim of a
complete 555-row exact table must also pass the final table replay against
the individual original records.


## Root verification of the first completed family

The published checkpoint contains exactly120 new immutable cases: all118
remaining K4 cases and W4 cases244 and246. Root reran the complete census
integrity audit against a frozen directory containing exactly those cases;
its result agrees with every field of the archived120-case census.
The audit verifies original edges and full balanced sources, every exact
unimodular height certificate, all33,739,957 coefficient slots and their
checksums, all2,124,778 nonzero coefficients, prime validity, coefficient
bounds, strict reconstruction uniqueness, homogeneous support and the
absence of remaining scalar integrals.

Together with the earlier41 K4 values this closes159/159 K4 cases.
The whole historical census is256/555 complete at this checkpoint;
183 W4 and116 W5 values remain. These counts describe the frozen git
checkpoint, not later files produced by the continuing calculation.
The root replay log is `K4_root_audit.log` in the calculation directory.
The score remains91.0625; this family checkpoint receives no increment.
