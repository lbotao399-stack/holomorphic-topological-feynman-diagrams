# Complete original five-loop twistor kernels

This directory evaluates the remaining historical twistor graphs with their
original balanced integer sources, orientation and normalization. The initial
555-graph census has 136 evaluated or identically zero entries. Its remaining
419 entries consist of 118 `K4`, 185 `W4` and 116 `W5` reductions. The files in
`cases/` contain newly completed entries; the calculation writes a case only
after rational chain-fibre checks at two distinct conductance points and the
original density and scalar-period checks have passed. The rational fibre
routine is independent of the finite-field reconstruction; the two points use
that same rational routine.

## First insertions

The [first-current calculation](first/README.md) gives the full signed
tensors on all 121 nonzero tetrahedral graphs of class R1.
Together with the class B and identically vanishing cases this
covers all 159 tetrahedral graphs. The [independent integration](../../../notes/reviews/2026-12-13-twistor-first.md)
uses the original grounded currents, then two cuts. The
[common edge sets](first/uniform.md) and [independent review](../../../notes/reviews/2026-12-13-disjoint-121.md)
give both channels on a single set of three edges in every
nonzero rational direction and a single set of eight at every
positive length. The [recovery theorem](first/recovery.md) and
[integer version](../../../notes/reviews/2026-12-13-recovery-lattice.md)
apply to the full list of 555 graphs.
The [first eight four- and five-spoke tensors](first/wheels.md)
use a [separate planar dual integration](../../../notes/reviews/2026-12-13-twistor-wheels.md)
and a [sharp grid rule](../../../notes/reviews/2026-12-13-split-rule.md).

## Historical coverage

The [verified census](census.json) covers **555 of 555** original
values. The [CSV](kernels.csv) lists the rational coefficients of
$1,\zeta(3),\zeta(5),\zeta(7)$. The [full table](kernels.json)
also gives the ordered edges, balanced sources and individual certificates.

| Family | Previously known | Additional evaluations | Total |
|---|---:|---:|---:|
| Series-parallel | 85 | 0 | 85 |
| Tetrahedron | 41 | 118 | 159 |
| Four-spoke wheel | 6 | 185 | 191 |
| Five-spoke wheel | 4 | 116 | 120 |
| Total | 136 | 419 | 555 |

The [sign certificates](separation.md) give 252 positive and 281
negative integrals, with all 533 absolute values distinct. The other
22 have zero density. The [independent review](../../../notes/reviews/2026-12-13-historical.md)
derives both orders separately and certifies exactly 926,849,433
nonsingular four-row coefficient matrices at the historical sources.

Changing one balanced pair of entries on each of the 22 zero graphs
makes [every value nonzero](generic/README.md). This separate source
assignment gives [1,059,721,980 four-graph sets](generic/minors.md)
spanning the entire four-period space, including at every fixed
insertion order as the edge words vary. All 22 historical zeros
remain zero in the original table.

The [polynomial transfer theorem](transfer.md) reduces 161 of the 555
period bounds with any number of original currents on the allowed support.
A [single physical dipole](dipole/README.md) on graph 435 attains the full
five-spoke span even at each fixed current order.

## Exact arithmetic

`VectorSampler` applies the original `CoreSampler` formulas to eight independent
finite-field matrices at once. Its integer instructions retain the full
products. For a modulus `p = 2^31 - c`, with `1 <= c <= 32767`, every multiplication
of residues is reduced by the two identities

\[
v\longmapsto (v\bmod 2^{31})+c\lfloor v/2^{31}\rfloor.
\]

Both folds preserve the residue. After the second fold the result is below
`2p`, so one conditional subtraction completes reduction. Each multiplication
operand is below `2^31`; the unsigned 32-by-32 instruction produces its entire
64-bit product. The two fold multipliers satisfy the same operand bound.

Every determinant lane has its own row pivots and sign. Singular lanes return
zero; singular cycle-Gram matrices are rejected before interpolation. Batched
inversion multiplies only nonzero pivots, with a dummy unit in a singular lane.
Unused lanes have zero integration weight. The full source vectors and
contracted current matrices are unchanged. The exact cubature reductions below
use subsets of the original nodes with independently verified signed weights.
Machines without the required integer instructions use scalar determinant
evaluation.

The complete established reciprocal lower set is interpolated at every prime.
Reconstruction stops only when the product of distinct accepted primes exceeds
twice the proved integer coefficient bound. Each reconstructed coefficient is
then unique. A stable residue at extra sample points is not used as a stopping
criterion.

## Total-degree cubature identities

After the original constant-column elimination, each current matrix is affine
in the six chain fractions and has size nine. Its determinant therefore has
total fraction degree at most nine. Each chain separately has degree at most
four. These two bounds permit exact smaller cubature rules.

For a higher-dimensional simplex, let `Q_0`, `Q_1`, `Q_2` be the repository's
existing Grundmann--Moeller rules of exact degrees one, three and five. Their
node sets are nested. Define `D_0=Q_0`, `D_1=Q_1-Q_0`, and `D_2=Q_2-Q_1`.
The difference `D_s` annihilates every block polynomial of degree below `2s`.
For an interval, use its midpoint as `Q_0`, the original three-point Gauss rule
as `Q_1`, and `D_1=Q_1-Q_0`. No second interval difference is necessary because
`Q_1` already integrates the complete chain polynomial.

Expand the original product rule into products of these differences. Every
term whose sum of levels is at least five annihilates every monomial of total
degree at most nine. Deleting exactly those terms and combining coincident
nodes is an exact identity for the full current determinant. The simplex
volumes remain part of the rational weights.

For six intervals there is a smaller symmetric rule. The three-point Gauss
nodes are the midpoint and its two displacements by half the square root of
`3/5`. Each noncentral coordinate has total Gauss mass `5/9`. If exactly `j`
coordinates are noncentral, distribute the following total weight equally over
all choices of coordinates and signs:

| Noncentral coordinates `j` | Number of nodes | Total orbit weight |
|---:|---:|---:|
| 0 | 1 | `-1184/6561` |
| 1 | 12 | `680/729` |
| 2 | 60 | `-1000/729` |
| 3 | 160 | `10000/6561` |
| 6 | 64 | `625/6561` |

For each `k=0,1,2,3,4`, these weights satisfy exactly

\[
 \sum_j w_j\frac{\binom{j}{k}}{\binom{6}{k}}
   =\left(\frac59\right)^k.
\]

Odd centered monomials vanish by sign symmetry. Every remaining monomial of
total degree at most nine involves at most four noncentral coordinates, so
the five displayed identities reproduce all its original tensor-rule moments.

| Chain-simplex dimensions | Original nodes | Reduced nodes |
|---|---:|---:|
| `1,1,1,1,1,1` | 729 | 297 |
| `2,1,1,1,1` | 810 | 474 |
| `2,2,1,1` | 900 | 468 |
| `2,2,2` | 1000 | 460 |

`cubature_controls.json` records every monomial moment in these complete bounded
polynomial spaces at three splitting primes, exact rational orbit identities,
and the full independent graph-83 coefficient dictionary. Omitting the dense
six-coordinate orbit fails the fourth mixed moment. The original 555-graph
scalar comparison and graph-58 full-polynomial control also exercise the new
mixed-simplex rules.

## Smaller proved coefficient bounds

`unimodular_height.py` retains the original 24-by-24 linear current minor.
It chooses integer row and column bases and verifies their determinants are
units. If the original minor is `M` and its prefactor is `a`, the transformed
minor and prefactor are

\[
M'=LMR,\qquad a'=\det(L)\det(R)a,
\qquad a'\det M'=a\det M.
\]

The identity is checked coefficient by coefficient for every original edge
variable. All basis matrices and both determinant signs are archived. The
choice of a reduced basis affects the size of a bound, not its validity.

On each original series chain, put `t_e = R_c x_e`, with `|R_c|=1`,
`x_e >= 0` and the sum of its `x_e` equal to one. If `m_ije` is the coefficient
of `t_e` in `M'`, an entry has the rigorous bound

\[
 B_{ij}=\sum_c\max_{e\in c}|m_{ije}|.
\]

The smaller of the row and column Hadamard bounds gives

\[
 |\det M'|^2\leq
 \min\left\{\prod_i\sum_j B_{ij}^2,
              \prod_j\sum_i B_{ij}^2\right\}.
\]

Multiplying by the exact prefactor and simplex volume, followed by the
multivariate Cauchy coefficient inequality, bounds every coefficient of the
complete reciprocal polynomial. The existing exact simplex moment denominator
turns this into the integer bound used for reconstruction. Integer square roots
and an exact final ceiling are used throughout. No floating-point bound or
source substitution enters this certificate.

The archived full-polynomial controls give:

| Historical graph | Original bound bits | Reduced bound bits | Original primes | Reduced primes |
|---:|---:|---:|---:|---:|
| 56 | 107 | 82 | 4 | 3 |
| 58 | 92 | 76 | 3 | 3 |
| 83 | 115 | 85 | 4 | 3 |
| 245 | 104 | 81 | 4 | 3 |
| 437 | 125 | 99 | 5 | 4 |

## Joint fraction-degree denominator

The optional `--total-degree-denominator` certificate uses the same total
fraction-degree bound of nine and degree-four bound on each chain simplex.
After the last barycentric coordinate of each simplex is eliminated, the
original numerator still has integer coefficients. The exact least common
multiple of every allowed product moment therefore clears the complete
integrated polynomial.

| Positive simplex dimensions | Original product denominator | Joint denominator |
|---|---:|---:|
| 1,1,1,1,1,1 | 46656000000 | 259200 |
| 2,1,1,1,1 | 4665600000 | 1555200 |
| 2,2,1,1 | 466560000 | 3110400 |
| 2,2,2 | 46656000 | 15552000 |

The original Hadamard bound is recomputed with this denominator using exact
integer square roots and ceiling. The strict reconstruction criterion is
unchanged. Earlier certificates are accepted unchanged; the new schema
retains every earlier denominator and height field for independent replay.

[`denominator_proof.md`](denominator_proof.md) gives the argument.
[`denominator_controls.json`](denominator_controls.json) independently
enumerates all 12460 allowed monomials using recursive beta integrals,
checks all 1188012 coefficient slots in five complete older polynomials,
and checks ten original grounded-Laplacian numerators. Altered denominator,
bound and moment-digest certificates are rejected. The same controls have
a nonwriting replay in [`denominator_controls.log`](denominator_controls.log).

## Independent controls

`controls.json` records 16,580 vector products compared with unrestricted Python
integer remainders, and 1,206 independently evaluated integer determinants of
sizes 1, 2, 3, 5, 9 and 11. The determinants include independent lane
permutations, zero rows, repeated rows, zero initial pivots and padding.

All 555 historical graphs are compared with the original scalar sampler at
three complete-source points and three primes: 4,995 independent residues.
Zero conductances and a singular cycle-Gram matrix are explicitly rejected by
both implementations. The complete 174,684 coefficient slots of graph 58 are
also reconstructed and equal its previously archived integer polynomial.

`height_controls.json` checks the original minor identity, the full independent
small coefficient dictionaries for integer and rational sources, and every
coefficient in the five historical dictionaries listed above. Nonunimodular
bases and altered coefficient bounds are rejected. Dependent constant columns
give the exact zero numerator.

Each new case additionally records:

- The full original graph and balanced sources.
- Every reconstructed integer coefficient, compressed without a timestamp.
- The strict height certificate, accepted primes and coefficient checksum.
- Fresh homogeneous evaluations using the independent scalar sampler.
- Two rational chain-fibre checks at distinct conductances, using a routine
  independent of the modular reconstruction.
- Two original grounded-Laplacian density checks.
- Up to 31 independent original scalar-period evaluations.
- The exact rational coefficients of the final zeta channels.

## Complete mathematical replay

For the 419 additions the [read-only replay](replay_all.py) checks the
archived polynomials, rational fibres, original densities and the
scalar contractions. Three workers ran the case checks. After matching
their implementation and input hashes, the merged [receipt](full_replay.json)
passed a second validation of all hashes and coverage. All 419 case
receipts agreed, including 136,306,463 integer slots
and 12,694,037 nonzero scalar terms. The replay reads
the reconstructed integers and does not rerun the modular interpolation.

An [independent scalar implementation](../../../notes/reviews/verify_20261213_scalar.py)
also reconstructs the original sources and chains, decodes the
reciprocal support by vertex partitions, integrates all nonzero terms
and checks all four rational coefficients.
[Scalar receipt](../../../notes/reviews/2026-12-13-scalar.json).
The [four-spoke verification](../../../notes/reviews/2026-12-13-w4-review.md)
additionally covers the earlier four-spoke values and two independent
grid reconstructions. The [350](replay_checkpoint_350.json) and
[412](replay_checkpoint_412.json) checkpoints document earlier partial runs.

Run the following from the repository root. The first command replays
all 419 additions serially.

~~~sh
python explore/circuit-general/twistor-completion/replay_all.py
python explore/circuit-general/twistor-completion/census.py
python explore/circuit-general/twistor-completion/table.py
python explore/circuit-general/twistor-completion/separation.py
python notes/reviews/verify_20261213_scalar.py | diff - notes/reviews/2026-12-13-scalar.json
python notes/reviews/verify_20261213_historical.py
~~~

## Reconstruction and controls

Run from the repository root with Python, NumPy, SymPy, NetworkX,
`python-flint` and a C++17 compiler. The accelerated implementation additionally
uses OpenMP and AVX-512 integer instructions; the mathematical calculation has
scalar evaluation. `controls.py` specifically tests AVX-512 instructions and
requires that instruction set. The pinned Python dependencies are listed in
`requirements.txt`.

```bash
python explore/circuit-general/twistor-completion/controls.py
python explore/circuit-general/twistor-completion/height_controls.py
python explore/circuit-general/twistor-completion/cubature_controls.py
python explore/circuit-general/twistor-completion/denominator_controls.py
python explore/circuit-general/twistor-completion/complete.py --family K4
```

The last command checks every archived entry of the requested family.
The [geometric interpolation driver](complete_geometric.py) fills
missing cases in a working copy and skips completed files.

~~~sh
python explore/circuit-general/twistor-completion/complete_geometric.py --family all --threads 5
~~~

The following alternative also retains checked prime checkpoints.

```bash
python explore/circuit-general/twistor-completion/complete.py --family all --recompute --resume --threads 6 --total-degree-denominator
```

`--resume` skips completed case files. Without it, reconstruction reuses only
prime checkpoints whose graph/source fingerprint and checksum agree. A case
file is written atomically after all mathematical checks succeed.

After completing a run, `census.py --write` writes the exact coverage manifest;
`census.py` verifies it. This separately checks original source identities,
every full coefficient checksum, the independently recomputed integer basis
certificate and all strict reconstruction bounds.

`table.py --write` combines the new values with the 136 previously evaluated
or identically zero kernels. It writes `kernels.json`, containing every original
graph, full balanced source and certificate link, and `kernels.csv`, containing
the four exact rational coefficients of `1`, `zeta(3)`, `zeta(5)` and `zeta(7)`.
The script refuses to write an incomplete 555-row table. `table.py` checks the
completed table against all individual records; `table.py --check-previous`
independently verifies that every previously credited entry has an explicit
value record.
