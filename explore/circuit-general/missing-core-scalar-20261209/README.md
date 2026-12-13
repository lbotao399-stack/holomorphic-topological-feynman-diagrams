# Four-loop scalar cuts for the unresolved five-loop kernels

The [subsequent three-star calculation](../three-stars/README.md) integrates the complete kernels of graphs 57, 61 and 65, including the graph 65 numerator below. The status in the remainder of this report describes the earlier calculation.

This directory adds a working four-loop dimension-transport backend and an
exact, independently checked denominator-level-seven scalar period. It also
contains the entire original fixed-source polynomial of historical complex
two-dimensional graph 65, reconstructed with a strict coefficient bound.

**No complete original kernel is claimed here.** The eleven unresolved original
complex-two-dimensional five-loop kernels remain unresolved. A scalar period,
a reduced master vector, and an integrated series fibre do not constitute a
complete original kernel.

## Exact scalar result

The edge order of the five-loop zigzag core is

```text
(0,1), (0,2), (0,3), (0,4), (1,2),
(1,3), (1,5), (2,4), (3,5), (4,5).
```

In the repository's scalar-period convention,

\[
\begin{aligned}
I_7(Z_5;4,3,3,4,3,4,3,3,4,4)
={}&\frac{109885461859}{1385683200}
-\frac{687732763}{997920}\zeta(3)\\
&-\frac{11385931}{18480}\zeta(5)
+\frac{550599}{400}\zeta(7).
\end{aligned}
\]

The exact four-loop reduction took 51.30 seconds. Five rational dimension
shifts and the final finite-part extraction took 3.72 seconds. An independent
sequential graphical-function integration took 237.15 seconds and returned
the same four rational coefficients. The graphical calculation uses the
existing `graphical/seq.py` engine and shares neither integration-by-parts
relations nor the master expansion with FORCER.

The lower-level control is also exact:

\[
I_3(Z_5;1,1,1,1,2,2,1,2,2,2)
=\frac{25}{6}-\frac{73}{2}\zeta(3)
-\frac{65}{2}\zeta(5)+\frac{147}{2}\zeta(7).
\]

Its reference is the previously independently checked
`fiveloop/tables/Z5_q3.json` table. `z5_reduction.json` records both complete
master vectors, the ordinary basis, all Gram-inserted basis rows, ordered
edges, the cut, and toolchain hashes. The two short period receipts record
the evaluated result and independent graphical control.

## Why the dimension transport is exact

The scalar period uses the existing parameters `q` and `alpha` and the
Kirchhoff polynomial `U`:

\[
I_q(G;\alpha)=\int_{\Delta}
\frac{\prod_e t_e^{\alpha_e-1}}{U(t)^q}\,\Omega,
\qquad \sum_e\alpha_e=5q.
\]

Cut the first edge and put the squared external momentum equal to one. The
cut graph has four independent loop momenta. Integrating the cut Schwinger
parameter with the beta integral gives the normalization used by the code:

\[
I_q(G;\alpha)
=\frac{\prod_e\Gamma(\alpha_e)}{\Gamma(q)}
\int\prod_{r=1}^{4}\frac{d^{2q}p_r}{\pi^q}
\prod_{e\ne0}(p_e^2)^{-\alpha_e}.
\]

All proper edge-face convergence inequalities are checked before this
identity is applied to an original scalar period. Intermediate ordinary
integrals and master coefficients are meromorphic functions of the dimensional
regulator; they need not be individually convergent.

Wick contraction of the complete five-by-five Gram determinant, with the
external squared momentum equal to one, gives the Gaussian expectation

\[
\frac{(d-1)(d-2)(d-3)(d-4)}{16\det M},
\]

where `M` is the four-loop Schwinger quadratic form. Adding a multiple of
the external vector to any loop vector leaves this full Gram determinant
unchanged. Increasing the dimension by two multiplies the normalized
Gaussian integral by `1 / det M`. Therefore

\[
\int\prod_{r=1}^{4}\frac{d^{d+2}p_r}{\pi^{(d+2)/2}}\,f
=\frac{16}{(d-1)(d-2)(d-3)(d-4)}
\int\prod_{r=1}^{4}\frac{d^dp_r}{\pi^{d/2}}\,
\det\operatorname{Gram}(Q,p_1,p_2,p_3,p_4)\,f.
\]

This is first an identity of convergent Schwinger-Gaussian integrals and then
an identity of their meromorphic continuations. The determinant is expanded
as all 120 signed permutations. The chosen loop momenta are chords of a
verified spanning tree.

For each cut, the program reduces all unit-power pinches and selects an
ordinary basis. A finite-field rank calculation only selects candidates;
an exact rational-function inverse proves independence. The zigzag cut has
six masters. All six Gram-inserted basis integrals reduce within this same
space, so a dimension step is a finite rational matrix operation. The graph
65 added-edge cut similarly has five masters, but that closure alone does
not evaluate its original kernel.

At a dimension step from `4 + 2j - 2 ep` to `4 + 2(j - 1) - 2 ep`, ordinary
basis coefficients are evaluated at `ep - j`, and Gram-inserted coefficients
at `ep - (j - 1)`. The final step contains the factor

\[
\frac{16}{(3-2\epsilon)(2-2\epsilon)(1-2\epsilon)(-2\epsilon)}.
\]

No step substitutes zero for the regulator. No intermediate Laurent
truncation occurs. After the last step, the complete ordinary combination
is reduced again and only then expanded by FORCER. Its
`msbarexpand=4,keepzeta2` option retains the finite term of a four-loop
integral, after exact rational reduction. Both checked complete master
vectors have coefficient pole order three. The finite answer is accepted
only after all negative regulator powers cancel and all functions, unknown
symbols, and unavailable-master `ALARM` placeholders are absent.
The backend additionally rejects combined coefficient pole orders greater
than five; it does not silently extrapolate the available master expansions.

Expanding the ordinary basis before combining coefficients would request
spurious extra orders: the level-three example has ordinary-coordinate
pole order six even though its combined master pole order is three.
The implementation therefore combines the complete vector first.

## Original graph 65: complete numerator, open scalar contraction

The original graph and all historical balanced sources are retained in
`case_065_polynomial.json.gz`. The polynomial is reconstructed on 431,300
reciprocal interpolation nodes, with 231,639 nonzero coefficients.
The coefficient height bound has 86 bits. The three distinct primes

```text
2147483647, 2147483629, 2147483587
```

give a 93-bit modulus strictly larger than twice the proved coefficient
bound. Reconstruction took 11.91 seconds. Its 12 scalar core automorphisms
combine the numerator into 19,979 nonzero period orbits. None of those
orbits is omitted.

Two independent rational simplex rules, each with 13 nodes, agree with the
complete reconstructed polynomial:

| Core conductances | Reciprocal numerator |
|---|---:|
| `1,1,1,1,1,1,1,1,1,1` | `-15901502040` |
| `1,2,3,1,2,3,1,2,3,1` | `401535778876016/3` |

The checks also compare the linear current minor against the independently
implemented grounded-Laplacian density at two original positive resistance
vectors. `case_065_checks.json` records these exact equalities.

Bounded high-power scalar benchmarks for this numerator timed out at 180
seconds for both the added-edge cut and a cut retaining its triangles.
The full 19,979-orbit aggregate on the added-edge cut also reached the
180-second limit, during FORCER's `diamondS-Md384-1` stage, with no evaluated
kernel produced. `case_065_scalar_attempt.json` records the timeout and
the hashes of the exact full input and runtime log.
`original.py --integrate` supports an aggregate reduction of the entire
original numerator and only writes a completed-kernel record after the
full reduction, dimension transport, and regulator cancellation succeed.
A timeout produces no completed-kernel record.

## Original graph 49 and the recursive scalar route

The original graph 49 now has its complete historical-source polynomial in
[`case_049_polynomial.json.gz`](case_049_polynomial.json.gz). All 453,858
interpolation slots are reconstructed with a strict 74-bit coefficient bound
and the same three distinct 31-bit primes. There are 175,671 nonzero integer
coefficients. Its two core automorphisms combine the full scalar contraction
into 133,557 orbits; no orbit is omitted. The denominator level is seven.

[`case_049_checks.json`](case_049_checks.json) independently integrates the
original chain fibre by the separate thirteen-node rational rule at two
conductance points. The reciprocal numerators are exactly

\[
-8998768152,\qquad -108305358573988.
\]

The conductance vectors are respectively `(1,1,1,1,1,1,1,1,1,1)` and
`(1,2,3,1,2,3,1,2,3,1)`. Original grounded-Laplacian density checks and
new original-sampler comparisons at each of the three reconstruction primes
also pass. [`case_065_extended_checks.json`](case_065_extended_checks.json)
applies these additional modular and support checks to the unchanged graph
65 archive. Neither polynomial is an evaluated kernel.

[`complete_cases.py`](complete_cases.py) retains the eleven original graph
indices, all historical source components, the strict coefficient certificate
and every scalar orbit. It supports the original FORCER choices
`DIAMONDSMETHOD=1` and `TRIANGLESMETHOD=1`. Their recursive rules sort after
each recurrence step, allowing equal intermediate terms to combine before
the next step. Default options in `four_loop.py` remain unchanged.

The pinned FORCER revision contains a one-line error in `triangleS1`: its
loop flag is named by the `doloop` macro, but its final preprocessor test
uses the unrelated bare dollar variable. The exact correction is retained
as [`forcer-triangleS1.patch`](forcer-triangleS1.patch). It changes only
that variable reference, without changing an integration-by-parts identity.
Apply it to a separate copy of the pinned dependency:

```sh
git -C /absolute/path/to/forcer-recursive apply /absolute/path/to/forcer-triangleS1.patch
```

[`verify_recursive.py`](verify_recursive.py) reverses precisely that one
line in memory and verifies that the recovered source hash is the original
pinned hash. It then rediscovers all six ordinary basis rows and every Gram
insertion, reduces both complete reference scalar numerators afresh, and
compares their entire rational master vectors with the original default
reduction. Both vectors agree before any dimension transport or Laurent
expansion. The exact level-three and level-seven values above are then
reproduced, including complete cancellation of all regulator poles.
[`recursive_verification.json`](recursive_verification.json) and its
[successful replay log](recursive_verification.log) record these checks.

```sh
python explore/circuit-general/missing-core-scalar-20261209/verify_recursive.py \
  --form /absolute/path/to/form \
  --forcer /absolute/path/to/forcer-recursive
```

This verifies the recursive implementation. A complete original kernel still
requires its full scalar reduction and finite evaluation to finish.

The graph-65 added-edge cut has five masters, whereas the zigzag control
above has six. [`verify_nonplanar.py`](verify_nonplanar.py) therefore also
calibrates this different complete master space against all eighteen
archived level-three periods of `K33+e`. It rediscovers the ordinary basis
and every Gram insertion, then independently reduces and transports each
period. Every complete value agrees with the earlier regulator-free
period table. The unit-power level-two control also gives exactly

\[
I_2(K_{3,3}+e;1,1,1,1,1,1,1,1,1,1)=36\zeta(3)^2.
\]

The complete five-master basis, all eighteen results and source hashes are
in [`nonplanar_verification.json`](nonplanar_verification.json), with the
[successful replay log](nonplanar_verification.log). This validates the
scalar family and dimension-transport normalization used in the original
graph-65 calculation; it does not evaluate its level-seven numerator.

## Complete rational batching and recoverable reductions

[`batch_scalar.py`](batch_scalar.py) partitions the entire ordered scalar
orbit list into consecutive disjoint batches. Every completed batch stores
its full rational master vector, before any Laurent expansion. The vectors
are added as exact rational functions, and dimension transport and finite
evaluation occur only after every original orbit has been included. A
partial checkpoint never writes a completed-kernel value.

The fresh [`verify_batches.py`](verify_batches.py) calculation includes all
74 scalar periods of the independently checked level-three zigzag table.
Seven batches and the complete unsplit reduction give identical rational
master vectors. Their finite value is

\[
-\frac{27}{2}\zeta(3)^2+\frac{1229}{3}\zeta(3)
+\frac{1000}{3}\zeta(5)-\frac{12495}{16}\zeta(7)-\frac{92}{3}.
\]

The reference-table combination gives the same value independently. The
combined master coefficients have pole order three. The exact output and
source hashes are in [`batch_verification.json`](batch_verification.json).
An independent replay also checks partial completion, zero-new-batch
recovery, rejection of a changed denominator, and regeneration of an
intentionally corrupted cached output.

[`batch-form.set`](batch-form.set) reduces the in-memory sorting, scratch
and hide buffers. FORM's external sorting remains exact. No polynomial
degree, rational-function degree, regulator order or term-size cutoff is
introduced. The setup file is hashed with every result and a different
setup in the same work directory is rejected.

[`resume_scalar.py`](resume_scalar.py) additionally enables native FORM
checkpoints at completed modules, with a minimum interval of sixty
seconds. A long individual module can therefore run for longer than sixty
seconds between saves. Restart the identical command and work directory
to resume with FORM's `-R` option. Recovery requires the same generated
FORM input, executable, FORCER source tree, setup and Python drivers.
Successful completion removes the native recovery files and writes the
ordinary hash-bound result manifest. The
[official FORM checkpoint specification](https://form-dev.github.io/form-docs/stable/manual/)
describes this module-level recovery mechanism.

An independent calculation reran all 74 reference periods through this
driver. A separate actual FORM process was killed after writing a native
checkpoint, recovered with unchanged input, and reproduced its complete
uninterrupted polynomial byte-for-byte. Five incompatible recovery
identities were rejected before execution. The
[batch review](../../../notes/reviews/2026-12-11-batch-scalar-independent-review.md)
and [native-recovery review](../../../notes/reviews/2026-12-11-native-checkpoint-independent-review.md)
retain the fresh checks. These implementation checks add no original
kernel value or score.

For example, the complete graph-65 aggregate can be run as one batch:

```sh
python explore/circuit-general/missing-core-scalar-20261209/resume_scalar.py \
  --index 65 \
  --polynomial /absolute/path/to/case_065_polynomial.json.gz \
  --form /absolute/path/to/form \
  --forcer /absolute/path/to/forcer-recursive \
  --workdir /absolute/path/to/scalar65-full-checkpoint \
  --cut 8 --batch-size 19979 --timeout 3600
```

The run retains all 19,979 orbits. A timeout retains any successfully saved
native module but supplies no completed integral.

## Reproduction

The tested external dependencies are
[FORM 5.0.2](https://github.com/form-dev/form/releases/tag/v5.0.2) and
[FORCER revision 68a30bfb2aec3672a2f674ca8666bfc970105e24](https://github.com/benruijl/forcer/tree/68a30bfb2aec3672a2f674ca8666bfc970105e24).
The official Linux FORM archive has SHA-256
`93436bd74a5fda1cbb7149d73c3d49812ee35f2eb8e4774ad4167a972405ac96`.
FORCER documents its algorithm in
[Ruijl, Ueda and Vermaseren, arXiv:1704.06650](https://arxiv.org/abs/1704.06650)
and attributes its master expansions to
[Lee, Smirnov and Smirnov, arXiv:1108.0732](https://arxiv.org/abs/1108.0732).
No external executable or dependency checkout is committed here.

From the repository root, with the two paths replaced by installed locations:

```bash
python explore/circuit-general/missing-core-scalar-20261209/verify.py \
  --form /absolute/path/to/form \
  --forcer /absolute/path/to/forcer
```

This rediscovers the basis and every Gram insertion, repeats the level-three
scalar reduction, and transports both complete master vectors. Add
`--full-reduction` to repeat the level-seven scalar reduction and
`--graphical` to repeat its independent graphical-function integral.
All durable FORM caches are bound to the executable hash, the complete
FORCER source hash, the generated input hash, and the result hash.

Reconstruct and check the entire original graph 65 polynomial:

```bash
python explore/circuit-general/missing-core-scalar-20261209/original.py \
  --reconstruct --threads 2 --checkpoint /absolute/path/to/checkpoints
```

The optional full scalar attempt is explicit and bounded:

```bash
python explore/circuit-general/missing-core-scalar-20261209/original.py \
  --integrate --cut 8 --timeout 180 \
  --form /absolute/path/to/form \
  --forcer /absolute/path/to/forcer \
  --workdir /absolute/path/to/scalar-work
```

## Negative diagnostics

`diagnostics.json` records exact nonzero original numerators at a zero of
their Kirchhoff polynomial, for all eleven unresolved complex
two-dimensional historical kernels. Thus no numerator in this set has a
global Kirchhoff factor that would directly lower its denominator power.
Their graph-automorphism averages are also nonzero at the recorded positive
integer resistance vector. Neither observation determines a full integral;
both only rule out the corresponding shortcuts.
