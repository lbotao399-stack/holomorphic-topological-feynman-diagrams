# Paper I revision: scientific and manuscript verification

## What changed

The new Section 5 reconstructs a complete interacting three-dimensional
operator calculation from the original marked Gaussian forms. It includes
the six labelled graphs, the six original first-current integrals required
by the derivative insertion, all thirty original field-slot contractions,
the signs, the interaction factorial, the charge-one representation
coefficients and the absolute loop normalization. Exact dual-field counting
then excludes every higher order on the displayed operator.

The physical coefficient was already known in the repository's earlier
three-dimensional work. It is not claimed as a new coefficient or new
scientific credit. The substantive manuscript gain is a self-contained,
independently reconstructed physical assembly, completing the step from
geometric integration to a physical differential that was missing from
Paper I. The five-loop geometric forest is kept separate and is not claimed
to have acquired a theory-specific physical assembly.

## Direct mathematical checks

The new `explore/circuit-general/physical-assembly/verify.py` starts from
the original Gaussian edge forms and original field slots. The optional
comparison imports the earlier kernel tables only after this calculation.
The saved certificate is compared by default, rather than silently replaced.

The complete replay `--symbolic --compare` passed:

| Check | Exact outcome |
|---|---:|
| Arbitrary-time, arbitrary-source marked Gaussian identities | 30 |
| Complete source polynomials through second current order | 126 agreements |
| Original contraction records for the three displayed inputs | 12, 12, 6 |
| Full rational Wick coefficients | 2/3, -2/3, 1/6 |
| Coefficient on the displayed classical cocycle | 1/2 |
| Physical coefficient after normalization | hbar squared divided by 32 pi squared |
| Literal one-edge differential versus the stated tree derivation | 169 agreements |
| Classical square and classical/two-loop commutator on the declared finite inputs | 0 failures |

The 169 inputs are the entire set of nonzero polynomial jet monomials with
at most three letters and total derivative order at most two. These are
finite checks. The general descent identity is cited from the primary
higher-operation construction, while the all-order truncation on the one
displayed operator has its separate field-counting proof. The cohomology
non-exactness statement explicitly concerns classical Q0 cohomology; the
quantum image is Q-exact by definition.

The separate reviewer rederived the position/circuit factor `-1/(4 pi)`,
the half-integer beta-integral arguments, the interaction factorial, the
full contraction counts and the all-order truncation, and replayed the
complete command. The [independent review](../../../notes/reviews/2026-12-09-physical-assembly-review.md)
reports no scientific or normalization defect. Its README wording request
has been implemented.

## Proof, notation and provenance

The earlier terse factor count in Section 2.4 is expanded. The multiaffine
Kirchhoff polynomial is squarefree. At each irreducible factor its valuation
is one, so the localized matrix has corank one and its adjugate has rank
one modulo the factor. The two source blocks therefore become proportional;
row subtraction makes n rows divisible by that factor. Repeating over every
factor proves divisibility by U to the power n. The omitted-edge identity
then supplies the remaining edge factor. This is an algebraic proof,
separate from the finite checks.

The classical q=2 period now uses the already defined `I_2` notation;
`P` remains the numerator. Section 1.3 distinguishes published inputs,
prior repository calculations and the independent new assembly. Primary
source pinpoints and their exact scope are recorded in
[source-pinpoints.md](source-pinpoints.md).

## PDF and reproducibility

The portable `bash build.sh` uses standard TeX tools on PATH, runs the
necessary bibliography/reference passes and checks the page limit and logs.
The main PDF has 47 pages including references and appendices; the complete
five-loop coefficient supplement has 13 pages. Both have zero errors,
Overfull boxes, undefined references and multiply defined references.
The exact build record is [build.json](build.json).

Every main-PDF page was inspected in a rendered contact sheet. The new
graph diagram and normalization page were additionally inspected at full
page resolution. Text, formulas, figure labels and tables fit inside their
page areas, with the graph and derivative-current table beside the new
calculation. No clipping or missing symbols was found. The immutable PDF
hashes and inspected-page inventory are in [render-check.json](render-check.json).

## Scope of acceptance

This record is an internal revision receipt, not a replacement for author
approval or external referee review. It does not assign a new numerical
writing score. The earlier `research-writing` profile scores remain
historical. The author block is unchanged. Hosted Academic Narrated Reader
synchronization remains pending because the required Reader Library runtime
and hosted deployment configuration are unavailable in this environment;
no live reader publication is claimed.
