# An unmarked cyclic two-point obstruction on the punctured fivefold

There are two distinct operations in the handle question. The
[charged calculation](../README.md) measures a differential on a
composite insertion, keeping the color labels at every cut. Here
we ask if a single-particle source and a single-particle test in the
**unmarked cyclic bulk action** can give its coefficient directly.
Within the unmarked class below the answer is no, already at the
level of cochains. Both the planar two-flux and the zero-flux
one-handle answer vanish. The statement includes all descendant
levels and the minimal fields. It does not identify a composite
dictionary from the source-free theory.

For the frozen insertion, the [frame test](auxiliary-frame.md)
shows that a change of auxiliary frames agreeing at the intersection
can change the integrated class. This holds even for contractible
complexes, with agreement through any prescribed finite jet.
The [independent calculation](../../../../notes/reviews/2026-12-13-auxiliary-frame-check.md)
checks the obstruction directly in the Taylor algebra.

Assuming frame invariance, stability and calibration on affine
diagonals, the [descent calculation](frame-descent.md) selects a
unique polynomial class. The [finite test](../../../../notes/reviews/2026-12-13-frame-descent.md)
uses two frame multipliers. At fixed size the [normal current test](current-descent.md)
selects the same class under the stated covariance hypothesis.
The scalar mismatch starts at three colours. The
[geometric lift](geometric-shear.md) determines the graded action.
Independent tests give the [arbitrary-degree formula](../../../../notes/reviews/2026-12-13-shear-current.md)
and check [cyclic signs](../../../../notes/reviews/2026-12-13-geometric-shear.md).
When the split mixed variables are retained, the
[local computation](local-descent.md) detects every nonconstant
based frame under its graph hypotheses. See also the
[plane response kernel](../../../../notes/reviews/2026-12-13-local-descent.md).
With an invertible constant differential, a
[mixed-cycle calculation](mixed-cycle.md) recovers the invariant
class in the smooth ultraviolet limit with common normal rates.
A hard cutoff retains the affine obstruction. The
[unequal-rate calculation](../../../../notes/reviews/2026-12-13-mixed-cycle.md)
gives further tests of this dependence. Intrinsic selection by
the source-free bulk remains open.

The [protected flavour calculation](protected.md) compares the
regular symmetry action with the brane. The [higher pairs](higher.md)
test the full equivariant class. The [Laurent operators](fourier.md)
recover the chiral action using an external operator at every degree.
The [normal single-graviton algebra](translations.md) computes every
secondary bracket in this sector at finite unitary rank.
The [order of a marked product](../../../../notes/reviews/2026-12-13-graviton-order.md)
is sharp for every number of factors.

The [compact three-slot probe](bulk-cycle.md) measures a supplied
scalar source. A [finite-rank condition](bulk-moments.md)
distinguishes possible formal moments. On [punctured fields](bulk-support.md)
one can instead test regularity along affine lines. A
[single cubic perturbation](../../../../notes/reviews/2026-12-13-bulk-cycle.md)
suffices in the formal test. The [graded measurement](bulk-gravitons.md)
recovers the individual normalizable graviton modes. Their
[rooted secondary bracket](../../../../notes/reviews/2026-12-13-tilted-gravitons.md)
retains independent tangent jets. The general interacting source
for a composite handle insertion remains open.

## Degree and symmetry hypotheses

On $X=\mathbb C^2_z\times(\mathbb C^3_w\setminus0)$ use the flat
volume. A slot $t^k\alpha$ of polyvector rank $r$ and Dolbeault
degree $q$ has unshifted degree $r+q+2k$. Here $t$ is the descendant
parameter. Allow the entire formal field space or its minimal
subcomplex $r+k\le4$, with $k\ge0$.
[Costello and Li, p. 14](https://arxiv.org/pdf/1606.00365#page=14)
give this bound on the off-shell fields. In particular there is no
equation $\partial_\Omega\alpha=0$ on that slot space.
The free differential $\bar\partial+t\partial_\Omega$
raises the degree by one and preserves the bound.

Use a connected contribution with $M\ge1$ physical flags, $b$
explicit background flags and total genus $g$. Count
$n=2g+b$. A background flag is the tangent bivector times a
normal $(0,2)$ angular form, of degree four. We call the following
a homogeneous unmarked amplitude.

1. Its total external degree, excluding the $b$ backgrounds, is
   at most $4+2M-2n$.
2. It is annihilated by simultaneous application to its arguments
   of each of five odd contractions, with the usual graded signs.
   The three normal contractions are
   $\partial_{\xi_{w_i}}$ on the odd polyvector coordinates.
   The two tangent contractions are
   $\iota_{\partial/\partial\bar z_a}$ on the antiholomorphic forms.

The second requirement means the *sum* of the single-slot actions
is zero. No invariance on a given external wave is assumed. The
tangent requirement is horizontality of the relative kernel in the
two common barred directions. It is stronger than invariance under
ordinary translations of the coefficients. At zero flux one can
alternatively use all five polyvector contractions.

### Why the graph amplitudes obey these conditions

The [fivefold descendant vertices](../../../iib-bcov/README.md)
have valence
$$
 d_v=2g_v+3+\sum_{h\ \mathrm{at}\ v} k_h.
$$
For the classical trace this is the ordinary descendant rule.
In the announced higher-genus construction the dimension equation
is $3g_v-3+d_v=5g_v+\sum k_h$, from the Betti degree and the
cotangent powers. Only this selection rule and the wedge trace
are used. The argument still works with a lower bound
$d_v\ge 2g_v+3+\sum k_h$. In the bilinear of interest no
positive-genus coefficient of the announced formulas is needed.

Each vertex takes the top rank and the top Dolbeault degree,
hence requires total unshifted slot degree $10+2\sum k_h$.
Let $V,E$ count vertices and internal edges. If
$K_{\rm int}$ denotes the levels on the two ends of all edges
and $K_{\rm ext}$ the physical external levels, then
$$
 2E+M+b=2\sum_v g_v+3V+K_{\rm int}+K_{\rm ext},
 \qquad g=\sum_v g_v+E-V+1 .
$$
A propagator term has polyvector degree $R_e$ and antiholomorphic
degree $Q_e$ over its two endpoints. Its total *exterior* degree
in the ordinary prescription is eight, from four odd and four
antiholomorphic differences. Both ends are primary.
More generally it suffices that
$$
 R_e+Q_e+2K_e\ \ge\ 8,
$$
where $K_e$ sums its two levels. The primary BV heat edge has total degree nine.
Extra homotopies of degree $-1$ paired with $t\partial_\Omega$
of degree $+1$ preserve this inequality. For an ordinary
Dolbeault homotopy such a pair loses one barred and one odd
degree and adds one descendant level. Thus a homogeneous
perturbation need not preserve the two individual degrees.

Subtracting edge and flux degrees from the vertices gives
$$
\begin{aligned}
 \sum_{\rm physical}(r+q+2k)
 &=10V+2(K_{\rm int}+K_{\rm ext})
   -\sum_e(R_e+Q_e+2K_e)-4b\\
 &\le10V+2(K_{\rm int}+K_{\rm ext})-8E-4b\\
 &=4+2M-4g-2b.
\end{aligned}
$$
For the same reason an application of the primary Euler
operation $\partial_\Omega(F\wedge {-})$ and a homotopy on
a lifted external slot raise its degree by two. On divergence-free
primaries the Euler operation agrees with the flux bracket up to
the bracket sign. Its image is in the minimal primary range
because the divergence of a five-vector has rank four.
One can either expand the
lift into explicit flags or subtract two from the available
external degree for each such step.

The contractions are global on the puncture. The normal odd ones
are the Hamiltonians of $-w_i$ in the [bulk conventions](../../annular-ward/backreaction.md#4-genuine-bulk-translations-of-the-backreaction).
They kill the background and commute in the graded sense with
both $\bar\partial$ and the divergence. In contrast a tangent
polyvector contraction need not kill the flux. The two barred
tangent contractions do kill it, and they annihilate a tangent
difference kernel. They are used as exterior-algebra operations.
Their anticommutator with $\bar\partial$ is the corresponding
barred Lie derivative, so we do not claim they are separately
chain differentials.

In the wedge trace a simultaneous contraction gives zero by the
top-degree rule and the graded product rule. Each kernel made from
odd differences, tangent barred differences, arbitrary normal
barred forms and coefficient distributions has the required common
null directions. Holomorphic differentiation and divergence
preserve the identities. This covers the flat heat lines, the
componentwise puncture homotopies with tangent identity kernels,
and their homogeneous perturbations as above. In a composition,
actions at a sewn end cancel by the paired-kernel identity.
The argument works at finite cutoff, including smooth angular
representatives or invariant regularizations of distributional
lines. A limit of identically vanishing amplitudes remains zero.
If products of distributions need an additional extension, the
claim on that extension requires the two stated conditions.
The conditions can instead be imposed on a renormalized functional
itself, including contact terms, with no graph representation.

## The exterior-degree obstruction

**Proposition.** A homogeneous unmarked amplitude vanishes if
$n\ge M$. The bound is attained at $n=M-1$ for a bilinear.

For $n\ge M$ the total degree available is at most four.
Expand arbitrary inputs into exterior monomials, with their original
coefficient functions. Among the five indicated generators at least
one is absent from *all* slots. If it is a barred differential, wedge
it into one slot. If it is a normal polyvector, wedge that generator
into a slot with available polyvector rank. In either case the
corresponding contraction of this changed slot returns the original
one, and on every other slot it is zero. For the minimal rank bound,
the total unused capacity is
$$
 \sum_i(4-r_i-k_i)\ge 4M-(4+2M-2n)=2M+2n-4 .
$$
For $M\ge2$ it is positive. For $M=1,n=1$ the estimate could
allow a full single slot. We treat this case separately below.
The construction does not change support, impose a momentum
condition or divide by $t$. The simultaneous identity then has a
single potentially nonzero term, which proves the vanishing.
Here the simultaneous identity holds on the full slot space,
including the test with one extra exterior generator. Only the
sum after contraction enters the given amplitude degree.

For the exceptional single-slot bound, full occupancy alongside
total degree four requires $k=q=0$ and $r=4$. Both tangent barred
differentials are missing and either can be inserted without
changing the minimal rank. This proves the stated five-direction
version at $M=1$ as well. With the alternative five polyvector
contractions at zero flux, $n$ is even and $n\ge M$ forces
$n\ge2$, so there is always spare rank in that case.

For sharpness use one background and two physical slots in the
ordinary cubic. Take one slot to be the constant normal trivector
and the other the scalar $(0,3)$ form
$\eta_z\wedge\bar\partial\chi$, where $\eta_z$ is a compact
tangent $(0,2)$ form of unit integral against $dz_1dz_2$ and
$\chi$ the radial cutoff of the [unit linking residue](../../annular-ward/backreaction.md).
With the flux, then scalar, then trivector in that order, the
coefficient of the polarized trace before its overall normalization
is
$$
 \left(\int \eta_z\wedge dz_1dz_2\right)
 \int \bar\partial\chi\wedge U\wedge d^3w=(2\pi\mathrm i)^3.
$$
The tangent holomorphic pair moves through an even number of signs.
Both slots satisfy the minimal bound. The compact scalar test makes
the integral well-defined. The trivector can alternatively be
cut off outside the support of that test for a compact test on
both slots.

### Direct kernel proof and the two cases at order two

For graphs one can prove the same zero without changing any
external argument. Use ten odd coordinates per vertex, five for
polyvectors and five for antiholomorphic forms. Assume each edge
has the indicated total-degree bound and is annihilated by the
five simultaneous contractions. The background carries none of
the five indicated generators. Changing those five coordinates at all vertices to
common coordinates and differences, the product of all kernels and
backgrounds has capacity $10V-5$. Its degree is at least
$$
 8E-2K_{\rm int}+4b
   =10V-4+2(n-M)+2K_{\rm ext}.
$$
Therefore the product itself is zero for $n\ge M$.
Holomorphic vertex derivatives commute with the five contraction
tests. A distributional coefficient does not change this exterior
identity. This argument also handles a tadpole at a regularized
diagonal with the stipulated symmetries.

For $M=n=2$ the same valence and Euler equations yield
$$
 V+K_{\rm int}+K_{\rm ext}+4\sum_v g_v=M+n-2=2 .
$$
All vertices have genus zero. The list is complete with a single
quartic descendant or two classical cubics. For a quartic the
level-one slot can be external or internal when the propagator
allows it. The table gives lower bounds, so the simpler primary
propagation restriction is unnecessary.

| $g,b$ | $V$ | $E$ | Total levels | Least degree of lines and fluxes | Capacity |
|---|---:|---:|---:|---:|---:|
| $0,2$ | 1 | 0 | 1 | 8 | 5 |
| $0,2$ | 2 | 1 | 0 | 16 | 15 |
| $1,0$ | 1 | 1 | 1 | 6 | 5 |
| $1,0$ | 2 | 2 | 0 | 16 | 15 |

In particular the zero is before any test of the external
polarizations. For a field propagator preserving all polyvector
components at zero flux the five odd differences alone suffice in
the two one-handle rows. The planar rows use the tangent
horizontality in place of the two odd tangent directions.

### Additional descendant backgrounds

The zero is unchanged with arbitrarily many extra background flags
at **positive** descendant levels, including a dilaton shift.
Before fixing their values, count $d$ such flags as additional
external slots. The available degree increases by $2d$, while
their descendant levels consume at least $2d$. Thus when
$n\ge M$ at most four exterior factors occur across **all**
slots including those extra flags. A missing generator is absent
even from those slots. Apply the simultaneous identity before
specialization. For $M\ge2$ some original slot always has spare
rank. If $M=1$ and that slot is full it must be a primary
four-vector, so both tangent barred generators are absent.
For the alternative zero-flux test at $M=1$ the bound is two
as before. In the direct graph argument the extra term $-2d$ in
the lower bound is offset by $2K_{\rm ext}\ge2d$. This proves
the assertion coefficientwise for any formal background composed
of such insertions. Additional arbitrary primary scalar backgrounds
are not covered by this extension.

## Slot restrictions and what the obstruction means

The minimal model keeps every polyvector and form within its
rank-plus-level bound. Divergence-free primary representatives
and linearized cocycles are tests **of** this chain calculation.
They give zero as well. More strongly, the direct kernel proof
works on that restricted test space without inserting any
extra generator there. Thus neither the primary constraint nor a
fixed choice of compact support of the tests evades the graph zero.

For arbitrary added functionals the distinction matters. If a
functional is given only on divergence-free slots, the missing
generator argument by itself is invalid there. For example at
holomorphic momentum $p$ a primary obeys
$\iota_p\alpha=0$. Wedging with a vector $v$ with $p(v)=1$
changes this contraction to $\alpha$. Even invariance under all
five contractions on two fixed opposite nonzero momentum spaces
would permit pairing two such transverse tensors by taking the
degree-four component of their product in the common
four-dimensional kernel of $p$. Contraction cannot reach this
component from degree five on that restricted space. This is a
test of the logical limitation, without asserting that a specified
off-shell bulk action contains such a term. The hypotheses on
additional counterterms are the off-shell identities or the
kernel conditions above.

For a primary rooted Hamiltonian the test slots of ranks zero
through four detect every positive-rank component of the Euler
derivative by complementary pairing against compact forms. Any
undetected rank-zero component is killed by the divergence in
the Hamiltonian. Hence the vanishing bilinear has zero unary
Hamiltonian response too. The same argument applies to descendant
inputs because the output Hamiltonian edge uses the primary
pairing. Flux lifts formed with the homogeneous homotopies above
do not change the bound.

Thus a prescription that identifies a composite single trace
strictly with one bulk slot and its probe with one dual slot,
and obtains its order-two coefficient from the unmarked cyclic
two-point operation alone, cannot recover either nonzero
[charged amplitude](../README.md). This includes the two
color topologies separately. It does not rule out a nonlinear
multi-particle dictionary, a marked observable, additional defect
vertices or a map with independent positive-order corrections.
The unmarked zero does not select the charged seam. In particular
a product defined with a distinguished auxiliary contraction is
outside the two-point test.

## Products and ordered data

For a prescribed representative, [character descent](handle-descent.md)
tests the one-handle output and constructs a repair outside the
character algebra at ghost saturation. See the [two-direction
criterion](../../../../notes/reviews/2026-12-13-handle-jets.md).
The [first contact](character-contact.md) already distinguishes
equal character data. The [ordered trace theorem](ordered-character.md)
determines the least uniform length at each order. An
[independent calculation](../../../../notes/reviews/2026-12-13-contact-rank.md)
gives the exact lengths at two colors and sharpens the high-rank threshold.

For local invariant data the least derivative order is known at
[three or more colors](jet-threshold.md) and at [two colors](../../../../notes/reviews/2026-12-13-contact-local.md).
Allowing nonlocal assignments to ordinary polyvector fields still leaves a
[tangent weight obstruction](field-spin.md) at every positive fan order
under the stated naturality and equivariance hypotheses.

The [contact symbol calculation](contact-symbols.md) restores the
differentiated scalar terms in the four-letter test and proves
the scheme statement for arbitrary input jets with spectators
fixed. The [ordered length bound](ordered-rank.md) now holds for
$N\ge\lceil (n+4)/2\rceil$ at loop order $n\ge2$, using the
[endpoint interpolation test](../../../../notes/reviews/2026-12-13-fan-chambers.md).

The [classical variation](classical-defect.md) distinguishes the
higher fan outputs even modulo closed errors for bounded tangent
spin. An [independent color calculation](../../../../notes/reviews/2026-12-13-contact-symbols.md)
diagonalizes the four-letter tensors. The [ordered chamber law](../../../../notes/reviews/2026-12-13-fan-chambers.md#ordered-endpoints-without-symmetrizing)
integrates mixed endpoint moments before symmetrization.

The [quantum class obstruction](quantum-class.md) survives
arbitrary Laurent boundaries on the stated domain. The [independent
endpoint calculation](../../../../notes/reviews/2026-12-13-quantum-class.md) determines an
infinite family of missed classes. A [two-position segment integral](quantum-conditions.md)
recovers these products and specifies the assumptions needed for
the obstruction to a single-point realization. The normalized
interacting bulk operation remains open.

On the image of any injective multiplicative comparison the
[quantum pairing](comparison-map.md) must have rank
$(8D+6)(N-1)$ at every positive even order $D$ on the stated
background. [Rotating the test](../../../../notes/reviews/2026-12-13-rotated-contact.md)
gives a single variation detecting all the mixed first derivatives
in adjacent diagonal color directions.

The [regular slice](regular-jet.md) gives a discriminant power
depending only on the weight of the input and identifies the
radical at regular commuting characters. The [two-color argument](../../../../notes/reviews/2026-12-13-doublet-jet.md)
gives the least uniform power for the specified generators at
rank two. For the symmetrized choice, [the sharp bound](sharp-jet.md)
is $\max(0,W-1)$ at every rank in the perturbative complex.

## Exact slot check

[Verifier](check.py) · [Receipt](checks.json)

~~~sh
python -B check.py | cmp - checks.json
~~~

The program tests the full minimal exterior and descendant bases
under the degree bound for $1\le M\le5$ and $M\le n\le M+2$.
It inserts an available generator and applies the actual signed
simultaneous contraction. It checks 406,205 tensors with the
normal and tangent generators and 113,815 with the five
polyvector generators at zero flux. The fixed-momentum
four-dimensional example gives a nonzero value on a pair of
two-vectors and zero on all 280 simultaneous contraction tests.
