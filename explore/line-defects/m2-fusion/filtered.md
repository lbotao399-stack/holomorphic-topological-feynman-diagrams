# Why the dual keeps an ordered basis

This is a filtered argument for the first hypothesis of
[rigidity](rigidity.md). It separates the required input about
observables from the algebraic flatness of line modes. Work over
the [completed bulk parameter surface](bulk.md), or either branch,
with the rotation action of [the formal disc](formal.md).

## Input from a supported model

Use a unital filtered interval algebra of observables as in
[Costello, §8](https://arxiv.org/abs/1705.02500v1), here over
the present parameter ring. We need these properties.

* Start with an uncurved unital interval algebra. Require
  rotation-equivariant operations and comparisons and
  equivariantly split filtered modules. Before the differential
  the modules are completed scalar extensions of the field-arity
  spaces, with parameters acting by ordinary multiplication. The unit lies at
  field arity zero. Take the rotation-finite part at each quotient. Use
  the complete filtration giving weight one to each field
  and two to each parameter. The differential, disjoint products
  and interval structure maps preserve the filtration. Interval
  inclusions are equivalences for the free associated graded
  modulo parameters.
* At zero parameters restriction to the time-independent
  holomorphic ghosts is the classical interval map to continuous
  Chevalley–Eilenberg cochains. In the field-number graded it
  is the free de Rham and Dolbeault comparison on every symmetric
  power. Work in the filtered category, allowing degreewise
  splittings on rotation-finite vector spaces.
* Through first order the insertion description and descent
  of [the collision calculation](formal.md) hold.

The weight bound is the graph bound in the normalized effective
description. For a term using $V$ cubic vertices, $E$ contractions
and a total of $s$ input fields, let $d$ be the sum of derivative
weights of the vertices. The number of output fields and the
parameter degree supplied by the graph are respectively
$$
 s+3V-2E,\qquad E-V+d.
$$
The sum of the first number and twice the second is $s+V+2d$.
For the differential the free contraction uses two fields and
one parameter, and a classical cubic bracket adds one field.
The same count applies to the effective bracket, treating the
marked edge as a contraction. Thus high field number cannot
feed low field number at fixed parameter degree. This argument
does not construct the supported renormalization maps themselves.

## Transfer with this filtration

Take the locally constant interval algebra as a unital
homotopy-associative algebra on one interval. Use the usual
filtered transfer by trees, strictly unital, or equivalently
work relative to the span of the unit in the transfer. Here
are the convergence and finiteness details for this use of
transfer.

At zero parameters first split the free cochain map to the
exterior algebra of ghost jets by field number and rotation
type. Split its acyclic kernel into boundaries and lifts of
boundaries, using the inverse differential on these pairs as
contracting homotopy. All these maps preserve field number and
the homotopy kills the unit. The brackets at zero parameters
raise field number. Hence the perturbation series for the
contraction is finite at every field-number cutoff. The
projection to classical cochains stays the restriction map,
since this map intertwines the differentials and kills the
homotopy. It is multiplicative on disjoint intervals.

Now lift these split spaces parameter by parameter. The new
perturbation increases parameter degree and does not decrease
the combined filtration. Every coefficient of the contraction
is again a finite sum modulo the two cutoffs. Inverting an
interval equivalence uses the same construction on its acyclic
cone. Thus the operations on the ghost-jet complex preserve
the combined filtration. In each fixed arity the transfer
trees have finitely many branching vertices, with unary
perturbations already accounted for in the contraction.
Here one uses the locally constant interval algebra theorem
in the symmetric monoidal category of filtered complexes with
completed tensor product and continuous filtered maps, retaining
chain homotopies and higher homotopies. A split acyclic cone
gives an actual filtered homotopy inverse. Thus interval
inclusions are equivalences in this category. The same theorem
applies to the two interval maps in the first-order comparison.
Use the associahedral resolution of the associative operad to
transfer the resulting algebra and comparison morphisms. A separate splitting at each interval does not
supply a natural transformation of diagrams. The localized
classical restriction is the given map to the constant
Chevalley–Eilenberg algebra. Transfer on one interval uses
only split complexes. The same construction applies to the comparison
maps from the weakly ordered interval chains in
[the first-order calculation](formal.md). The affine contraction
does not change the field labels, and the collision correction
respects the filtration. On the free jets the comparison
is the identity.

On the transferred complex exterior length equals cohomological
degree. A product with $r$ inputs at parameter order $k$ shifts
degree by $2-r$ and cannot lower field count by more than $2k$.
A comparison shifts degree by $1-r$. Thus
$$
 r\le 2+2k\quad\text{for operations},\qquad
 r\le 1+2k\quad\text{for comparisons}.
$$
At zero parameters there are no higher products. The comparison
with classical restriction has only the unary map, equal to its
field-graded part, the identity on the jets. This fixes both
the classical differential and the exterior product.

After transfer the degree-zero space consists of the unit
over the base. Each ghost generator has degree one.
The operation with $r\ge1$ inputs has degree $2-r$, so on
positive inputs its output has degree at least two. Projection
to the unit is therefore a strict augmentation. The uncurved
hypothesis was used before transfer. This constructs the
augmentation needed here. Equivalently first transfer without
units and then restrict to the positive inputs. A comparison
with $r$ such inputs has output degree at least one. Hence both
operations and comparisons restrict, and one can adjoin the
strict unit on this reduced model.

## Restricted dual and flatness

Use the tensor algebra on the shifted dual of positive ghost
cochains. Take finite words in polynomial modes at each
parameter order. For a dual letter pairing with $a$ ghost
fields, at parameter order $k$ the differential can output
a word using at most $a+2k$ fields in total. Indeed this
is just the combined filtration inequality read backwards.
Every slot uses at least one field. The same estimate holds
for comparison maps. For fixed total rotation degree, jet
indices of all those fields are bounded, since mode degrees
are nonnegative and parameters have bidegree $(1,1)$ in
the dual. Thus each coefficient actually belongs to the
finite-word dual, even at zero rotation degree where there
are arbitrarily long constant-colour words in the algebra.

At zero parameters the cobar differential has two terms.
Splitting exterior factors preserves total exterior length,
while the dual of the Lie differential reduces it by one.
The first complex has homology the polynomial symmetric
algebra in degree zero by the ordinary Koszul resolution.
This computation works for arbitrary polynomial modes by
the union of the finite generator spaces. The increasing
length filtration is exhaustive on finite words. A negative
cycle can be reduced by subtracting boundaries from its
highest length downwards. In degree zero the degree-two
letters impose exactly the Lie relations. This gives the
enveloping algebra with its ordered basis.

Lift that computation through successive parameter powers.
The kernel at step $k$ is the classical complex tensored with
degree $k$ in the parameter ring. It has no cohomology in
degrees $-1$ or $1$. The long exact sequence consequently
gives short exact sequences in degree zero and preserves
vanishing in all other degrees. Products of lifts of the
classical ordered monomials give a basis successively at
every quotient, by reduction and then independence in the
kernel. Passing to the inverse limit gives the completed
free module. Surjectivity on degree-zero cohomology leaves
no derived-limit term. No regularity assumption on the
quadratic surface at the origin enters this proof.

The comparison through first order gives the same generators.
At zero parameters a comparison dual to a one-field letter
can use at most one field and induces the identity on that
letter. At higher orders an equivariant lift of a homogeneous
current is unique by [the rotation argument](rigidity.md).
Hence the heat commutator applies in this basis. Under the
supported-model hypotheses above the all-order restricted
line algebra is the [regular algebra](regular.md). This
proves an implication for the observable model. A separate
analytic question is the construction of Wilson fusion for
arbitrary collections of quantum lines.
