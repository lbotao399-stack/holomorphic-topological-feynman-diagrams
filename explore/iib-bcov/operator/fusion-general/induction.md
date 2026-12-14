# The local fivefold master equation at every genus

Use flat minimal BCOV theory on $\mathbb C^5$, in the translation-invariant
holomorphic local jet complex of the
[descendant calculation](../README.md#eliminating-higher-descendant-equations-in-the-holomorphic-jet-complex).
Keep the volume and field coordinates fixed. Use the primary cubic
and its classical descendant completion, the primary propagator
with one holomorphic divergence, and the local heat operation with
one marked heat kernel. All statements are formal at fixed genus and
arity. We use the effective BV consistency identity in this complex,
as at genera one through three.

**Theorem.** The closed local master equation admits a solution to
every genus. The primary term at genus $g>0$ can be chosen to be
one scalar momentum polynomial multiplying the fivefold trace,
symmetric in $2g+3$ inputs, of degree $10g$ and vanishing to order
at least two when any momentum goes to zero on the conserved locus.
Within this normalization it is unique. In particular the obstruction
class of the complete genus-$g$ residual, after the preceding terms
have been included, is zero. The same construction admits the
simultaneous integrated scalar deformations $F_r$ for all $r\ge0$.

The proof uses [global polynomial exactness](global.md), including
its restriction to quadratic zeros. We show why **all** primary
source terms satisfy that restriction. In particular, a heat graph
may have arbitrarily many positive-genus vertices. The proof does
not require a worldsheet identification, numerical values of the
higher-genus periods, a puncture, or a choice of brane action.

## Bookkeeping at the first arity

At genus $k$ and total external descendant level $l$ the bulk
interaction has arity $2k+3+l$, total input polyvector rank five
and holomorphic derivative degree $10k$. At genus zero these are
the classical rules. On polarized holomorphic functionals the free
dual divergence adds one to the derivative degree and rank and
subtracts one from the level. Internal propagators join primary
legs only. Write $h$ for the number of independent graph cycles,
$E$ for internal edges and $V$ for vertices, so $h=E-V+1$.
The local degree condition $4E+1=5(V-1)$ gives
$$
               E=5h+1,\qquad V=4h+2.
$$
The vertices have genera $k_v$ with $\sum k_v=g-h$. Each edge
uses rank four. The external rank and arity therefore equal
$$
        5V-4E=6,\qquad
        2(g-h)+3V+l-2E=2g+4+l.
$$
There are $5h$ derivatives from the unmarked heat propagators
and $5h+1$ divergences, counting the marked edge too. Together
with the vertex derivatives the degree is $10g+1$. In particular
at arity $2g+4$ **every** vertex is primary. Only a one-edge tree
can contain a vertex of genus $g$ itself. It pairs that vertex
with the classical cubic at this arity, and gives its trace
variation. A one-vertex diagonal contraction vanishes on the
holomorphic tests.

## The primary graph is a soft potential

First suppose $h>0$. Fix positive times $t_e$ of sum one and use
the conserved external momenta, with arbitrary balancing at the
vertices. Denote the electrical currents by $y_e$ and the vertex
potentials by $\Phi_v$, with one vertex grounded, so that
$\Phi_v-\Phi_w=t_e y_e$ along $v\to w$. Every primary vertex
has the trace product on its flags. Its momentum polynomial is
evaluated on external momenta and the incident signed $y_e$.
Indeed the holomorphic Fourier Gaussian gives the tree currents
for all holomorphic derivatives, with zero holomorphic-holomorphic
covariance. Equivalently one differentiates the
[displaced kernel](../../../circuit-general/rational-pole-closure/displacement.md)
on the individual flags. This is a polynomial operation even on
the lower trace vertices. Flow conservation at each vertex gives
exactly the momentum constraint on its trace.

Let $C_e$ be the columns of an integral fundamental cycle matrix.
Form the $5h$ by $5h+1$ matrix with columns $y_e\otimes C_e$.
Its signed maximal minors are $c t_e$ up to a common orientation.
Indeed $t$ is a null vector by the cycle equations and if the
row rank drops take $c=0$. The projective heat numerator is
$c$ in the same orientation, over the fifth power of the cotree
polynomial, by the
[current determinant formula](../../../circuit-general/twistor-wheel-periods/README.md#original-current-jacobian).

Here the odd integrations give **one further copy of this same
cofactor** and a potential insertion, including at high-valence
vertices. To see this, use the five odd trace coordinates at
each vertex and first set aside their common translation. In
the $5(V-1)$ remaining coordinates each propagator gives the
four-form obtained by contracting the volume of its coordinate
difference by $y_e$. The product has degree $5(V-1)-1$. When it
is nonzero its kernel is the line of the grounded $\Phi$, since
every edge difference on that vector is $t_e y_e$. Wedge in one
more row on any edge taking value one on $y_e$ to restore the
edge volume. The resulting determinant is the corresponding
signed current minor. For an explicit elimination, introduce one
scalar column for each edge other than the restored one, with
entry $y_e$ in its own five edge rows. Expanding along these columns
gives precisely the contracted volumes. The other columns are
the grounded incidence matrix repeated in each coordinate.
Eliminate the tree rows, of determinant of magnitude one, and
subtract the tree paths on the remaining rows. The columns left
are the $y_e\otimes C_e$ with the restored edge omitted.
Evaluation of the extra row on $\Phi$ is $t_e$, so the odd
cofactor vector is $\pm c\Phi$. If the odd product is zero all
restored products are zero as well. For a zero current this
follows by choosing a different nonzero edge and using the common
cofactor identity, or by vanishing of all minors if all currents
are zero.

Integration in the five common odd coordinates now takes the top
wedge of the external fields after contracting one of them by its
vertex potential. This is exactly the
[potential cochain](../README.md#genus-three-bulk-consistency-and-the-trace-counterterm)
with one row per external slot. Its polynomial part before the
scalar measure and the overall graph sign is
$$
            c^2\,\Phi_{v(i)}\prod_{v:k_v>0} C^{(k_v)}
                        (\text{external and incident momenta at }v),   \tag{1}
$$
where $C^{(k)}$ is the lower trace polynomial. The Koszul sign
for each contraction is the sign of passing the preceding inputs.
Internal four-forms have even degree. Thus the remaining graph
sign is common to the rows, and a change of ground adds a common
row. This also shows the transformation law of the integrated
array under $R$ acting on covectors. The two cofactors contribute
$(\det R)^{2h}$, the vertex polynomials $(\det R)^{2(g-h)}$
and the potential one copy of $R$.

A bridge has zero cycle column, hence $c=0$ by taking any other
deleted column. A self-loop carries zero current. An external
leg at a cubic vertex in a surviving graph is therefore alone
there. The two edges incident to its vertex have the same
cycle column up to sign. Orient along the path. The momentum
jump is the external $p_i$. Delete a third edge in computing
$c$ and subtract the two columns. This gives a zero of first
order in $p_i$ in each cofactor, also when another slot is
shifted to maintain conservation. At any other vertex the
external momentum enters a lower trace, already doubly soft
on **its own** conservation locus, with the other incident
momenta varying linearly. Thus each row of (1) has a quadratic
zero in every slot.

All polynomial coefficients may be integrated separately.
Currents are uniformly bounded on bounded source sets by the
tree formula, and voltages by sums of drops. Computing $c$
by deleting a largest-time edge bounds its reciprocal-time
factor by $E$. Retain one absolute cofactor in the measure
and bound all remaining factors. To see convergence even
without assuming a sparsity test on the internal graph, the
[current Jacobian expansion](../../../circuit-general/twistor-wheel-periods/README.md#a-finite-sum-of-individually-convergent-integrals)
uses affinely independent cotree columns for each nonzero term.
Each such summand lies strictly inside the integration cone.
It follows that the one-cofactor bound is integrable. Finite
interpolation at fixed balanced momenta gives the same conclusion
coefficientwise. Symmetrizing the external labels preserves
all these properties.

For $h=0$ there is one edge. In the source for the unknown
genus-$g$ trace both vertices have positive genus. The
divergence on the connecting edge contracts a slot by the
sum of momenta on one side, with the two possible choices
of ground differing by a common row. All external momenta
belong to lower doubly soft traces. Hence the tree has the
same potential, weight and vanishing properties. This term
must be included even though there is no geometric loop.

## Polynomial cancellation and descendant induction

At genus one the transverse hexagon vanishes and one can take
the primary polynomial zero. At genus two take the negative
of the [seven-field polynomial](../../README.md#the-genus-two-bulk-action-and-integrated-cubic).
It has the required quadratic zeros. These two base solutions
include descendant completion by the free resolution.

For $g\ge3$ first set the unknown genus-$g$ interaction to zero.
The lowest possible defect is the symmetric array just constructed
at arity $2g+4$. Apply the effective BV consistency identity at
arity $2g+5$. Terms involving earlier genera of the defect vanish
by induction. The only surviving terms are the classical cubic
variation of the first defect and the free variation of the
next defect. The latter is zero on transverse holomorphic waves.
Indeed the Dolbeault derivative vanishes there and the divergence
contracts a wave by its own momentum. Thus this array satisfies
the consistency equation of [the polynomial theorem](global.md).
That theorem supplies one doubly soft polynomial on $2g+3$
conserved inputs whose variation equals its transverse class.
Insert the negative of this trace. Its degree is $10g$ and
it is free-closed since all its inputs are primary.

The remaining arity-$2g+4$ defect vanishes on all transverse
primary inputs. The [free resolution](../README.md#eliminating-higher-descendant-equations-in-the-holomorphic-jet-complex)
has torsion-free primary quotient at this arity, so a local
one-descendant primitive removes it. At the next unsolved
arity the free differential kills the defect by consistency.
Every such arity $N>2g+4$ has positive descendant level
$N-2g-4$. The same resolution supplies a primitive one level
higher. It has rank five and degree $10g$ by the bookkeeping
above. Its nonlinear variation enters only higher arities at
this genus. Averaging the finite-degree primitives restores the
slot and volume symmetries. This proves the induction. The
uniqueness statement follows from injectivity of the trace
variation on the doubly soft space and the absence of lower
descendants from (1). It applies to the normalized primary
trace, without fixing all choices of descendant primitives.

Finally the [marked consistency calculation](../README.md#genus-three-lift-of-every-integrated-scalar-observable)
applies successively with this bulk solution. For $F_r$ the
marked vertex has arity $2k+r+2+l$ and rank zero. The first
marked defect has $r+2g+2$ scalar factors, one vector and
$10g+1$ derivatives. Its free residual at the next arity drops
out on transverse tests. Bivector consistency gives a horizontal
gradient plus a scalar times the scalar-field differential.
Two-vector consistency makes that scalar a variational derivative,
so the indicated marked primitive has rank zero and degree $10g$.
The positive-level argument then applies as in the base genera.
At $r=0,g=1$ the first marked defect has only five slots, but the
free resolution there has length one, strictly below the conserved
momentum dimension twenty. Thus the argument excluding primary
torsion still applies.
With $j$ marked vertices the required external rank is $6-5j$,
negative for $j\ge2$. Thus the deformations lift simultaneously.
These conclusions concern the flat local equation. They do not
compute the period of every graph or a comparison with a
punctured quantum bulk theory.

In particular the normalized integrated bilinear $F_0$ has zero
positive-genus primary correction. Use induction on that mark.
On any surviving positive-loop graph its sole possible primary
vertex is the classical bilinear with no external flag, since
a single incident edge would be a bridge. The two
incident cycle-current columns then coincide. On the remaining
one-edge tree the singleton at the bilinear is the spectator to
the genus-$g$ bulk trace. For a vector at slot $i$, summing these
scalar spectators gives $\sum_{j\ne i}p_j=-p_i$ times the same
symmetric trace polynomial. This is longitudinal. The
[marked check](../../../../notes/reviews/2026-12-14-bcov-induction.md)
explains this extension of the first three genera.

## Exact graph tests

The [script](induction.py) uses two actual seven-flag genus-two
vertices and otherwise classical cubics at graph loop numbers
zero through four. It uses respectively a single edge, a hexagon,
the theta of lengths $3,4,4$, a subdivided tetrahedron and a
subdivided complete bipartite graph on two triples. It retains
the seven-wave polynomial with its integer multiplier $2987228160$.
The times are positive integers before projective rescaling.
No graph symmetry factor or integration is included in these tests.

In the augmented edge matrix all $E$ current columns are present.
Its signed maximal minors must give the vector of grounded potentials
followed by the negative times, multiplied by the common cofactor
up to orientation. The [receipt](induction.json) checks all
$6+31+56+81+106=280$ entries against the smaller cycle minors.
Every fixture has a nonzero pair difference modulo the two
longitudinal directions, tested by a three-row minor. The tests
also change covectors by a matrix of determinant $-3$.

On setting an external momentum to zero, 33 cubic slots give
zero cycle minors. At 47 lower trace slots there are 235 tests
of vanishing first derivative. To see why four signed values per
test suffice, transfer a momentum between two arguments. Each
five-row determinant varies affinely even if both arguments occur
because the two increments are opposite. The scalar polynomial
is therefore quartic in the transfer parameter. Its linear
coefficient vanishes exactly when its difference at $2,-2$ is
eight times the difference at $1,-1$. The tests cover all five
directions at every such slot. The constant term vanishes too.

~~~sh
python3 -B induction.py | cmp - induction.json
~~~
