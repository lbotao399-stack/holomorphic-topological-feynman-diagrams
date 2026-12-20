# Constant two-form insertions in the two-loop obstruction

Work with the strict integrated complex of divergence-free vectors $X$
and closed two-forms $F$ in five complex dimensions. Use polynomial
constant-coefficient local densities modulo total derivatives. A ten-input
cochain $C$ here has sectors $C_w$ with $w=1,3,5,7,9$ two-forms.
Assume $Q_g C=0$ and insertion into $C$ of any **constant** two-form
vanishes as an integrated cochain.

For $g\ne0$, **any one of $C_3,C_5,C_7$ determines the entire
ten-input cochain**. This page proves the implications
$C_3\Rightarrow C_5\Rightarrow C_7\Rightarrow C_9$ even at zero
coupling. The [reverse equations](reverse.md) give
$C_7\Rightarrow C_5\Rightarrow C_3\Rightarrow C_1$ for nonzero
coupling. Each implication concerns the complete polarized symbol.
Equality on a single cycle, or equality only up to a boundary,
does not meet that hypothesis.

[Endpoint examples](endpoint.md) show the limits of this implication.
The [fixed-current Pfaffian](pointwise.md) controls the trivalent numerator
before integration. After integration the [nine-form comparison](planar-nine/README.md)
separates the graph and the mixed bracket. The [theta integral](planar-nine/theta.md),
[minor identities](planar-nine/minors.md) and [one-form computation](planar-nine/one.md)
give independent strict tensors in each of the five sectors.
A [common primitive](planar-nine/simultaneous.md) now handles the
four planar families, with [shifted Ward checks](../../../../../notes/reviews/2026-12-13-double-boundary.md).
The [third seed and degree filter](planar-nine/full-tests/README.md)
include the one-form coordinate waves and the calibrated positive-jet
tests. On unrestricted inputs the [cohomology calculation](../comparison.md)
now gives a primitive with differentiated vectors and all ten
linear Ward identities. Requiring every field strength in the
primitive to be differentiated is a further condition.

### Polynomial lifts

The [ten-operator theorem](tate.md) constructs a polynomial seed for
every strict weight-25 invariant, including at zero momenta. The
[weight and arity extension](uniform.md) and the
[shear obstruction](tower/shear.md) give successive lifts at every
starting arity at least seven and every principal weight divisible
by five from ten onwards. These results on the simultaneous linear
equations allow
undifferentiated vectors in the seed. They leave the nonlinear
primitive and the stronger derivative constraints separate.

The [finite chain comparison](tower/README.md) computes the
cohomology of the simultaneous kernel from two absolute groups.
For the vacuum condition see the [constant-vector calculation](translation.md),
its [uniform polynomial version](translation_uniform.md) and the
[comparison retaining vanishing on constant vectors](tower/translation.md).
At [seven inputs with both conditions](tower/translation_seven.md)
the two exceptional groups for the linear equations have dimension one
each. The ordinary bracket is injective on both, giving the comparison
for the full differential at every principal weight divisible by five
from fifteen onwards.
The [independent checks](../../../../../notes/reviews/2026-12-13-tower.md)
include a second treatment of the arity-eight endpoint.

The [seven-input comparison](tower/seven.md) proves uniqueness
modulo boundaries in the simultaneous kernel at weights 15, 20 and 25.
At ten inputs a [differentiated seed](differentiated.md) can retain
both constant-field insertion conditions.

## Application to the graph

At zero density fluctuation the ten interior vertices of each theta
graph carry one external letter apiece. The [longitudinal identity](../../../collaboration/gamma_ward.md)
extracts $F=p\wedge\gamma$ at every external potential. The remaining
[scalar determinant](../../../collaboration/endpoint_moment.md)
has one momentum column per interior vertex. In particular it supplies
a further derivative at **each** two-form slot. This proves constant
insertion zero on the density itself before integration by parts.
The [strict differential and consistency](../../../collaboration/current_complex/README.md#translation-descent-for-the-field-strength-cochain)
give closure of the sum on the branch with vanishing one-loop defect.
The proof does not require individual graphs to be closed.

The [seven-input curvature primitive](ward.md) makes the mixed
bracket $\{J,K\}$ a closed strict field-strength representative with
the same insertion zeros. Thus equality of the full integrated symbols
at **one chosen count among three, five and seven** would prove equality
of the entire strict cochains. The [higher-form tests](detectors.md)
give explicit cancellations at the calibrated coupling on one measured
direction. The theorem does not establish uniqueness in absolute
cohomology.

## Reduction to finite-dimensional tests

For a constant two-form $f$, Cartan's insertion identity gives
$\mathcal L_f C=0$, since both $Q_g C$ and $\iota_f C$ vanish.
This identity descends through total derivatives because $f$ is
constant. The mixed bracket takes a vector wave of polarization $u$
and momentum $p$ to the two-form wave
$p\wedge\iota_u f$ up to sign. The bracket with a form is a vector.
Suppose $C_{w-2}=0$. Evaluate $\mathcal L_f C$ with $w-1$ form inputs
and $m=11-w$ vector inputs. The only surviving terms turn vectors
into forms in $C_w$.

Use generic conserving momenta. Write $V=\mathbb C^5$ and
$W_i=\ker p_i$ for the vector test space in position $i$. The form
polarization at the same momentum has the unique description
$p_i\wedge\alpha_i$ with $\alpha_i$ regarded modulo $p_i$, equivalently
$\alpha_i\in W_i^*$. Fix the $w-1$ spectator forms. For each possible
position $i$ of the new form, the value of $C_w$ is
$\alpha_i(T_i(u_{j\ne i}))$ with
$$
 T_i\in W_i\otimes\bigotimes_{j\ne i}W_j^* .
$$
We can absorb all permutation and common signs into these tensors.
The resulting equation, varying $f$, is
$$
 \sum_{i=0}^{m-1} T_i(u_{j\ne i})\wedge u_i=0
                 \quad\text{in }\Lambda^2V
                 \qquad (u_i\in W_i). \tag{1}
$$
Nothing is assumed about the dependence of $T_i$ on the momenta in
solving this linear system. Conserving wave tests detect integrated
symbols here. Indeed, the [regular sequence argument](../../../collaboration/current_complex/README.md#translation-descent-for-the-field-strength-cochain)
embeds every form slot in a free potential slot after imposing momentum
conservation. Eliminate one free momentum. The remaining independent
vector symbols embed in free exterior squares by wedging with the
corresponding momentum. Vanishing on a dense open set therefore suffices.

### Seven and nine forms

For $m\le5$ set the momenta to the first $m$ coordinate covectors.
The vector basis in slot $i$ consists of all $e_j$ with $j\ne i$.
A basis tensor in the $i$th summand of (1) has response $e_x$
on just one selection of the other vector inputs. On that selection
its column consists of $e_x\wedge e_y$ for the test vector $e_y$
in position $i$. Direct elimination modulo $104729$ gives the ranks
below. The $m=5$ row also serves as an intermediate check.

| $m$ | Columns | Rank |
|---:|---:|---:|
| 2 | 32 | 32 |
| 4 | 1024 | 1024 |
| 5 | 5120 | 5120 |

Full column rank at this choice implies full rank on generic momenta.
At these arities any remaining momentum balance can be supplied by the
spectator forms.

### Five forms

Take the five vector positions $0,\ldots,4$ of the desired evaluation
at coordinate momenta. Single out one of the five form positions,
calling it position 5 for (1). This gives $m=6$. First use the
normalized momentum $(1,1,1,1,1)$ in the last position. Its vector
basis is $e_j-e_0$ for $1\le j\le4$. In particular the column formula
for $i=5$ includes
$$
 (e_x-e_0)\wedge(e_y-e_0)=e_x\wedge e_y+e_0\wedge(e_x-e_y).
$$
Now (1) has $24576$ columns and rank $24448$ over the prime field.
For each of the 128 dependent columns keep its relation to the
preceding pivot columns. These form a basis of the kernel. Only the
position-5 component of each relation is needed.

Repeat this system with **three different choices of the singled-out
form** from the same desired evaluation. At such a position take the
momentum $d=(d_0,\ldots,d_4)$ and form
$d\wedge\sum_{j=1}^4 d_j a_j e^j$ for the coordinate covectors $e^j$.
The three pairs $(d,a)$ are fixed in the [replay](injection.py) and
[receipt](injection.json). Index zero of $a$ is unused. The change
of vectors $u\mapsto\operatorname{diag}(d)u$ identifies its system
with the normalized one. The first five hyperplanes are preserved,
the sixth becomes the sum-zero hyperplane and the transformed
potential evaluates to $a_j$ on $e_j-e_0$.

Evaluate each kernel vector in this last form slot, leaving the
five vector slots free. For a position-5 entry with vector labels
$l_0,\ldots,l_4$ and response label $j$, multiply by
$a_j\prod_{i=0}^4 d_{l_i}$ and sum over $j$. This gives a matrix
$H_b$ of size $128\times1024$ for choice $b=1,2,3$.
All three systems must yield the **same** $C_5$ value on the common
five vector slots. A possible overall sign on one evaluation can be
absorbed by negating that system's solution. The stacked matrix
$$
 \begin{pmatrix}
 H_1&H_1\\
 H_2&0\\
 0&H_3
 \end{pmatrix}
$$
has rank 384 over the same prime field. Therefore the three copies
of (1) together with equality of the evaluations are injective on
all $3\cdot24576=73728$ unknowns. The modular kernel vectors are
only an elimination device. The **joint system** itself has a maximal
minor nonzero modulo the prime, hence nonzero in characteristic zero.
All bases and changes here are defined over rationals with denominators
prime to $104729$.

This is an open condition on the first eight momenta and the three
chosen polarizations. Indeed the first five momenta can generically
be used as a basis, and the remaining two spectator momenta can be
chosen with their prescribed sum. Neither of those spectators needs
a special polarization. Hence the desired integrated $C_5$ vanishes
whenever $C_3=0$. Applying the four- and two-vector tests successively
gives $C_7=C_9=0$ as well. Taking the difference of two allowed
cochains proves the claimed restriction.

## Replay

Run with Python and python-flint in this directory.

~~~sh
python3 -B injection.py | cmp - injection.json
~~~


The [independent elimination](../../../../../notes/reviews/2026-12-13-constant-forms.md)
uses a different prime and basis. Its three additional momenta
already balance the five coordinate covectors, so the same injectivity
holds at eight inputs with three forms. At that arity the one-form-count
symbol alone determines a closed cochain satisfying the constant
insertion condition.
