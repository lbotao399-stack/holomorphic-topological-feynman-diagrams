# Lifting a four-vector coefficient and testing the next shift

The same complex used for [seven-slot detection](detection.md) has
an existence statement one degree lower. On seven positive slots
take four vectors, three active field strengths, ten explicit
constant two-forms $f$ and momentum degree $43$.

* Every shear-equivariant normal coefficient on these slots in
  plane and normal determinant exponents $3,10$, closed under
  $\kappa_b W=[b,X]$ for all normal vectors $b$, is the vertical
  restriction of a polynomial $D^-_f$ cycle. The vertical coefficient
  must be positive in all seven slots and have the indicated block
  and slot symmetries.
* After one such lift, the allowed changes of its one-Hamiltonian
  restriction are arbitrary equivariant $\kappa$-closed tests of
  the corresponding weight, positive on the remaining labels and
  of order at least two in the Hamiltonian momentum. After matching
  this restriction the extra linear label can likewise be adjusted
  by equivariant $\kappa$-closed tests with values in $T_f^*$,
  positive on the remaining slots. This uses the actual triangular
  shear action. A change prescribing the plane-area component of
  that linear test can be made first, with the mixed component
  corrected afterwards.
* In degree five the zero test of the same form as
  [seven-slot detection](detection.md) also holds at eight slots
  and ten explicit constants. The proof below includes nine slots
  and nine explicit constants.

These are statements for the lowering differential. Ordinary
transport of the lifted class, and the choice of a primitive
satisfying the displayed conditions, are separate steps.

## Section at the orbit

Use the fixed two-form with kernel $K$, and the three normal
directions $N$ as in
[the ambient comparison](detection.md#comparison-with-the-ambient-differential).
On the orbit take the vertical quotient of $E^q$. On each vector
slot keep its values on vertical vectors, and on each form slot
keep its $W$ coefficient. In this quotient every slot has the
same polynomial module $L_+$ of positive normal vector coefficients,
over the five momentum variables. For a labelled calculation take
all slots exterior first and record the $W$ placements by separate
exterior markers as in [the six-label lift](README.md#polynomial-lift-of-the-restricted-primitive).
The vertical module is the tensor of the seven $L_+$ times the
exterior power of the marker space, at marker degree $7-q$.
The normal action contracts a marker by the row $(z_i(b))_i$.

On the spanning open three normal rows form a split injection into
the dual marker space. Even for a nonfree coefficient module the
joint kernel of these three contractions is the image of their
product. To see this, split off the three marker coordinates using an invertible
minor and take their top exterior product. Thus the required
$\kappa$-closed vertical test at degree four is exactly a section of
$$
        \det N\otimes(E^1_{\rm vert}/N E^0).                    \tag{1}
$$
The argument is intrinsic, so the section is regular over the
whole spanning open. Equality checked on divergence-free waves
with generic normal momenta suffices because the vertical module injects
into that test by the single-slot and balance calculations. In
particular the hypothesis makes no choice of a representative in
the polynomial ring before imposing divergence.

One can also lift (1) with the three contractions vanishing **before
divergence**. Indeed the map
$$
       \det N\otimes N\otimes E^0
               \longrightarrow \det N\otimes E^1_{\rm vert}
$$
is injective by the same splitting. Its invariant first cohomology
is zero by the [fixed-fibre and shear bounds](detection.md#global-cohomology),
which hold through degree two on this source. Hence lift (1) to
an equivariant vertical one-vector section. The section is polynomial
on the balanced base by the same bounds. Use the positive divergence
resolution below to lift it to an equivariant polynomial on unrestricted
normal polarizations, still positive in all momenta. Apply the three
contractions with the normal volume to this polynomial. It now gives
the required vertical coefficient on divergence-free inputs, and
the contraction identities hold on unrestricted polarizations by
the three-dimensional exterior identity. No inversion of a normal
minor in the polynomial answer is required.

## Hamiltonians and the additional linear field

At one vector label the kernel of $E^1\to E^1_{\rm vert}$ has precisely
two layers tensored with the six other $L_+$. These are the square of the
Hamiltonian momentum ideal on $z_i=0$ and the submodule $T_f^*$ at
$p_i=0$. Write $J$ for their sum with extensions retained, including
all choices of the vector label. The normal-action map from
$N\otimes E^0$ is injective **after** projection to the vertical
piece. Therefore (1) fits into the exact sequence
$$
 0\longrightarrow\det N\otimes J
   \longrightarrow \mathcal H^4
   \longrightarrow\det N\otimes(E^1_{\rm vert}/N E^0)
   \longrightarrow0 ,
$$
where $\mathcal H^4$ is the cohomology sheaf of the ambient lowering
complex. The invariant first cohomology of $\det N\otimes J$ vanishes
by the individual plane and extra linear bounds in the global
calculation. This proves equivariant surjectivity, including at
linear vector order. Merely using a normal projection of arbitrary
vector coordinates would not by itself give equivariance.

For a difference with zero vertical value, the one-Hamiltonian
testing map on the kernel is the product of the three contractions
on the remaining six slots. There are three $W$ and three vector
slots there. The kernel of the normal momentum matrix has rank
three, so its top exterior power is exactly this image by the
same splitting. Thus a $\kappa$-closed change with the indicated
Hamiltonian ideal gives a section of the plane quotient of
$\det N\otimes J$. It lifts equivariantly since the invariant
first cohomology of the extra linear submodule is zero.
There is no condition at vanishing Hamiltonian momentum beyond
the square of its ideal and the stated equivariance.

After this change a difference with zero vertical and plane
values depends on the linear vector field only by
$\mathcal L_X f\in T_f$. The six remaining slots again have the
same rank-three contraction description. On the tangent space the
plane area is a stable line, with quotient the mixed entries.
Consequently on $T_f^*$ the functions of the mixed entries form
the submodule, with quotient the functions on the plane-area line.
The two corresponding invariant first cohomologies vanish separately,
so one can prescribe the plane-area restriction first, then adjust
by the mixed submodule. This proves the asserted compatibility
statement for the actual extra linear label. All sheaf calculations
used here take place after the regular sequence comparison, which
retains one extra label at most in degree four.

Finally these sections lift to polynomial cycles. In the
cohomology-sheaf spectral sequence the sole possible outgoing
differential from sections in degree four has target
$H^2(\det N\otimes E^0)$, already zero on invariants. There is no
incoming differential. The comparison from the affine momentum
calculation to the spanning open is an isomorphism in degree four because
the discarded support has depth at least six on each term, and
the graded joint-origin terms vanish. Hence an equivariant section
lifts to a positive polynomial $D^-_f$ cycle as claimed. Its
restrictions agree as actual tests since a lowering boundary on
positive slots vanishes on all of them, including the linear label.
In the last assertion $D^-_f$ changes a positive form slot to a
vector of order at least two.

## Positive divergence resolution for the shear

Here is a version of the shear argument valid with more than seven
slots. It also supplies the pre-divergence lift used above. Write
$P$ for a five-momentum polynomial ring, $\mathfrak m$ for its
positive ideal. At a normal-wave slot use
$$
    0\longrightarrow P[-1]\xrightarrow{z}
         \mathfrak m\otimes E^*\longrightarrow L_+\longrightarrow0,
$$
with $E$ the normal derivative representation. The shift denotes
one power of momentum. The first map inserts $z(u)$, with $u$ the
slot polarization. Tensor these sequences and impose balance.
The resulting resolution is exact in the weights here. Off the
joint normal zero eliminate one slot with nonzero $z$, making
its sequence split and leaving independent slots. At the joint
normal zero use the local cohomology bound below. The same local
argument embeds the balanced products of scalar positive ideals
in the ordinary balanced polynomial ring.

With one Hamiltonian slot first filter by the degree of its plane
momentum $y_0$. At fixed degree the remaining wave momenta are
balanced, with $y_0$ an independent passive argument. To see
this assertion including positivity, eliminate a nonzero normal
slot on each open $z_i\ne0$. There are then independent blocks
and passage to the graded pieces simply sets $y_0=0$ in the active
balance equation. The comparison holds globally in these weights.
In more detail, use the same elimination on the short exact
sequences of successive ideals $(y_0)^l$, with quotient at the
origin in that plane. For the two ideal terms the active normal
slots have free shifts in normal degree at most five each and
the plane ideal adds no normal shift. Quotienting the plane
variable gives the same bound on the last term. At the joint
normal zero, with $n$ normal labels, the support degrees are
therefore bounded by
$$
                   5n-3(n-1)=2n+3.
$$
For this estimate resolve each scalar ideal or $L_+$ on its
independent block first, using the degree-one linear resolution
of length at most four. A divergence-map source uses degree one
and length zero. The plane ideal or its quotient has a resolution
on the plane block alone. Restrict the resolutions to the balanced
base. Higher homology is supported at the joint normal zero by
the split elimination. Taking local cohomology as in
[the point calculation](point.md#integrated-coefficients)
gives both exactness in high normal degree and the displayed
support bound on the ordinary balanced terms. Thus every comparison
on the indicated open extends at those degrees. For the present
tests $n\le9$ and before any divergence resolution the normal
momentum degree is at least $3\cdot6+n-1>2n+3$. Free shifts used
in the estimate already include the degree of each divergence
factor. The same bound applies to the comparison of the product
of positive ideals with the simultaneous kernel of constant
restrictions. Off the joint normal zero this is the independent
slot assertion. At a restriction removing a normal label, apply
the estimate with one fewer active label. For a prescribed extra
linear label there is no plane variable to filter.

Before imposing divergence, the balanced scalar polynomials with
individual positive conditions are stable under the full linear
group of the five momentum coordinates. This holds also for a
product with only some slots required positive. Thus the adjoint
shears in [the Laplacian calculation](shear.md#a-linear-calculation)
preserve these spaces. The calculation applies directly, with
polarizations and the independent Hamiltonian degree as spectators.
At the seven-slot weights all higher shear groups in the
divergence resolution vanish. Consequently degree-zero equivariant
classes lift before imposing divergence. Take the double complex
of the resolution and shear cochains and compute shear cohomology
first. Only the degree-zero row remains, which proves surjectivity
from the degree-zero term of the resolution.

## Eight and nine slots

For $m=8,9$ put $s=18-m$. At vector degree $q$ use $q+s-5$
explicit constant two-forms and momentum degree $39+q$. There
are $m-q$ active forms. Thus the form count is still thirteen.
In particular degree five has $s$ explicit constants. Use the
same restrictions, with up to two plane Hamiltonian or extra
linear labels combined. If all restrictions of a positive
$D^-_f$ cycle in degree five vanish, it is a positive polynomial
boundary.

Here are the changes in the [detection proof](detection.md).
The momentum-origin degree bound is $m+4m-5(m-1)=5$ as before.
The rank-four discarded support has depth at least $m-1$ and
the rank-two nonspanning support depth at least $m$. On the
spanning locus the three good slots give the identical comparison
(1) of that proof. For the fixed-fibre depth estimates the
vertical codimension four becomes $m-3$ and on a single plane
or extra linear support it becomes $m-4$. The joint normal zero
estimate was given above.

It remains to verify the shear weights. After removing the
three contractions in the cohomology sheaf, the exponents on
plane and normal momentum for the all-$W$ term at ambient degree
three are
$$
                    (15-s,\ s-3).
$$
At degree four the vertical term has $(14-s,s-2)$. A plane label
adds one to the first exponent, with its independent polynomial
degree then taken as a spectator. A mixed extra label may require
one ordinary normal and one dual plane index. The source of the
additional normal action into the vertical term removes one
ordinary normal index. Consequently, on the moving scalar
polynomials with their exterior shear letters included, the
normal block weights $\mu$ and plane block weights $\lambda$ obey
$$
                     \mu_3\ge s-3,\qquad \lambda_1\le15-s .
$$
Indeed all remaining polarizations are dual normal indices, and
so can only require extra ordinary normal boxes. A scalar
divergence resolution deletes a momentum and its dual polarization
together. Removing a passive Hamiltonian momentum power can
only decrease the first horizontal part.

For $s=9,10$ one has $\mu_3\ge\lambda_1$. By [Kostant's theorem](https://doi.org/10.2307/1970237) for
the abelian nilradical of the $(3,2)$ block parabolic in
$\mathfrak{gl}_5$, no positive shear degree is possible in such a
weight. Explicitly, decompose the moving scalar polynomials into
irreducible five-variable representations. Their shear cohomology
weights, after adding $(4,3,2,1,0)$, are the shuffles of the strictly
decreasing shifted highest weight preserving the two internal
orders. Cohomological degree is inversion count. The inequality
forces the concatenated shifted weight to be strictly decreasing,
hence inversion count zero. This applies to the balanced ideal
modules by their full linear stability as proved above. The
divergence resolution and the plane filtration therefore give
the required vanishing, including the submodule and quotient of
the extra linear label. The same two off-diagonal tests of total
degree five are zero, completing the proof.
