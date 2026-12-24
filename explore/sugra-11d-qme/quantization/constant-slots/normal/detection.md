# Detection on the rank-two orbit with positive slots

Let $f$ be a constant two-form in five dimensions and consider the
[lowering differential](../lowering.md)
$$
              D^-_f F=-\partial\iota_X f,\qquad D^-_f X=0 .
$$
Use balanced symbols with seven slots, all differentiated. At vector
count $q$ take $6+q$ copies of $f$ and $39+q$ momentum derivatives. Here
the $7-q$ field strengths are already extracted. The determinant
exponent is
$$
                    (39+q+2\cdot13-q)/5=13 .
$$
Take special-linear invariants and the prescribed slot symmetries.
For a cycle at $q=5$ it suffices to test the following restrictions
at nonzero decomposable $f$. Use a plane and complementary three-space
$K=\ker f$, with the plane area $f$ and complementary volume $\nu$.

* A normal vector label is $X_i\in K$ at momentum $p_i=(y_i,z_i)$,
  $z_i(X_i)=0$. A form label is represented by $W_i$ with
  $F_i|_K=\iota_{W_i}\nu$. At $z_i\ne0$ it ranges over
  $z_i(W_i)=0$.
* In place of up to two normal vector labels one can use plane
  Hamiltonian labels with $z_i=0$, $\iota_{X_i}f=p_i$, or
  traceless linear vector fields. A linear insertion means the
  order-one coefficient at zero momentum.

If all these restrictions vanish, the cycle is a polynomial image
of $D^-_f$ at $q=4$, with the same positive condition on all seven
slots. For a given restriction, normal momenta may be taken generic
and the remaining plane momenta arbitrary subject to balance.
The plane test is used after the corresponding normal test, and a
linear insertion after the tests having fewer such insertions.

## The open set for the calculation

Work over the affine space of balanced momenta and $f$. First take
the full graded modules of positive slots and let the differential
act with coefficients in this ring. The symbol for a vector at a
single momentum $p$ is the module of covectors modulo multiples of
$p$. For a closed two-form it is the syzygy module of $p$, presented
by the entries of the two-form on $p\wedge\eta$ with $\eta$ a
potential. Both modules have linear resolutions generated in degree
zero when two-forms are counted after extraction. Truncation to
positive order gives a linear resolution generated in degree one,
of length at most four, by the exact sequence with the constant
quotient. The tensor of the resolutions remains exact after balancing.
Off the joint origin eliminate any nonzero slot, where the module
is locally free. Before balance, depths at the joint origin add
to at least seven, so the five total momenta are regular there
as well. The balanced free shifts at homological index $i$ are
$7+i$, $i\le28$. In particular local cohomology at the joint origin
has momentum degrees at most $7+28-30=5$ by the free resolution.
The selected degrees all exceed this. We can remove that origin
even for cohomology with support.

On the rest remove $f=0$ and the closed incidence where some
nonzero vector is killed by $f$ and every momentum. The first
locus costs ten dimensions. At rank four put
$\iota_D\Omega=f\wedge f/2$, using the fixed volume $\Omega$.
The second locus is the vanishing of all $p_i(D)$, of codimension
six by balance. Specifying $b$ zero momenta increases its codimension
by $4b$. At rank two the second locus is failure of the $z_i$ to
span $K^*$. Its codimension with $b$ specified zero momenta is
$$
                 3+5b+\max(0,4-b)\ \ge\ 7+4b .
$$
The projective dimension of each term is at most $4b$ at the
corresponding points, by the same elimination of a nonzero slot.
Every term thus has support depth at least six on the removed locus.
The support exact sequence injects degree five hypercohomology into
that on the remaining open. All these comparisons preserve the two
gradings with their differential shifts. Taking special-linear
invariants and homogeneous components is exact.

On the rank-four part of this open some $p_i(D)$ is a unit.
The substitution $X_i\mapsto(f\wedge F_i)^\sharp$ in this slot
is a homotopy up to the factor $p_i(D)$, by the single-slot
identity in the [normal lift](README.md). It preserves positive
slots. Only the rank-two orbit with the normal momenta spanning
can carry cohomology sheaves.

## Single slots on the rank-two orbit

Let $L$ be the module of normal covectors modulo multiples of $z_i$
over the momentum ring in $y_i,z_i$, and let $L_+$ impose positive
degree. On the rank-two orbit a single slot has degree-zero
cohomology $L_+$, evaluated on $W_i$. Indeed its potential
coefficient is a vector annihilated by $p_i$. Contraction with
$f$ must be a multiple of $p_i$, hence zero because its normal
part is zero. The remaining normal coefficient is in the kernel
of $z_i$. The Koszul presentation in the three normal variables
identifies it with $L$, using $W_i$. This identification preserves
the degree measured after form extraction. In particular the
induced evaluation is polynomial also when $z_i=0$.

In degree one the cokernel has successive pieces
$$
  L_+,\qquad (y_i)^2\text{ on }z_i=0,\qquad
                T_f^*\text{ on }p_i=0 ,
$$
where $(y_i)^2$ is the square of the ideal of plane momenta and
$T_f$ is the tangent space of the nonzero decomposable two-form
orbit. To see this first allow all orders. Restricting vector
coefficients to vertical vectors leaves $L$. The remaining plane
covectors are taken modulo the plane area applied to all plane
vectors $v$ with $y_i(v)$ in the ideal of the normal momentum.
The multiple of $p_i$ used to remove a normal coefficient parallel
to $z_i$ contributes zero to this quotient. Evaluating on the
Hamiltonian vector gives exactly the ideal of $y_i$ on $z_i=0$.
Positive vector order truncates this to its square. Positive form
order then removes the incoming map from constant forms into the
first vector order. Its image consists of the functions on linear
fields obtained by evaluating a constant form coefficient on
$\mathcal L_X f$. This image identifies with $T_f^*$, of dimension
seven from the plane area and six mixed entries. It is killed by the
momentum ideal. The scalar and mixed parts have a triangular shear
action. This explains why a test just at nonzero momenta in the
seven slots would be insufficient.

Take the cohomology of the tensor on this orbit and denote it by
$E^r$ at vector degree $r$. It is the tensor of the single-slot
cohomologies with the indicated gradings. Indeed after eliminating
one slot with nonzero $z_i$ its single-slot splitting is locally
free. The other slots have independent momentum coordinates. The
same argument preserves the stated filtrations. In a graded piece
the vertical factors have no torsion, by the three-dimensional
divergence presentation on each remaining block. This applies on
the support of each of the plane or linear labels as well, using
a nonzero normal slot for elimination. Thus the successive tests at
generic momenta on the respective supports detect these sections.

## Comparison with the ambient differential

Locally put $f$ in plane block form with a varying normal skew block.
The three entries of that block cut out the orbit. In a slot with
nonzero $z_i$, the same elimination as in the
[projective calculation](../lowering.md#cohomology-sheaves) leaves
a scalar differential on two coordinates, the scalar being $p_i(D)$
up to a unit. Choose three such slots with independent normal
momenta. Their three scalars form the regular sequence of normal
parameters. The three Koszul comparisons can be tensored with all
the other slots. Their graded modules are flat in these parameters,
as is seen in the original fixed momentum coordinates. Thus
ambient cohomology restricts injectively to the cohomology of the
complex on the orbit. This injection is of sheaves, before taking
global cohomology.

Write $N$ for the three normal directions. Differentiating the
differential gives their exterior action on $E$. In directions
$\iota_b\nu$, with $b\in K$, its evaluation replaces a $W_i$
by $z_i(b) X_i$, up to a common sign. In particular the output of
each such replacement is on a vertical slot. This also follows
by evaluating $-\partial\iota_X\iota_b\nu$ on $K$ using
$z_i(X_i)=0$. Its positive-order input gives no extra linear label.
Tangent derivatives act trivially by differentiating the restricted
complex along the orbit. Frame changes alter the derivative by a
commutator and have no effect on cohomology. The three chosen good
slots give a free exterior factor over $N$, by the triangular
argument of the projective calculation. Consequently ambient
cohomology starts at three and its image in $E^{3+r}$ is
$$
              \det N\otimes(E^r/N E^{r-1}) .                   \tag{1}
$$
The displayed notation uses the exterior action to embed this
space. In particular the pieces at five can carry at most two
Hamiltonian or extra linear labels, and the piece at four uses
the injective map $N\otimes E^0\to E^1$.

## Global cohomology

For total degree five the possible contributions away from sections
are
$$
 H^2(\det N\otimes E^0),\qquad
 H^1(\det N\otimes (E^1/N E^0)).
$$
For the second group use $H^1$ on the numerator and $H^2$ on the
image of $N\otimes E^0$. We verify each vanishing after taking the
specified invariants and gradings.

First work at a fixed $f$. On its affine balanced momentum fibre
the complement of the normal spanning locus has codimension four.
For $E^0$ and the vertical part of $E^1$, at a point with $b$
zero whole momenta and $a$ additional zero normal momenta the
codimension there is at least
$$
        5b+3a+\max(0,4-a-b)\ \ge\ 4+4b+2a .
$$
At these points the modules have projective dimension at most
$4b+a$, by eliminating a nonzero normal slot. The joint zero of
all normal momenta can be omitted by the high normal degree
calculation in [the shear proof](shear.md#positive-vector-slots).
For a plane or extra linear piece use the same estimate on its
support with six remaining normal slots, replacing four by three
in the codimension bound. For the plane ideal one may first use
the full polynomial ring in its plane momentum and the quotient
by its square, or resolve the ideal itself. The momentum of this
plane slot is independent after balancing at any nonzero normal
slot. Thus depth at least four, or three for the last two pieces,
suffices in each case. On the spanning open the fixed-fibre higher
cohomology through degree two for $E^0$ and degree one for $E^1$
vanishes. Sections are the corresponding global polynomial tensors
in the weights being used.

It remains to account for varying $f$. Special-linear equivariant
cohomology over the decomposable orbit is computed at one $f$ by
cohomology of its stabilizer acting on the fibre cohomology. This is
the [homogeneous-space calculation](../../../curvature-coupling/third-order/constant-forms/tate.md#3-weight-and-depth-tools). To apply it,
pull back to the group times the fibre and use the descent
resolution of the stabilizer torsor. The reductive plane and normal
parts take invariants exactly. The radical is the additive group of
six shears, with its ordinary exterior cochain calculation. There
are no unspecified positive fibre degrees by the preceding bounds.

For explicit weights, before removing $\det N$ in (1), vector degree
$q'$ has $7-q'$ form slots and $6+q'$ explicit copies of $f$. Each
normal form label contributes a normal determinant in converting it
to a vector, and each explicit $f$ a plane area. Thus its vertical
plane and normal exponents are $7-q'$ and $6+q'$, respectively.
Removing the three simultaneous normal actions removes a single
normal determinant, by their three linear $z_i(b)$ factors.
At $q'=3$ this gives plane exponent four, normal exponent eight. At $q'=4$ the exponents are three and nine. A Hamiltonian label
adds one to the plane exponent on replacing its vector by the
Hamiltonian momentum. An extra linear label may require one
ordinary normal index and one dual plane index. The source with
one more normal action at $q'=4$ can require one fewer normal
index, since this action multiplies by one $z_i$. These are exactly
the bounds of [the shear estimate](shear.md#a-linear-calculation).
It gives zero invariant higher cohomology in the indicated degrees.
This proves the claimed vanishings.

Only the section in degree five remains. Its zero restrictions imply
that it vanishes by (1) and the single-slot descriptions. The
injection from the affine calculation then proves polynomial
exactness. Since the affine complex itself used positive generators,
the primitive is positive simultaneously on all slots. Taking the
homogeneous summand, slot symmetries and special-linear invariants
preserves exactness.
