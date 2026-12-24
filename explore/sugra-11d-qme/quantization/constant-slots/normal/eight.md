# The shear connecting map at eight constants

The [positive polynomial detection](extension.md#eight-and-nine-slots)
continues to $s=8$, with $m=10$ slots, five vectors and five active
form arguments. At this step the extra linear slot must retain its
extension between the scalar and the mixed components.

Keep the same $E,H$ for normal and plane derivative labels. The
positive divergence resolution of the preceding proof applies. Here
on all normal waves the momentum degree on the all-$W$ source
is $3\cdot5+10=25>2\cdot10+3$. With a single plane or extra
linear label the degree is at least $3\cdot6+9-1>2\cdot9+3$.
The source with one more normal action has degree
$3\cdot6+10-1>2\cdot10+3$. At the full ten-slot momentum origin
the same degree bound five as before applies. The fixed-fibre
depth estimates only increase with $m$.

## The possible inversion

For the all-$W$ term $\det N\otimes E^0$ in ambient degree
three the required plane and normal exponents are $7,5$.
We need degree two in sheaf cohomology, and there are no positive
fibre terms through degree two. On the scalar divergence resolution
the normal block has least part at least five and the plane block
has first part at most seven. After adding $(4,3,2,1,0)$, only
positions three and four can be inverted. Indeed the second entry is at
least eight, the fourth at most eight, the third at least seven
and the fifth at most seven. Ties cannot occur in a Kostant
weight. Hence no shear cohomology in degree at least two
contributes, which suffices even with the negative degrees of
the divergence resolution.

At ambient degree four the vertical term before the quotient has
exponents $6,6$. One plane Hamiltonian allows plane first part
at most seven, with normal least part at least six. The additional
normal action in the denominator allows normal least part five
with plane first part at most six. Each case forbids a strict
inversion after the shift. Only the extra linear label remains.

## The tangent extension

At a fixed plane the tangent space to the nonzero decomposable
two-forms consists of the plane area direction and the mixed
directions. The functions on it, in the slot conventions relative
to the plane area, have an exact sequence
$$
         0\to E\otimes H^*\to T_f^*\to\mathbb C\to0 .
$$
The unipotent shears act trivially on both ends. Their differential
on a chosen scalar lift is the identity pairing between their
cochain letters $t_{i\alpha}$ in $E^*\otimes H$ and the mixed
entries $b_{i\alpha}$ in $E\otimes H^*$. This follows by pulling
a mixed form back by a normal displacement linear in the plane
variables and taking its plane-area component. Choose the dual
mixed basis to absorb the common sign. Thus the connecting map
from a shear-invariant polynomial $v$ is represented by
$$
              \sum_{\substack{i,\alpha\\\text{normal and plane labels}}}
                      t_{i\alpha}v\otimes b_{i\alpha}.             \tag{1}
$$

On a term of the scalar divergence resolution take an irreducible
five-variable representation with highest weight $\gamma$.
The other normal polarizations are passive dual factors, including
only those still present at that resolution step. By Kostant the
degree-one weight on the polynomial representation is
$$
       (\gamma_1,\gamma_2,\gamma_4-1,
                           \gamma_3+1,\gamma_5)
$$
in normal and plane blocks. To contribute with $E\otimes H^*$ at
plane determinant six requires $\gamma_3+1=7,\gamma_5=6$. Hence
$\gamma_3=\gamma_4=\gamma_5=6$. The ordinary normal factor $E$
must add its box in the third row to bring the least part five
up to six before the passive dual factors. These two Pieri branches
are unique. The resulting block type is precisely
$$
                    (\gamma_1,\gamma_2,6,\,6,6),
$$
the scalar shear-invariant type on the same representation.

The connecting map hits this entire type. Take a highest vector
$v$ in the five-variable representation. Its $b_{31}$ coefficient
in (1) is $t_{31}v$. This shear one-cochain is closed and killed
by the adjoint differential, since the latter gives $E_{4,3}v=0$ by
$\gamma_3=\gamma_4$. It is nonzero, hence not a boundary by the
positive Hermitian product. The connecting map is equivariant,
so the unique target branch is hit. This argument takes place
before the passive polarizations and thus applies on every copy.
Higher degrees on the mixed component vanish by the same
one-inversion bound as in the all-$W$ calculation. Therefore
the full extra linear module has no positive shear cohomology
in the required weights. The degree-two test on the denominator
and the degree-one test on the numerator of the ambient
degree-four quotient both vanish. This proves detection at eight.

## Lowering primitives

For each of $s=10,9,8$ in the degree-five test the degree-four
complex has $s-1$ explicit constants. The [existence proof](extension.md#section-at-the-orbit)
for a positive vertical $\kappa$-closed coefficient works there
with $m=18-s$ slots as well. The preceding estimates give exactly
the needed groups, namely first cohomology on the normal-action and
plane-plus-linear kernels and second cohomology on the all-$W$
term. The product of the three contractions now has marker
degree $m-4$ on the vertical test. With one nonvertical label
the remaining $m-1$ normal momenta have kernel dimension $m-4$,
so the same top exterior comparison applies to the kernel.
The positive divergence resolution on the preimage with a
single vertical vector has no positive shear terms. At $s=8$
the assertion for the extra linear label uses its complete
equivariant section. The proof of (1) does not permit prescribing
an arbitrary scalar component of that label independently.
