# Normal transport with ten constant two-forms

Use the [rank-two tests](../normal/detection.md) at eight slots.
There are five vectors and three labelled fields $W$, each the
normal part of a field strength via the normal volume. Take $e$ extra
linear vectors and $k$ plane Hamiltonians, with $e+k\le2$. Work on
the graded piece after the preceding restrictions vanish. In a
linear label take the plane-area part first, then the mixed
quotient. Let $g\le e$ count mixed labels. All remaining vectors
$X$ have positive order, the Hamiltonian scalar momenta have order
at least two, and the $W$ may have any order.

At these degrees every invariant normal transport cocycle has an
invariant polynomial primitive with the same order conditions.
The primitive has $7-e$ moving labels including the $k$ Hamiltonians.
In particular for $e=2$ the cocycle vanishes. This calculation
allows undifferentiated $W$ in the primitive.

## Reduction to three normal variables

Let $y_i,z_i$ be the plane and normal momenta. Use the
[double complex](../normal/shear.md#passing-to-invariant-primitives)
of normal transport and the shear $y_i\mapsto y_i+z_i C$.
At shear degree $j$ the diagonal has $8-e-k-j$ normal waves.
Three are labelled $W$. The other $5-e-k-j$ carry the exterior
vector arguments. Ten explicit plane areas and three normal
volumes leave plane and normal determinant exponents $3,10$.
Every Hamiltonian adds one to the plane exponent. Each mixed
label supplies one ordinary normal and one dual plane index.
Each shear letter supplies the opposite pair. Thus the horizontal
momentum degree and active normal weight are
$$
                 6+2k+g-j,\qquad 30+j-g.
$$

Eliminate the plane momentum of one $W$ by balance. Filter by
the number $t$ of $X$ slots with a positive plane derivative.
On splitting a bracket this number cannot decrease. At fixed
number every such slot receives all its plane derivatives on
one of the two fields, so acts as an adjoint coefficient.
In a merge into a $W$ all the plane derivatives must stay on that
$W$. These rules include the eliminated slot by additivity of its
momentum. Thus the preserving differential is the ordinary
three-dimensional transport of [integrated coefficients](../normal/point.md#integrated-coefficients)
with vector degree $h$, number $r$ of ordered adjoint arguments,
and determinant exponent $d$ given by
$$
 h=5-e-k-j-t,\qquad r=3+t,\qquad 3d=30+j-g.
$$
Here $0\le j\le5-e-k$ and $0\le t\le5-e-k-j$. The remaining vectors
have positive normal order, while the ordered arguments have
arbitrary normal order. Horizontal multiplicities and symmetries
select summands of this calculation.

Insertion of a traceless linear normal field kills the nontrivial
$SL_3$ types on cohomology. Hence $j-g$ is zero or three, and the
only necessary ranges are
$$
 \begin{array}{c|cc}
 d & r & h+r\\\hline
 10 & \ge3 &\le8\\
 11 & \ge3 &\le5
 \end{array}
$$
with $h\ge0$. In the second row $j\ge3$.

## Point coefficients

Let $E$ be the normal derivative representation. The gradient
sequence in the [integrated calculation](../normal/point.md#integrated-coefficients)
works also at $d=10$, since its degree bound $h+6$ at the origin
is below $3d+h+r$. The third term of that reduction can be
iterated $m$ times for $0\le2m\le h$. At that step the integrated
data are
$$
         h'=h-2m,\qquad r'=r-m\ge1,\qquad d'=d+m.
$$
It suffices to test the following pairs of point degree and tensor
with $r'-1$ remaining labelled arguments,
$$
       (h',\Lambda^2E^*),\qquad (h'-1,\Lambda^3E^*) .
$$
Omit negative degrees. For either point degree $l$, the possible
strict degrees are $l,l-3,l-5$ from the linear algebra
$\mathfrak{sl}_3$, whose primitive cohomology generators have
degrees three and five. Denote a nonnegative strict degree by $i$.
Keep the Taylor orders of $b=\min(2,r'-1)$ ordered arguments
as a filtration, leaving $a=r'-1-b$ active labelled fields on the
preserving page. A surviving strict highest weight has first part
in
$$
 \begin{array}{c|c}
 \Lambda^2E^* &[d',d'+b+1]\\
 \Lambda^3E^* &[d'+1,d'+b+1].
 \end{array}
$$
Indeed the two frozen momentum strips have third part zero.
Their $b$ dual labels and the tensor lower that part by at most
$b+1$, with a compulsory decrease by one for the determinant
dual. Take the complementary weight for the determinant of
exponent $d'$.

The two integrated rows give $i+a\le5$. The upper endpoint for
the first part is at most $13$ for $i+a\ge3$, and at most $14$
otherwise. In detail, at $d=10$ one has $m\le2$. For $m=1$ the
sum $i+a$ is at most two if $r\ge4$, while $r=3$ gives $b=1$.
For $m=2$ one has $r\le4$, $b\le1$ and $i\le1$. At $d=11$
one has $h\le2$, $i+a\le2$ and $m=1$ forces $r=3$.
The range at $14$ is covered by the
[lower-degree point calculation](../normal/point.md).
In first parts $10$ through $13$ apply the
[strict calculation](../normal/five.md).

Only strict degrees four and five can remain. They occur at
$d=10$, $m=0$, $b=2$, with no shift from linear cohomology.
The sole degree-four term with $\Lambda^3E^*$ would have
$a=0$ and first part at least eleven, excluded by the strict
calculation. All other possibilities are
$$
 \begin{array}{c|c|cc}
 h&r&i&a\\\hline
 4&3&4&0\\
 4&4&4&1\\
 5&3&5&0
 \end{array}
 \qquad \text{with }\Lambda^2E^* .
$$
The [four-vector tests](four.md) and the
[five-vector test](two-waves.md) remove these terms by restoring
the action on both frozen arguments. Consequently all ordinary
transport groups on the diagonal vanish.

## Descent through the shear degree

A shear-invariant cocycle therefore has a total primitive. To
remove its positive shear components use the
[positive divergence resolution](../normal/extension.md#positive-divergence-resolution-for-the-shear)
on the normal waves. Allow unrestricted $W$ by replacing its
positive ideal by the full polynomial ring. This only decreases
the free shifts. With $n$ normal labels the normal momentum
degree $30+j-g+n$ exceeds $2n+3$ at the joint normal zero.
Hamiltonian momenta can be kept independent by eliminating the
plane momentum of an unrestricted $W$. Its divergence equation
depends only on normal momentum. Thus before imposing divergence
the remaining scalar momentum spaces are stable under the full
linear group on the five components, with the Hamiltonian
momenta spectators. Only the positive $X$ slots require the
individual momentum ideals.

On the scalar resolution the least normal part of the moving
polynomials is at least $10-g$. All polarizations and exterior
shear factors supply dual normal indices. A divergence relation
removes one momentum and one dual index together. The moving
plane degree is at most $6+2k+g-j$. For $j>0$ one has
$$
          (10-g)-(6+2k+g-j)=4-2(k+g)+j\ge j>0 .
$$
The [shear Laplacian](../normal/shear.md#a-linear-calculation)
gives zero positive shear cohomology on every term and hence
on the resolved module. Subtract a total boundary at the largest
positive shear degree of the primitive and descend to degree
zero. Projection to block and slot symmetries gives the claimed
invariant primitive. With $e=2$ it has five moving labels, so
the plane rows have only one coordinate each modulo shear on
the spanning open. They cannot carry a positive second row
as required by the plane exponent three. The primitive then
vanishes identically.
