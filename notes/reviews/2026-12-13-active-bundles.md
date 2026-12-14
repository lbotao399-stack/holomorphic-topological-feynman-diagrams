# Independent check of the elementary active numerators

I checked the [pole and cubature proof](../../explore/five-d-cs-costello/order-six/planar/triangle/active_poles.md)
and recomputed the individual reduced numerators modulo $100000213$
by different evaluation and quadrature formulas. The checks are
internal. They do not replace the rational certificates.

* The absolute estimate is per disk. On a dyadic length box the
  determinant weight has maximum to minimum ratio at most
  $2^{b(b+5+j)+(b-1)|k-3/2|}$. After fixing the length section,
  no two distinct homogeneous monomials coincide. Rescaling
  the box to the unit product and using its polynomial $L^1$
  norm therefore proves individual absolute convergence.
* In particular every length degree at size five is at most
  nine. Let it alone tend to infinity in another length section,
  keeping all remaining lengths between one and two. The
  denominator grows at most as the length to power $21/2$
  by multiaffinity. An exponent at least ten would contradict
  convergence. The same bound holds after the three integrations
  for an unsplit length.
* The degree count in the three split ratios uses the constant
  displacement columns of the position equations. Each side
  direction occupies at most five independent rows. Its own
  ratio column uses one of them unless assigned to the
  differentiated area. In that case the area derivative loses
  its extra length degree. This gives the claimed individual
  degree six and total degree ten.

The [modular calculation](2026-12-13-active-bundles.py) recovers
the faces of each elementary disk from the three-cycles, in
positive order starting from the exterior edge $01$. It uses
the [full inverse Laplacian expansion](../../explore/five-d-cs-costello/order-six/planar/triangle/separating_tail.md),
before taking either pole. For the two blocks of equilibrium
rows $H$, use a reversed-column nullspace basis, then the ten
rows of $H$ itself for the complementary directions. The wedge
factor is $\det(HH^{\mathsf T})$ divided by the determinant
of this assembled frame with radial row first. The remaining
numerator multiplier is $U^8$ after accounting for the two
position blocks. All these calculations are in the finite field.

To evaluate on a divisor, interpolate in the chosen length
from $1,\ldots,10$, checking at $11$. For the three bundles
use the tensor product of four-node Gauss rules. In the centered
variable the node squares are $(15\pm2\sqrt{30})/35$, each
node with probability weight $(18\mp\sqrt{30})/72$. All three
square roots exist in the field. The program checks degrees
zero through seven separately. This gives 64 evaluations per
length setting on a different grid from the rational cubature.

The calculation matches all twelve bare values, the first
listed specialization on each determinant for every representative,
and all 36 summands after integration. The [receipt](2026-12-13-active-bundles.json)
records these 36 residues in the order positive, $U=0$, $D=0$.
The unlisted individual length specializations are outside
this independent replay.

~~~sh
python3 -B notes/reviews/2026-12-13-active-bundles.py | cmp - notes/reviews/2026-12-13-active-bundles.json
~~~
