# Independent check of all ordered fourth-order Wilson integrals at finite angle

I checked [the path calculation](../../explore/line-defects/4d-cs-crossing/chambers/path_angle.md),
[the mixed sums](../../explore/line-defects/4d-cs-crossing/chambers/mixed_angle.md)
and [the individual mixed integrals](../../explore/line-defects/4d-cs-crossing/chambers/mixed_individual.md).
Together with the direct and ring evaluations these cover
$24+12+18+3=57$ ordinary ordered chambers of the
[original census](../../explore/line-defects/4d-cs-crossing/fourth/census.md).
The derivative orders at distinct Wilson endpoints can be arbitrary.
The count concerns the transverse two-line problem. Color tensors and the
defining-line corrections are separate calculations. It does not assert a
general evaluation for more vertices or other types of defect.

## An alternative Gaussian derivation of the individual terms

Use (1)–(3) of the individual calculation. On the moving boundary
$p=At$ let $D=z+A^2$ in this paragraph only. Put
$X=R\sin\varphi$, $y=R\cos\varphi$, $s=t\sqrt D$,
$h=(\lambda\sin\varphi+\mu A\cos\varphi)/\sqrt D$,
$k=h'$, $a=\arccos(-h)$.
After differentiating the lower boundary, the two radial integrations in
$-\partial_A I(A,b)$ give
$$
 \frac1D\int_{s,R>0}sR\exp(-s^2-R^2+2hsR)\,ds\,dR
 =\frac{1}{4D}\left(\frac1{1-h^2}
 +\frac{h a}{(1-h^2)^{3/2}}\right).
$$
Indeed this is half the derivative of the quadrant area
$a/(2\sqrt{1-h^2})$, divided by $D$.
Since $1-h^2-k^2=E/D$ and $k'=-h$, the right side is
$$
 \frac1{4E}\left(1-\frac d{d\varphi}
               \frac{k a}{\sqrt{1-h^2}}\right).
$$
The interval $[0,\arctan(1/b)]$ gives the constant $2B_0$ and endpoint
values $2\lambda B_1$ and $2(\lambda b-\mu A)B_2$ inside the
$1/(4E)$ factor. This gives (3), including both signs, before setting
$\mu=\pm c$ or applying $c-\sigma^2\partial_\lambda$.
The normalized first coordinate is $Lt$, so the insertion $c/2-\sigma^2 tX$
gives $L/2$ times that operator. At $c=0$ one has independent quadrant
sectors and the product of first moments gives
$-\pi(1-U/\sqrt{L^2+U^2})(1-b/\sqrt{1+b^2})/(16L)$.
At either sign of $c$ the angular integrals and their derivatives are
dominated on compact transverse intervals by the separated Gaussian with
the quadratic form rescaled by $1-|c|$.

For the mixed sums the radial averages in (4) follow by differentiating
the error function with respect to its coefficient, integrating from
zero, and differentiating a Gaussian scale for the second moment.
The odd part reverses with the sign of one first coordinate. In each
$3\times3$ table the four corners, three row sums and first and last
column sums have determinant $-1$ in the replay order. Hence no color
or symmetry cancellation is required. The moving-pole variation (8)
has a polynomial remainder of degree at most two for a general quartic.

## Checks on the reduction and its end values

* For paths, the full three-variable inverse applied to arbitrary
  boundary terms gives the two claimed first moments. Differentiating
  $(1-\lambda^2)J_t$ produces both the $t^2L^tu$ and $t$ insertions.
  The two $B$ charts give the indicated pole at
  $q^2=-(1-c^2r^2)/\sigma^2$ and $E^2=-K^2/P^2$, respectively.
  The first uses $\sqrt{k^2-1}=|c|(1-a_0^2)/(\sigma(1+a_0^2))$,
  the second needs only $\sqrt r,\sqrt K$ for all differences
  after the $g$ integral. For $C$, the three discriminants in Section 4
  follow directly by expansion. Only the first and one of the last two
  occur within a given sector, so the two rationalizations there suffice.
  A single initial angle and five integrations give length at most six.
* For the mixed cones I checked the split at $wU=1$ and the whole-interval
  use of the $V=w$ term in the aligned sector. In particular $U+w$
  need never meet $w=1/U$ in that sector. At the $B_1$ face, line
  interchange sends the old $U$ to $Lu$ by the sector angles, keeping
  $L$ fixed. The $B_2$ face needs both preimages of each pole.
  All listed values of $\Xi$ and its discriminant pass for both
  orientations, including the crossed endpoint $-z/q$. Pulling the
  earlier words back from a limiting endpoint uses only the leading
  differences of the rational letters. The tangent there is computed
  on the same conic. This avoids a further radical at a generic interior
  base point.
* For the last variable, the seven radicals split the differential
  calculation by sign characters. A product has degree at most
  $2(6+2)=16$ in $b$ before square removal. The two parity changes
  $x=b^2$ produce degrees at most nine. The polynomial reduction
  at a branch point has leading coefficient
  $(1/2-n)f'(p)$ for pole order $n\ge1$.
  The $2d-1$ tree arcs on $Y^2=f$ must retain the loop at infinity.
  A primitive with zero arc periods changes sign around each finite
  branch point and has zero monodromy around infinity, so dividing
  by $Y$ gives a polynomial. The degree bound then forces zero.
  This proves invertibility also for the third-kind direction at
  infinity. The replay checks all $127$ nonempty products at three
  rational parameter pairs, $2691$ connection rows, including all
  parity zeros and the determinant trace identity (6).
* In a varying normalized word, exact variation loses a slot of
  cost at least two and raises a neighbor by at most one. Third-kind
  variation at fixed residue can also give a polynomial slot, losing
  one unit. This proves termination within $18$ steps before the
  final integration, with one-variable coefficients formed using
  ordinary single periods on curves of genus at most four. The
  fixed cube in Section 6 and the uniform angular bounds give local
  domination for the combined integrals. I use common cutoffs and
  the ordinary convergent limit. No assignment to a divergent
  summand alone is needed.

Run in this directory with SymPy and python-flint.

~~~sh
python3 -B 2026-12-13-finite-wilson.py | cmp - 2026-12-13-finite-wilson.json
~~~
