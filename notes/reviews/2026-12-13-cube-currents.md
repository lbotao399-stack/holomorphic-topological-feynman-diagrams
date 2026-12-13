# Review of the full first currents on the two cubes

The [earlier review](2026-12-13-bulk3-angular.md) checked four bare
kernels and both free entries on graph 307. This continuation checks
the [remaining cube computation](../../explore/circuit-general/bulk3-angular/direct_286.md)
and gives a separate proof for arbitrary supported source frames.
All indices below are zero-based. The word is a product of positive
current components. A common sign at a fixed order does not change
its rational span.

## A direct test on all 16 edges

Write $x,y,z$ for the injections at vertices 8, 9, 10 in the
specified direction. The injection at 11 is $-x-y-z$. Remove the
common fifth power of the source determinant, which is nonzero on
the frames under consideration. Each current on an edge then gives
a coefficient row
$$
 xA+yB+zC
$$
on $1,\zeta(3),\zeta(5),\zeta(3)^2,\zeta(7)$, with $A,B,C$ the
three stored entries. In the linear coordinates
$r=x+y$, $s=y+z$, $t=y-x$, it is
$$
 r(A+B-C)/2+sC+t(-A+B-C)/2.
$$
I used all 16 rows on each cube with the three blocks displayed
side by side in 15 columns. Include the bare row separately in each
block, padding the other blocks by zero. These three additional rows
are available even before specializing the direction. For example,
adding the outward incidence sums at 8 and 9 yields $r$ times the
bare row. The two other combinations follow the same way.

| Graph | Rank in 15 columns | First block | Second block | Third block |
|---|---:|---:|---:|---:|
| 286 | 7 | 2 | 3 | 2 |
| 307 | 5 | 1 | 2 | 2 |

The three-dimensional second block on 286 includes a cancellation.
In the notation of the [cube calculation](../../explore/circuit-general/bulk3-angular/direct_286.md),
the bare multiplier $K$, the source-10 coefficients $A,C$ on edges
5 and 11, and the source-9 coefficient $D$ on edge 15 satisfy
$$
 8D=-K+4A+12C.
$$
I checked the identity in all five columns.

The total rank equals the sum of the three block ranks. The full
row space is contained in the direct sum of the individual row spaces,
so equality of dimensions gives equality of spaces. One can thus
isolate **any** of the blocks by rational combinations of original
edge rows. Upon specialization, each nonzero coordinate contributes
its entire row space, and zero coordinates contribute nothing.

The [review program](verify_20261213_cube_currents.py) evaluates
all seven nonempty supports by taking the ranks of the corresponding
stacks. The last three columns add just the bare multipliers of
the indicated graphs. Each such multiplier is available at the
specified nonzero direction by dividing a signed vertex current sum
by a nonzero injection.

| Nonzero coordinates | 286 | 307 | Pair | Pair with 236 | Pair with 288 | All four |
|---|---:|---:|---:|---:|---:|---:|
| $r$ | 2 | 1 | 3 | 4 | 4 | 5 |
| $s$ | 3 | 2 | 5 | 5 | 5 | 5 |
| $t$ | 2 | 2 | 4 | 5 | 5 | 5 |
| $r,s$ | 4 | 2 | 5 | 5 | 5 | 5 |
| $r,t$ | 3 | 2 | 5 | 5 | 5 | 5 |
| $s,t$ | 3 | 2 | 5 | 5 | 5 | 5 |
| $r,s,t$ | 4 | 2 | 5 | 5 | 5 | 5 |

For a fixed positive length and a prescribed ordered direction list,
retain one position and fill all others with the incidence identity
equal to one. Doing so separately at every position provides the
union of their active blocks. Thus the ranks above are lower bounds
on the corresponding longer-word coefficient spaces using this union.
No upper bound below five for a repeated higher moment is inferred.

In particular, for the two cubes alone the five-generator rational
span is attained whenever the directions are neither all multiples of
$(1,1,-1)$ nor all multiples of $(1,-1,1)$. This includes every list
containing two distinct components of a nonsingular frame. With all
four graphs every nonempty ordered list works for every nonsingular
rational frame. The reverse inclusion follows from the
[angular bound](../../explore/circuit-general/bulk3-angular/README.md).
Singular frames give zero by the original determinant factor. These
are equalities of rational spans. The ranks in the table refer to
coefficient matrices, without assuming independence of the constants.

## Sharp span with all marks on one fixed edge

There is also a lower bound requiring **no variation of the marked
edge**. Fix either $8\to9$ or $10\to11$ on all four graphs.
At every positive order the five generators are attained in rational
span using only that one edge, allowing the component choices to vary.
Alternatively one may prescribe the entire ordered component list and
use the same finite family of integer source frames across the four
graphs. The following calculation needs only $m+1$ frames at order $m$.

I rebuilt all four original numerator polynomials, before any shares
were integrated. In ordinary resistance volume their monomial counts
are 3,262, 1,200, 2,497 and 3,933, respectively. Each of the 10,892
monomials has power **four on both marked edges**, hence Schwinger
index five on either edge. Denote the chosen resistance by $u$, fixing
an exterior scale. Write the tree-complement polynomial as
$U_0+uU_1$. The unit dipole from tail to head gives current
$\rho=U_0/(U_0+uU_1)$ on this edge. Any current in another direction
there has the form $Y=N_0/(U_0+uU_1)$ with $N_0$ independent of $u$,
since trees omitting the edge send no current over it.
For nonnegative integers $k,j$ the entire conditional integral in
that resistance is
$$
 \int_0^\infty \frac{u^4 N_0^k U_0^j\,du}
  {(U_0+uU_1)^{8+k+j}}
 =U_1^{-5}U_0^{-3-k}N_0^k
   \frac{4!\,(2+k+j)!}{(7+k+j)!}.
$$
This also applies to products of different direct currents using the
product of their numerators. With $K[W]$ denoting the oriented integral
with insertion $W$ and $(b)_n=\prod_{i=0}^{n-1}(b+i)$, it gives
$$
 K[\rho^m]=\frac{(3)_m}{(8)_m}K[1],\qquad
 K[Y\rho^{m-1}]=\frac{(4)_{m-1}}{(9)_{m-1}}K[Y].
$$
This confirms slot 47 of 286 by an integral over the actual original
numerator.

In the unit frame the dipole on $8\to9$ uses the difference of the
first two components, and the dipole on $10\to11$ uses the third
component. Choose $Y$ to be the second component. Its coefficient row
on 307 equals $-F$ or $F$, respectively, where $F$ is the second
component on $10\to11$. Put the four bare rows in increasing graph
order and append $F$. The determinant is
$$
 -\frac{706166458271248690868877346547}
 {9257286061550724433628310511747596288000000000000000}.
$$
The two nonzero factorial ratios thus yield the single-edge claim by
multilinearity.

To prescribe all component indices as well, let $\sigma$ be
$(1,-1,0)$ for the first edge or $(0,0,1)$ for the second. Write
$e_0,e_1,e_2$ for the three unit coordinate rows. At positive integer
$h$ use the source frame whose component $a$ at sites 8, 9 and 10 is
the row
$$
 R_a(h)=\sigma+h(2e_1+e_a).
$$
Balance the source at 11. The determinant of this frame is
$h^2(3h+\sum_i\sigma_i)>0$. Divide out its fifth power. The resulting
word integral on the fixed edge at order $m$ is a polynomial in $h$
of degree at most $m$. Its constant term on each graph is
$K[\rho^m]$. Its linear term sums the single replacements of a dipole
slot by the direct current with injection $2e_1+e_a$, keeping the other
$m-1$ slots equal to $\rho$. The values at $h=1,\ldots,m+1$ recover both
coefficients by rational interpolation.

For each replacement I computed the determinant with the same first
four bare rows, putting that replacement's first current on 307 in
the last row, and divided by the displayed determinant. The ratios in
component order $0,1,2$ are
$$
 (-3,-3,-4)\ \text{on }8\to9,\qquad
 (1,3,2)\ \text{on }10\to11.
$$
At either edge they have one strict sign. Their sum over the prescribed
list cannot vanish. Including the factorial ratios preserves this
nonvanishing, which proves the claim for any prescribed list. This
last construction varies the frame. It makes no assertion that a
single fixed frame at a single fixed edge suffices for a prescribed
list.

## Independent integration checks on 286

The [receipt](2026-12-13-cube-currents.json) extends the
[original-density and real Euler checks](2026-12-13-bulk3-angular.md)
to the four additional inserted integrals. I used the SHA-256 matched
scalar and plane archives. The two original inverse-chart cubatures
agree at both terminal points for each insertion. All 97,275 new
scalar monomials satisfy strict convergence, with minimum margin one.
The 90,562 new plane monomials give 28 zero Laurent coefficients of
negative degree and four matching finite parts, with each linear
identity recombined in the original calibration rows. The real
integral shares the angular plane formation and the low-level scalar
calibration with the preceding work.

All 228 conservation and symmetry rows, including zeros and
repetitions, vanish. Their rank is 43. Fixing the bare value, the
four computed integrals and the dipole entry gives rank 49. Independent
Euler–Maclaurin bounds give 33 negative and 16 positive signs,
including the bare value. The original slot record and the earlier
bare calculation agree.

Run the following command from the repository root with NetworkX
and python-flint. The optional --cache argument accepts the export
directory of [direct_286.py](../../explore/circuit-general/bulk3-angular/direct_286.py).
The --quick option omits the last real integration.

~~~sh
python -B notes/reviews/verify_20261213_cube_currents.py \
  | cmp - notes/reviews/2026-12-13-cube-currents.json
~~~

The two-cube and single-edge results refine the angular span already
assessed in the preceding review. They use the same upper bound.
No additional expansion of the 139 residual cases follows.
