# Independent four-terminal check of five adjacent lengths

The [adjacent reduction](../../explore/five-d-cs-costello/order-six/cartan/adjacent.md)
passes all six triangle-free cores. The [replay](2026-12-13-cartan-adjacent.py)
uses the inverse grounded Laplacian on an eight-vertex network.
It reproduces all eight pencils on each core and every branch count
in the [cotree calculation](../../explore/five-d-cs-costello/order-six/cartan/adjacent.json).

## A four-terminal calculation

Delete vertices 0 and 7. Denote the remaining endpoints of $x,y$
by $p,q$ and ground vertex 9. At $p,q,8$ write the three-by-three
block of the inverse grounded Laplacian in the form
$$
 \begin{pmatrix}u&w&g\\w&l&f\\g&f&h\end{pmatrix}.
$$
Let $V$ be the determinant of the remaining cycle metric. In this
note divide **all eight** pencils by $V$. This constant in $x,y$
does not affect roots or branch points. Put
$$
 X=x+u-w,\quad Y=y+l-w,\quad \delta=g-f,\quad A=X+Y.
$$
Inject currents $r,s,-r-s$ at 7,8,9 after reinstating vertex 7.
Send $z,r-z$ along the two new edges to $p,q$. The minimized energy
away from these two edges is the quadratic form above at
$(z,r-z,s)$. After adding $xz^2+y(r-z)^2$ the minimum occurs
at $z=(Yr-\delta s)/A$. The minimum is
$(Ur^2+2Wrs+Rs^2)/A$ with
$$
 U=wA+XY,\qquad W=fX+gY,\qquad R=hA-\delta^2 .
$$
The new cycle has squared length $A$ after completing the square.
Consequently the remaining seven pencils are
$$
 (B_1,B_2,B_3)=(U-W,R-W,W),\qquad
 (D_1,D_2,D_3)=(R,U,U+R-2W),\qquad
 C=(UR-W^2)/A .
$$
The numerator of $C$ vanishes at $X=-Y$, proving polynomiality.
The [receipt](2026-12-13-cartan-adjacent.json) lists the coefficients
after restoring $V$ in column order $1,y,x,xy$. It checks all 32
settings of five lengths from $\{1,3\}$ on each core by a separate
ten-vertex Laplacian determinant.

## Branches

For any one of the six pencils $T=B_i,D_j$ write $\xi_T$ for
its root in $x$. Then $A(\xi_T)T_x=-T|_{X=-Y}$. In their displayed
orders the two triples on the right are
$$
 \left(Y(Y+\delta),\ \delta(Y+\delta),\ -\delta Y\right),\qquad
 \left(\delta^2,\ Y^2,\ (Y+\delta)^2\right).
$$
Thus a square root at a $B_i$ requires at most three finite branch
points. At $D_j$, use $AC=-B_i^2$ for either $i\ne j$. Adjoining
$\sqrt{C(\xi_{D_j})}$ takes at most the square root of the affine
slope of $D_j$, up to complex constants. The two terminal
square roots $\sqrt{A(0)},\sqrt{C(0)}$ each use at most one finite
point.

For the transport terms the word uses one of the first triple
of roots and two affine square roots. This gives at most six
branch points including infinity. Each individual letter uses
at most one of the first triple and one affine root, so has at
most four branch points including infinity by parity. The rational
remainders pair a root from $C(\xi_T)$ with $\sqrt{C(0)}$.
For $T=A$ or $B_i$ the same individual bound follows from
the quadratic-over-linear expression for $C(\xi_T)$.

For each word the replay forms the group of odd divisors under
symmetric difference, including infinity. Over complex constants
its order equals the cover degree. Indeed the only rational
functions with even order everywhere are constants times squares.
At every branch point the local ramification index is two.
The genus of the field of a word follows by the Euler characteristic
formula in the adjacent calculation. At the stated test lengths,
the nine transport fields on each core give three of genus five,
four of genus one and two of genus zero. The seven fields in the
rational remainder all have genus zero on core 49. On each of
the other five cores their genera are $1,2,1,1,0,0,0$. The
individual differentials never exceed genus one. This counts
the fields allowed in the construction, independently of whether
any specific coefficients vanish.

## Differential check

Differentiate $\arctan(B/\sqrt{AC})$ directly in three independent
variables. For the $x$ derivative this gives
$$
 \sqrt A\,\alpha_x
  =\frac{AC B_x-B(C A_x+A C_x)/2}{\sqrt C(AC+B^2)} .
$$
For the transported derivative use
$W A/A=A_1'/A_1+\lambda$ and
$W B/B=B_1'/B_1+\lambda$, where subscripts 1 now denote slopes.
Dividing the derivative by $\sqrt A B$ gives the rational numerator
in equation (1) of the adjacent calculation after the common
normalization is restored. The replay checks the two root motions,
the vanishing logarithmic divergence of the transported measure,
and the elementary logarithmic primitive. The finite endpoint
term has positive sign since the derivative of the integrand
contains $-\partial_x(Fh\alpha)$ and $Fh$ vanishes at infinity.

~~~sh
python3 -B notes/reviews/2026-12-13-cartan-adjacent.py \
 | cmp - notes/reviews/2026-12-13-cartan-adjacent.json
~~~
