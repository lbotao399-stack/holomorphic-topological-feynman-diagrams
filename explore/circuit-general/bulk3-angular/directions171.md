# Graph 171 and a binary pencil with one even source

[Original tensor](current_171.json) · [Path integrals](path_few.py) ·
[Rank and field tests](directions171.py) · [Exact receipt](directions171.json)

Place the balanced charge
$$
       (s+x,s-x,-s+y,-s-y)
$$
at vertices $8,9,10,11$. For every nonzero charge the sixteen
first-current readings span all four formal coefficients of
$1,\zeta(3),\zeta(5),\zeta(3)^2$ when $(x,y)\ne(0,0)$ and have
rank two when $x=y=0$. All ranks below refer to this coefficient
problem, including at algebraic or real charges.

## Integral and normal coordinates

The graph involution $(0\ 1)(3\ 4)(6\ 7)(8\ 9)(10\ 11)$ fixes $s$
and reverses both $x,y$. Number the readings from zero, taking
injections at $8,9,10$ against 11 in that order at each edge.
There are 72 distinct conservation and symmetry equations of rank
39. Of nine free slots, 47 is $3/8$ of the bare row $K$ by
[direct-edge integration](chain_omissions.md).
The [series transfer](z5_first.md) on $22,23,25,26,36,37,38,46$
and star reduction at 5 give 4,184,786 scalar terms in total.
The [signed path contraction](matrix_product.md) gives 158,305 plane
terms. All diagonal contributions vanish. Rational Euler bounds
give 32 positive, 15 negative and one zero entry at slot 17.

Use the even reading on label 11 as the fourth basis row after
the bare row and two independent odd responses. Take the odd
readings on $6,8,12,15$ as a list of four rows, each linear in
$x,y$. In this basis, modulo $K$, the full array is a linear
combination of the single even row $(0,0,s)$ and the four odd
rows. The script verifies the formula including the bare column
as an identity of coefficients in $s,x,y$. The sixteen rows of
coefficients on $sK,xK,yK$, the even response and four odd responses
have rank eight. Hence mixtures of original edges can prescribe
all eight coefficients freely. In particular the bare column
of any mixture is an arbitrary linear form even after fixing its
other three columns.

Put the first two columns of the odd matrix into the form
$$
        (x,y,0,0)^t,\quad (0,0,x,y)^t.                       \tag{1}
$$
The four coefficient vectors are independent by exact elimination,
so this is a constant change of rows. For $(x,y)\ne(0,0)$ the map
$$
 (u_1,u_2,u_3,u_4)\longmapsto
       (xu_2-yu_1,xu_4-yu_3)
$$
has kernel the span of (1). Apply it to the third column to obtain
two binary quadratics $F=(f,g)$. The receipt checks invertibility
of the four-by-four coefficient map
$$
     (l,r)\longmapsto fr-gl
$$
from pairs of linear forms to binary cubics. Consequently $f,g$
have no common projective zero even over the algebraic closure.
Thus the odd array has rank three modulo $K$. This proves the
stated ranks since the even axis supplies only the even row and
$K$, and every nonzero charge supplies $K$ by conservation.

## Four rational mixtures

Adding multiples of the even row to the four normalized odd rows
changes $F$ into $F+sL$ for any prescribed pair $L=(l,r)$ of
linear forms. Indeed constant vectors map bijectively to linear
pairs. Similarly one can give the bare column any image of the
form $G+sH$ for a quadratic pair $G$ and a linear pair $H$,
since every binary quadratic is $x$ times a linear form minus
$y$ times another one.

Choose $L$ with $fr-gl=x^3+2y^3$. The receipt gives the exact
rational coefficients by setting $x=1$ and writing polynomials
in ascending powers of $y$. Take the bare image to be the
quarter turn of $F+sL$, interchanging the two entries and negating
one. At a nonzero rational pair $(x,y)$ the cubic cannot vanish
by the rational root test. Therefore $F+sL$ is nonzero and the
two images are independent by the sum of two squares. On the
even axis the two coefficient vectors of $s$ are independent
because $L$ and its quarter turn are independent as linear pairs.
This realizes both ranks without supplying $K$.
The same proof works over every formally real field in which
the cubic has no linear factor.

Three mixtures cannot suffice even with $K$ supplied, over any
field of characteristic zero. Otherwise at $s=0$ the three
remaining columns would give an invertible binary pencil for
every nonzero pair. Normalize it at $x=1$ to $I+yT$, with $T$
having irreducible cubic characteristic polynomial. Adding the
even term gives $I+yT+s wA$ for a nonzero column $w$ and a nonzero
row $A$, since the even axis needs rank one modulo $K$.
The determinant is affine in $s$. To avoid roots its linear
coefficient $A\operatorname{adj}(I+yT)w$ would have to vanish
identically. Expanding at zero gives $A w=A T w=A T^2 w=0$.
These three vectors span by irreducibility, a contradiction.

## Five mixtures over the algebraic closure

With $K$ supplied, four mixtures suffice. Choose a linear form
$h\ne0$ whose square belongs to the span of $f,g$. The line of
quadratics meets the conic of squares over the algebraic closure.
Choose $L=h(u,v)$ so $vf-ug=h^2$. Then $fr-gl=h^3$. At $h=0$
we have $L=0$ and $F\ne0$, so $F+sL$ cannot vanish off the even
axis. On that axis the even term survives since $L\ne0$ as a
polynomial.

Without $K$, use these four mixtures and a fifth giving $hK$.
At the unique projective zero of $h$ choose a quadratic pair $G$
independent of $F$ and a linear pair $H$ equal there to a nonzero
multiple of $F$ at a fixed representative. Take $G+sH$ as the
bare image. At that point the two images are independent for
every $s$. Elsewhere off the axis the fifth row supplies the bare
value. On the axis $H$ and $L$ are independent as linear pairs
by their values at the chosen point. Four mixtures alone cannot
suffice, since their homogeneous determinant has positive degree
and cannot vanish only at a point in the projective plane.

## Four mixtures over the reals

The receipt gives a functional $(d_0,d_1,d_2)$ annihilating the
coefficients in order $x^2,xy,y^2$ of both $f,g$. Here
$d_0d_2-d_1^2<0$. Thus the corresponding symmetric matrix
with diagonal $d_0,d_2$ and off-diagonal $d_1$ is indefinite.
Write this matrix as $D$. The rational matrix
$$
      R=\operatorname{tr}(D^2)I-\operatorname{tr}(D)D
$$
is positive definite. Indeed if the two eigenvalues of $D$ are
$\lambda>0>\mu$, those of $R$ are $\mu(\mu-\lambda)$ and
$\lambda(\lambda-\mu)$. Furthermore $\operatorname{tr}(RD)=0$.
Thus the binary form of $R$ belongs to the span of $f,g$.
The script gives its coefficients as $u f+v g$.
Take $L=x(-v,u)$, giving $fr-gl=x(uf+vg)$. At a nonzero
pair in any ordered field the only root has $x=0$, where
$L=0$ and $F\ne0$. The quarter-turn construction therefore
gives four fixed rational mixtures valid over all ordered fields.

## Actual labels with the bare value

For a selected set retain the five columns on the even row and
four odd rows of the verified coefficient array. The even column
must be nonzero. The last four columns must have rank at least
three. If they have rank three, use three independent odd rows.
Their determinant modulo $K$ at $s=0$ is a binary cubic. If the
even column is independent of the four odd columns, only this
cubic matters. Otherwise its determinant correction linear in
$s$ must vanish identically, or there is a failing rational
choice of $(s,x,y)$. The remaining test is absence of projective
roots of the cubic.

If the four odd columns have rank four, an independent even
column gives universal success. Otherwise normalize the rows
as in (1). Failure is exactly a projective root of $fr-gl$
where $L\ne0$, since then some $s$ cancels $F$. The calculation
tests the common linear factor of $l,r$ separately, if present,
including at $x=0$.

On this graph every non-universal subset succeeding over the
rationals is controlled by one of eight irreducible cubics.
A subset in that class fails over an extension precisely when
the corresponding cubic has a root there. The receipt gives
all polynomials, class counts by subset size and the additional
condition of [padding by conservation](directions181.md#ordered-insertions).
It checks that each nonempty product of the discriminants is a
nonsquare. Thus each splitting group is $S_3$, and the joint
group is their full product. Indeed in adding a new factor,
a nontrivial Galois intersection would contain its quadratic
subfield, whereas all quadratic characters of the previous
product are products of its signs. This would contradict
independence. Consequently adjoining one root of each polynomial
in any chosen subcollection realizes exactly those losses, and
an extension realizing $j$ of them must have degree divisible
by $3^j$ because those roots already generate degree $3^j$.

With the bare row supplied, the minimum over the rationals is four
labels. There are 315 such four-sets, including $0,1,3,8$.
Over the reals or the algebraic closure the minimum is five
labels, attained on 1,309 five-sets including $0,1,3,8,11$.
With incidence padding the minimum is eight in all three fields.
Exactly 1,558 eight-sets work, including $0,1,3,5,6,8,11,15$.
Thus on each such set an ordered word has at least the four
independent coefficient rows as soon as one charge in the word
has nonzero odd part, using the constant one in all other slots.
No upper bound of four is asserted for longer words.

~~~sh
archive=$(mktemp -d)
python3 -B path_few.py 171 --archive "$archive" | cmp - current_171.json
python3 -B path_few.py 171 --archive "$archive" --worker check | cmp - current_171.json
python3 -B directions171.py | cmp - directions171.json
~~~
