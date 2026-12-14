# Eight length integrations by fixing the terminal response

For the [twenty triangular six-loop sums](six_lengths.md), including
the [ordered placements](fold.md), **six-dimensional formulas suffice**.
The six variables meeting the triangle give the same conic integrals
as before, by the [residue cancellation](periods.md#which-logarithms-survive).
At a fixed three-terminal response we integrate **two further
variables**. These need only algebraic evaluations and single
integrals of meromorphic differentials of genus at most one.
On cores 56, 59, 61, 62 and 64 genus zero suffices also in this step.

The following construction leaves two shape variables for the response
and four further variables if one fixes a response scale. Equivalently,
and more conveniently for the proof, keep the three response variables,
fix one of four unused lengths to one, and keep the other three.
The dimension count is for the combined expressions. No new lower
bound on the number of periods is implied.

## The second star

Delete the three vertices of the triangle used in the
[five-length table](five_lengths.json) and their incident edges.
The nine-edge network has three terminals, namely the neighbours
of the triangle outside it. Put them in increasing order. For unit
currents from the first and second to the third let $H$ be the
symmetric two by two matrix of minimum energies, meaning that
injections $i,j,-i-j$ have energy $(i,j)H(i,j)^{\mathsf T}$.
For a triple $t$ put
$$
 T(t)=\begin{pmatrix} t_1+t_3&t_3\\t_3&t_2+t_3\end{pmatrix}.
$$
The three entries of $T^{-1}(H)$, using the inverse **linear map**
from symmetric matrices to triples, are the three star arms used
in [the triangle calculation](five_lengths.md#the-five-lengths),
after putting them in the order of its vertices $i,j,e$.

Choose a second star with centre $s$ and increasing neighbour list
$U$. Delete $s$ with all three arms to obtain a connected graph
with six edges and one cycle. Of those six edges use the two
meeting $m\in U$ in the order shown. Edge names here are endpoint
pairs in the original numbering. All choices refer to the first
triangle in the table for each core.

| Core | $s$ | $m$ | $y$ | $z$ |
|---:|---:|---:|---|---|
| 50 | 0 | 7 | 7,4 | 7,1 |
| 51 | 0 | 9 | 9,1 | 9,2 |
| 56 | 4 | 5 | 5,2 | 5,3 |
| 58 | 0 | 9 | 9,1 | 9,2 |
| 59 | 4 | 5 | 5,3 | 5,2 |
| 61 | 3 | 4 | 4,8 | 4,6 |
| 62 | 1 | 5 | 5,3 | 5,6 |
| 64 | 2 | 4 | 4,3 | 4,9 |

Write $L$ for the diagonal matrix of the six remaining lengths.
Let $C$ be an oriented cycle row, $F$ two paths between the original
terminals and $V$ two paths between the neighbours in $U$. For each
pair of paths use the first and second vertices as inputs and the
third as the common output. Put
$$
 E=\binom C F,\qquad K=\binom C V,\qquad
 D=ELE^{\mathsf T}-\operatorname{diag}(0,H),\qquad
 J=VLE^{\mathsf T},\qquad
 \alpha=\det D,\qquad\beta=\det(ELK^{\mathsf T}).
$$
The inverse from $H$ to the three deleted lengths $t$ and the
nine-edge cycle determinant $U_0$ are
$$
 \boxed{\displaystyle
 T(t)=JD^{-1}J^{\mathsf T}-VLV^{\mathsf T},\qquad
 U_0=\beta^2/\alpha,\qquad
 \left|\frac{\partial t}{\partial H}\right|=|\beta/\alpha|^3 .}
 \tag{1}
$$
Use the three independent entries of $H$ as coordinates.

**Proof.** Eliminate the first row and column of the Gram matrix
of $C,F,V$ in metric $L$. Denote the positive first pivot by $r$,
the remaining diagonal blocks by $G,N$ and the upper right block
by $W$. This is minimization in the internal cycle variable.
After adding the star the last diagonal block becomes $N+T(t)$.
The rows $C$ and the two neighbour paths closed by the star form
an integral cycle basis, since the two independent star currents
are free and determine the residual circulation up to $C$.
Minimizing in these gives
$$
 H=G-W(N+T(t))^{-1}W^{\mathsf T},\qquad U_0=r\det(N+T(t)).
$$
Now $\beta=r\det W$ and $\alpha=r\det(G-H)$. Invert the first
equation to obtain (1). The derivative on symmetric matrices is
congruence by $W^{\mathsf T}(G-H)^{-1}$. In dimension two the
determinant of congruence is the cube of the determinant of its
matrix, by direct expansion. The linear map $T$ has absolute
determinant one. The [checks](fiber.json) give a nonzero $\beta$
on every core. Its zero set is negligible.

Conversely take positive remaining lengths, $\alpha>0$, $\beta\ne0$
and recovered $t_i>0$. Then $N+T(t)$ is positive definite. The
inverted equation forces $G-H$ positive definite and recovers
the actual response. Thus these conditions give exactly the image
off the exceptional set, without needing any assumption on its
shape. The terminal arms must be positive there by the same
connectivity argument as for the first star.

## Two affine coordinates

Write $\delta_i=\alpha t_i$. All of $\alpha,\beta,\delta_i$ are
multiaffine polynomials in the six lengths. For the last three
use the bordered minors of $D$ giving the entries of
$JD^{-1}J^{\mathsf T}-VLV^{\mathsf T}$ times $\alpha$ with
the appropriate sign. Each length changes the bordered matrix
by a matrix of rank at most one.

At $m$ the columns of $E$ for $y,z$ agree up to orientation,
since $m$ is a bivalent vertex with no terminal load. Thus
$\alpha$ depends on $y+z$ alone when the other data are fixed,
and neither $\alpha$ nor $\beta$ contains $yz$. In particular
$(y,z)\mapsto(\alpha,\beta)$ is affine. Its absolute determinant
$J_0$ is nonzero almost everywhere by the exact positive witnesses
in the receipt. The change is one-to-one on this regular locus.

Only $\delta_m$ can have a quadratic part after this change, where
the subscript names the neighbour. Indeed for any arm at $u\in U$
one obtains $\delta_u$ as the mixed entry using the paths from
the other two neighbours into $u$. A simultaneous change of
neighbour path basis only changes the sign of $\beta$ and gives
the same arm lengths. If $u\ne m$, one of these two paths has no
endpoint at $m$. The two columns at $y,z$ in the corresponding
one-sided border are proportional. Hence its $yz$ coefficient
is zero.

For fixed response and the four unused lengths, split at $\beta=0$
and keep just
$$
   \alpha>0,\qquad y,z>0,\qquad \delta_u>0\quad(u\in U).
$$
For each $\alpha$ these are linear inequalities in $\beta$ except
possibly the one for $m$. Its discriminant $\Delta(\alpha)$ has
degree at most two because $\delta_m$ has total degree at most two.
The endpoints are therefore rational in $\alpha$ and
$\sqrt{\Delta(\alpha)}$ or infinite. Sort them, keeping the
intervals on which all signs are correct. Split the positive
$\alpha$ axis at zeros of leading coefficients, discriminants
and pairwise resultants, after merging identical factors.
This uses only real algebraic comparisons over the fixed data.
On each piece the list of intervals is constant in order.

For cores 56, 59, 61, 62 and 64 $z$ joins $m$ directly to another
neighbour of $s$. Choose this single edge as one of the two
paths for the mixed entry at $m$. At $z=0$ the corresponding
border row is zero. Thus $\delta_m$ has factor $z$ and the
second factor is at most affine. No radical is needed for
the endpoints on these five cores.

## The two primitives

Use the [sharp polynomial numerator](poles.md) over the full
cycle determinant to the power $15/2$. Minimizing on the residual
network gives the full determinant as $U_0$ times the determinant
of the triangle with its three outgoing lengths enlarged by the
three response arms. Indeed the quotient cycles are free
integer cycles of the triangle with the three terminals identified,
and completion of the square adds exactly the terminal energy.
The shape of this last determinant depends only on $H$ and the
six lengths at the triangle. In particular it is constant during
the two integrations at fixed response. After (1) the other
dependence, including the two Jacobians, is
$$
 \frac{\alpha^{9/2}}{J_0\beta^{12}}\,
 P\!\left(y,z,(\delta_i/\alpha)_{i\in U}\right)
                    \,d\beta\,d\alpha ,
 \tag{2}
$$
with $P$ polynomial, leaving its other inputs implicit.
The formula also applies to each rational sum after the position
integrations. The projective section was fixed outside both stars
and the two lengths.

The powers in (2) are Laurent powers of $\beta$ and half-integral
nonintegral powers of $\alpha$. For the inner integration take
$\beta^{j+1}/(j+1)$ for $j\ne-1$ and $\log|\beta|$ otherwise.
At finite nonzero endpoints these give algebraic expressions and
one logarithm on the field of $\alpha,\sqrt\Delta$. At zero and
infinity use the constant term with a common cutoff in $\beta$.
For the outer integration every logarithm is multiplied by a sum
of powers $\alpha^{j+1/2}$ with integral $j$. Integrate these
powers by parts, since $j+3/2$ never vanishes. The derivative of
the logarithm is meromorphic in $\alpha,\sqrt\Delta$. Thus only
single meromorphic integrals on
$$
             \mathbb C(\alpha,\sqrt\alpha,\sqrt{\Delta(\alpha)})
$$
are needed, besides the boundary products. Equivalently take
$\alpha=v^2$ to get the square root of an even quartic in $v$.
The smooth complete curve has genus at most one by the double
cover formula, also for lower degrees or repeated roots.
For the split case above the field is rational in $v$.

All endpoint operations are on the combined density. Use the
[local expansion rule](adjacent.md#the-alphabet-and-the-genus-bound)
for the outer primitive at collisions and infinities. The local
coordinates may be fractional powers of distance, with finite
ramification. Divergent powers and logarithms cancel since Fubini
gives absolute convergence for almost all fixed data. In particular
the coefficient of each triangle polynomial monomial can be treated
by finite interpolation on regular settings of the six triangle
lengths, after removing the common triangle denominator. Conversely
any linear combination obtained after the two integrations lies in
the span of the original polynomials at fixed response, by linearity
in a finite-dimensional space. The six-length formulas apply to
this combination. No separate convergence of monomials in the
triangle lengths is assumed.

## An eight-variable scalar control

For each control fix the four other lengths to the recorded test
settings and take the response of the all-edge test point with
length one plus each edge index. Here the scale can be any one
of the fixed lengths. Denote the resulting coordinates by
$\alpha_*,\beta_*$. In the box
$$
 1\le\alpha/\alpha_*\le(1+\epsilon)^2,\qquad
 1\le\beta/\beta_*\le1+\epsilon
$$
the [replay](fiber.py) proves positivity of all five lengths by
bounding each nonconstant coefficient by its absolute value times
$(2\epsilon+\epsilon^2)$ raised to the total degree. Use the
[scalar integral](five_control.md) with full determinant $U$.
Use $x$ for the opposite side, $x_1$ for the first incident length
and $b$ for the outgoing length added to $B_0$. Write $A_0,B_0,C_0$
for the ordered response arms. Integrate
$x_1\partial_x\partial_b U^{-5/2}$ over the six positive triangle
lengths and this box, with the Jacobian from the original
lengths to the three response coordinates and $\alpha,\beta$.
The result per unit response volume is
$$
 \frac{2\epsilon^2\sqrt{\alpha_*}}{J_0|\beta_*|(1+\epsilon)}
 \frac{4\pi}{3B_0^2}
 \left(\frac{\sqrt{B_0+C_0}}{B_0}
 \operatorname{artanh}\frac{B_0}{\sqrt{(A_0+B_0)(B_0+C_0)}}
 -\frac1{\sqrt{A_0+B_0}}\right).
$$
Indeed $U_x U_b-U U_{xb}\ge0$ by the rank-one update formula for
the cycle matrix, so the mixed derivative is positive. Integrate
$b$ first to get $-x_1\partial_x U^{-5/2}$ at $b=0$, precisely the
five-length control. Its factor $U_0^{-5/2}$ times the Jacobian
is $\alpha^{-1/2}|\beta|^{-2}/J_0$, giving the displayed box
factor by two ordinary antiderivatives. The [receipt](fiber.json)
records its rational coefficient after removing $\sqrt{\alpha_*}$,
and nine inverse and Jacobian tests per core.

~~~sh
python3 -B fiber.py | cmp - fiber.json
~~~
