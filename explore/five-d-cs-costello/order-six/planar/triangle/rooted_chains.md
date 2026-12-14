# The rooted support rule is sufficient in every odd size

Let $b$ be odd. Before integration the full coefficient in the
[rooted Pfaffian](tail_pfaffian.md#formula) is nonzero somewhere
on positive lengths **if and only if** every separating triangle
strictly encloses the root, except possibly one with the root
as a corner and an odd number of vertices inside. That exception
can occur at most once. In particular the previously necessary
[rule](tail_pfaffian.md#rooted-support-theorem) is sharp for all
sizes. The assertion is about a single disk before integration.
Cancellations between length regions and between disks remain
possible.

There are three steps. We detect a nonzero coefficient on an
elementary piece at a signed singular matrix. For chains with
two or more pieces through the root we instead vary the relative
scales. A corner child is controlled by the unrooted odd-dimensional
Pfaffian minors on that child.

## Using signed tests

A piece is elementary if it has no separating triangle. Take three
fixed outer positions and arbitrary interior planar positions $Y$.
For generic positions the planar force equations on the $3b$
chord weights have rank $2b$. Indeed a row dependence gives
velocities vanishing at the three corners and preserving all
edge lengths to first order. Propagate zero velocities across
adjacent triangles, using noncollinearity. Thus the space of
weights $x$ giving zero planar forces is a vector space of dimension
$b$. Write $L(x)$ for their grounded matrix. The forms below use
its quotient by the radial tangent at the given weight vector.

A nonzero rational test in these variables proves nonvanishing
somewhere for positive weights. Locally the positions and $b$
free weights parametrize the force equations by solving a full
minor. The charts overlap on dense open sets, since the base
of planar positions has this property and the fibres are vector
spaces. At generic positive lengths the grounded matrix is
invertible and all faces are nondegenerate as in the
[height proof](rooted_rigidity.md#the-force-matrix-and-the-inverse).
The positive domain therefore contains an open set of the
parametrization. No nonzero rational numerator can vanish
throughout that set. At a pole we use only evaluations **after
clearing denominators**. No improper integral is taken at the
signed tests.

## An elementary piece and its root

Take $b>1$ and a root $r$. Use $M,p,H,U,V$ and $a$ from the
[rooted formula](tail_pfaffian.md#formula). Allow arbitrary
nonzero root total $\tau$ and write
$$
 L=\begin{pmatrix}\tau&-p^{\mathsf T}\\-p&M\end{pmatrix},
 \qquad \gamma=\tau-p^{\mathsf T}M^{-1}p.
$$
Use the same expressions for $U,V$, computing $a$ with the actual
root weights. The formula is unchanged by this extension.
Indeed on constant dilation the weights of $M,p,\gamma,K,U,V,a$
are respectively $1,1,1,1,1,3,2$, and the full form has weight
zero. The forms $K,U,V$ annihilate the radial direction.

We will realize $\det L=0$, $\det M\ne0$ with $U$ invertible
on the projective fibre. More precisely there are signed tests
with $a\ne0$ and with
$$
                  \frac1a\operatorname{tr}(U^{-1}V)
                \quad\text{arbitrarily close to}\quad d-3,       \tag{1}
$$
where $d$ is the number of root neighbors. All limits in (1)
are limits of rational expressions. This also applies for $b$
even, in which case we need only the rank of $U$.

For odd $b=2k+1$, multiply the rooted formula by
$\sqrt{\det M}\,\gamma^{k+2}$ and evaluate there. Only the
highest power of the single-mean term remains. Its value, in a
chosen basis of projective tangents, is
$$
       2^{k+2}(k+1)!\det U\,
               \big(6a+\operatorname{tr}(U^{-1}V)\big).          \tag{2}
$$
Indeed the coefficient of the purely decomposed Pfaffian is
$(2k-1)!!\det(U+uV)$. By (1) the parenthesis divided by $a$
tends to $d+3>0$. This proves the claim in the elementary case.
The one-vertex case is $24a$.

### Base of the stress construction

Use the [Gale construction](rooted_gale.md) with the given outer
face $F$ and vertex $r$. Use affine coordinates $(Y_i,v_i)$
with $v=0$ on $F$. We use stress weights equal to the negatives
of the off-diagonal entries of the stress matrix, excluding the
exterior edges from $L$. Thus $Lv=0$ and the planar equations
hold. If $v_r\ne0$, then $M$ is nonsingular. Indeed the stress
is a Gram matrix and the rows on the $b-1$ nonroot vertices are
independent. Write $H=v_{\rm nonroot}/v_r$. On the planar force
kernel the two maps used in (1) are
$$
     2U(x)=-\frac{(L(x)v)_{\rm nonroot}}{v_r},\qquad
     2V(x)/a=dp(x)-p\,da(x)/(2a).                               \tag{3}
$$

For clarity we specify the limiting projective coordinates.
Start from homogeneous rows $Z_i$ as in the Gale construction,
choosing the first column and the next two columns to vanish at
$r$, and the last column to vanish on $F$. Normalize so the last
entry at $r$ is one. Choose the first three columns generically
in their three-dimensional space. Off $r$, the first entries
are nonzero, and all triples of the planar positions are
noncollinear by independence of every four rows including $r$.
Change the first column by adding $s$ times the last one and the
two planar numerator columns by adding $s Y_r$ times the last
one for any fixed generic position $Y_r$. Use $s\ne0$ and then
let $s$ tend to zero. Thus $v_r=1/s$, all other coordinates
have finite limits, and $F$ is fixed. We may apply an affine
change to give $F$ its prescribed coordinates.

On the octahedron the four root weights are of order $s$,
each with nonzero leading coefficient by the displayed
[Gale rows](rooted_gale.md#rows-for-a-stress). Their sum
is $s^2\lVert g_r\rVert^2$. The planar increments divided
by $s$ therefore limit to a closed quadrilateral of edge
vectors $c_j(Y_r-Y_j)$ with $\sum c_j=0$, $\sum c_jY_j=0$
and every $c_j\ne0$. Its twice area is generically nonzero
as a function of $Y_r$. For example at one neighbor's position
one edge vanishes and two others are independent.

Use as tangent coordinates the two weights $p$ of the spokes
to the two other interior vertices. At $s=0$ their differentials
are independent. The two remaining root spokes are determined
by planar balance and on deleting $r$ the graph has five
vertices and eight edges, with just one stress. Indeed it is
the cone over a four-cycle with triangular faces propagating
infinitesimal rigidity. Each planar equilibrium on interior
vertices extends uniquely to a stress by adding the three
exterior edges, since the exterior loads have zero net force
and moment. The kernel with both interior spokes fixed to
zero is therefore one-dimensional, spanned by the limiting
nonzero radial stress. Hence the two tangent lifts can be
chosen bounded as $s$ tends to zero.

In these tangent coordinates $2U$ tends to the identity.
At fixed positions $a$ is quadratic in $p$ since the other
two root weights are determined linearly. Thus $2V/a$ stays
bounded and its trace is $2-1=1$ by Euler's identity. This
proves (1) on the octahedron.

### A rank test at infinity

Here is a rank condition at $s=0$ which propagates through every
split. Put $Q_i=(Y_i,v_i)$ for $i\ne r$. Treat the $d$ root
weights $\rho_j$ and the other chord weights $x_{ij}$ as separate
variables. Set $\rho_j=0$ on nonneighbors and impose
$$
 \sum_{j\ne r}x_{ij}(Q_i-Q_j)=(0,0,\rho_i)
                     \quad (i\text{ interior},\ i\ne r),
 \qquad \sum_j\rho_j(Y_r-Y_j)=0.                               \tag{4}
$$
There are $3b$ variables and $3b-1$ equations. The homogeneous
row of $r$ is $(0,0,0,1)$ and all other rows have finite affine
coordinates. The planar forces on the other
vertices vanish at the limit, but the vertical equations for
the limiting stress can have right side
$$
                   c_i=\lim_{s\to0}p_i/s.
$$
Thus it is the pair of limiting nonroot weights and $\rho=c$
which solves (4). The limiting planar balance at $r$ follows
after division by $s$. We require (4) to have full row rank.

On the octahedron the first two coordinates of (4) restrict
$x$ to the one-dimensional stress space described above.
For zero $x$, both interior entries of $\rho$ vanish, so its
two remaining entries vanish by the root equation. Thus (4)
has full row rank there.

To see why this rank suffices, the planar equilibrium equations
permit arbitrary root spoke variations satisfying their two
balance conditions. In fact, after deleting $r$ the other
chords give full rank in the planar rows on the other interior
vertices. The triangles outside the deleted star form a
triangulated disk containing the exterior face $F$ and every other vertex.
Propagate infinitesimal rigidity from $F$. These statements
hold also at $s=0$. The balanced spoke vectors have dimension
$d-2$, and restricting them to their interior entries is
injective since at most two neighbors are exterior. Call the
image $E$. Choose $d-2$ tangent columns inducing a basis of
$E$, then use only tangents with no spoke changes. These
choices can be made regular at zero by the same rank tests.
Modulo scale, at zero omit a vector along the nonroot stress
weights and take the same complementary section nearby.

Divide the zero-spoke columns in (3) by $s$. The limiting matrix
for $2U$ has columns a basis of $E$ followed by the columns
$-dM(x)v_{\rm nonroot}$ on this complementary section.
It is invertible exactly by (4). Indeed a linear dependence
would give a solution of (4) with $x$ in the section, whereas
the unique line of solutions has nonzero $x$ transverse to it.
Here (4) uses the first two coordinate equations for the
zero-spoke tangents, and its third equation is precisely
$dM(x)v_{\rm nonroot}=\rho_{\rm nonroot}$.

The corresponding last columns of $2V/a$ are zero. Provided
$a/s^2$ has nonzero limit, the first columns remain bounded and
act within the first limiting block by the identity minus
$c\otimes da(c)/(2a(c))$, using the quadratic area as a function
of balanced spoke weights. Its trace is $(d-2)-1$.
This proves (1).

### Induction on the protected splits

Apply [the row construction](rooted_gale.md#an-extra-coordinate)
with the kernel columns at $s=0$, still keeping $r$ at infinity.
This normalization can be continued through (3) of that proof
by a continuous invertible change of the four columns. The
requirements that (4) have full rank and that $a(c)\ne0$ are
open, so they survive the small old-row perturbation. In the
split limit the positions of the two new vertices tend to the
old one. The leading spoke coefficients $c_i$ at the two new
vertices, using zero for a missing spoke, converge in sum to
the old coefficient. This follows directly from the two rows
in the [split](rooted_gale.md#an-extra-coordinate), since even
when $r$ is shared the contributions with the last coordinate
are bounded and opposite. The two increments then become
parallel and are consecutive in the polygon. Thus the limiting
area is preserved.

Let $p$ split into $a,b$, using the labels of the row construction
only in this paragraph. Divide the column of the new edge in
(4) by $t^2$. At $t=0$ combine the two vertex equations by
addition if $p$ was interior. This gives back the old equations
on the merged variables. If $p$ was exterior, only the new
interior vertex has an equation, and the old system is again
obtained by leaving it out. Weights on edges now merged into
an exterior side are simply absent from the old system. In
both cases the three new variables left to solve for are the
coefficient of the divided edge and one transfer between the
two copies of each shared edge. For a shared exterior edge
with only one variable use that variable. For a shared
neighbor $r$ the transfer is between the two $\rho$ entries
and preserves the last equation at the limit. The three
columns in the remaining vertex equation are the transverse
split direction and the two common-neighbor directions,
up to signs. For a shared $r$ use the vertical unit vector.
These are independent by the four-row determinant in
[the split proof](rooted_gale.md#uniqueness-after-splitting),
also when the row of $r$ is $(0,0,0,1)$. Thus (4) has full
rank for small nonzero $t$. This proves (1) by induction.

## Odd pieces without a designated interior root

Let one elementary triangle have $m=2f+1$ interior vertices and
grounded matrix $Q$. Fix a corner, with $r_*$ the column of its
harmonic measures. The curvature on the shape variables is
$C=dQ\,Q^{-1}\wedge dQ/4$. Define its column of signed Pfaffian
minors by
$$
         W_i=(-1)^{i-1}\operatorname{Pf}(C_{\widehat i}),
                  \qquad i=1,\ldots,m.
$$
Then $W$ and the top form $W^{\mathsf T}Q r_*$ are generically
nonzero, for each choice of corner.

First suppose $m>1$. Use the
[unique stress](rooted_gale.md) and project generically onto the
plane of the exterior face. Let $v$ be the column of heights above
that plane. The planar positions have noncollinear triples and
$Q$ has corank one with kernel generated by $v$. Indeed the
interior stress rows in the Gram description span all $m-1$
coordinates. For a shape tangent $x$ the map $x\mapsto dQ(x)v$
has rank $m-1$. A vector in the kernel before quotienting by
the radial stress would give zero interior forces in all three
coordinates, and would therefore extend uniquely to a stress
by balancing the exterior loads as in the
[force proof](rooted_rigidity.md#nonzero-determinant-by-adding-one-bar).
By uniqueness only the radial vector is in that kernel.
At this test $\operatorname{adj}(Q)$ is a nonzero multiple
of $vv^{\mathsf T}$. Consequently $(\det Q)^f W$ is, up to a
nonzero scalar, the list of maximal minors of $dQ\,v$ on the
shape tangents. The factor from pairing decomposed rows is
$(2f-1)!!$. This proves generic nonvanishing of $W$ by the
signed test argument.

We give the needed direction of this column explicitly.
For fixed planar positions assign arbitrary scalar heights $h$
vanishing at the exterior corners. Interpolate affinely on each
triangle. On every oriented edge $ij$, the difference between
the left and right gradients is a multiple of a fixed quarter
turn of $Y_j-Y_i$. Use that multiple as the edge weight.
The planar forces then telescope around each interior vertex.
This is a linear isomorphism to the weight fibre. Indeed zero
jumps force a globally affine height, hence zero, and the
dimensions agree. Denote the resulting grounded matrix by
$Q(h)$. For two heights $h,w$,
$$
                        Q(h)w=Q(w)h .                          \tag{5}
$$
In the difference at a vertex, each edge contributes, up to
the same sign, the jump of the determinant of the two gradients.
This follows by expanding the jump of the determinant and
using that both gradient jumps are perpendicular to the edge.
Their signed sum telescopes. Thus for any tangent $x$ in
height coordinates $dQ(x)h=Q(h)x$. Applying (5) to two
tangents gives $C h=0$. In a basis with first vector $h$, the
first row and column of the curvature vanish. The column
$W$ is therefore parallel to $h$, by the change of basis for
Pfaffian minors.

Finally $Q r_*$ is the column of incident weights towards the
chosen exterior corner. The polynomial $h^{\mathsf T}Q r_*$
is nonzero. Take $h$ supported on one interior vertex adjacent
to the corner. The two gradients along their common edge differ
at generic positions, since the two opposite vertices and the
corner would otherwise lie on the same zero line of an affine
function. This proves the contraction statement by genericity.
At $m=1$ the Pfaffian minor is the empty one and the incident
weight itself is positive.

## Joining the pieces

We use the [relative scales](separating_tail.md#splitting-the-lengths),
including their shape coordinates and block frame. In their
notation a strict chain consists of pieces $0,\ldots,t$ down to
the root, without a corner child. Its grounded metric in the
fixed-position frame is the direct sum of $\lambda_i Q_i$.
With the root piece at unit scale one has
$$
       \sigma=\sum_{i=0}^t\sigma_i/\lambda_i,
       \qquad \sigma_i>0 .
$$
The covectors $z=-dL\,L^{-1}e_r/2$ are independent of the scales
in a frame of logarithmic scale directions and shape directions.
Restriction to the nonroot rows uses a constant linear map
on the fibre. Their full wedge on those rows is nonzero for
generic positive data. In fact block inversion gives
$z_{\rm nonroot}=\sigma M\,dH/2$, and the
[height theorem](rooted_rigidity.md) gives rank $b-1$ when
all separators strictly enclose the root. This holds for the
chain through $t$ also when its size is even.

Suppose first $b=2k+1$ with at least one strict separator,
and no corner child. Continue the scales to nonzero signed
values with $\sigma=0$, keeping the projective sections of
the pieces fixed. This is possible by varying one ancestor scale.
The full $L$ stays invertible by the direct sum. Since the
area $a$ depends only on the terminal piece and its positions,
it remains unchanged and nonzero for generic choices.
Multiply [the resummed formula](separating_tail.md#conditioning-on-the-full-grounded-gaussian)
by $\sqrt{D}\,\sigma^{k-2}$, using $D=\det M$. Only
$$
           6a\,\alpha_k(2k-1)!!\bigwedge_{i\ne r}z_i
$$
remains, with $\alpha_k=12(-1)^k/((2k-1)(2k-3))\ne0$.
Every other term contains a positive power of $\sigma$.
All block quantities before the power of $\sigma$ are regular
at the selected nonzero scales. The physical scales contain
an open set by the strict inequalities in the cited formula.
Thus nonvanishing at the auxiliary test gives generic physical
nonvanishing.

### An odd corner child

The child is elementary since a further separator inside it
cannot strictly enclose the root. Write $m=2f+1$ for its size,
$q=2l$ for the size through the root excluding that child.
In particular $l\ge1$. Use its own scale $\lambda$ and
shape matrix $Q$. In the block frame the child contributes
zero to $z$, and the only scale entry for its logarithmic
direction is the replacement covector $V$. Only the component
in the child block can survive by oddness. It is
$a_t\lambda Q r_*/2$, where $a_t$ is the parent area at
unit terminal scale and the chosen corner is the root.
This is the [corner cancellation](separating_tail.md#corner-cancellation).

Every nonzero matching must therefore use $f$ curvature pairs
on the child, one replacement there and the remaining rows on
the outer chain. The child multiplies the result by
$$
                \tfrac12 a_t\lambda^{f+1} W^{\mathsf T} Q r_* ,
$$
up to the fixed orientation and the child scale differential.
Indeed each choice of replacement row gives the corresponding
signed Pfaffian minor. This factor is nonzero at generic positive
data by the odd-piece proof. The choices of child and outer
data are independent on an open set, by taking the child
sufficiently small.

If $t\ge1$, again specialize $\sigma$ to zero. Multiply the
resummed formula by $\sqrt D\,\sigma^{l-3}$. There is no
unmarked term. The largest possible index for the marked term
is $j=l$ since one of its $2j$ rows is the replacement and the
other $2j-1$ are outer nonroot rows. After extracting the child
factor, the surviving term is the wedge of all $q-1$ outer
$z$ rows times
$$
          (2l-1)!!\,\beta_l,\qquad
          \beta_l=\frac{-48(-1)^l}{(2l-1)(2l-3)(2l-5)}\ne0 .
$$
This is nonzero by the same height theorem.

Finally let $t=0$. The outer piece is elementary of even size.
In the original nonroot formula the nonroot block of the metric
is the direct sum of its outer part and $\lambda Q$. This follows
by restricting the same triangular change of coordinates to
vectors with zero root entry. The root covector on the full
metric lies entirely in the outer block, so $\gamma$ and the
nonroot $U$ rows are exactly those on the outer piece with zero
child components. Equivalently $U=z/\sigma$ on nonroots.
The child curvature block is unchanged and the cross block
vanishes. Specialize the outer piece to the signed test (1),
keeping the child fixed. After multiplication by
$\sqrt D\,\gamma^{l+2}$, only the largest marked index $l$
remains. Extracting the child factor leaves
$$
                       2^{l+2}(l+1)!\det U_{\rm outer}
$$
up to orientation. Indeed the $2l$ remaining one-form rows
include the replacement, and their $(2l-1)!!$ pairings cancel
the scalar double factorial. The determinant is nonzero by
the rank test on the elementary piece. This covers every
allowed corner case and completes sufficiency.

## Counting the exact support

Use the [height generating functions](rooted_rigidity.md#distribution-at-every-size)
$z=y(1+z)^4$, $D=(1-z)(1+z)^2$ and $x=yD^2$.
Here $D$ counts triangular fillings, including the empty one.
Define series in $x$ by
$$
 E=1-D^{-1},\qquad H=\frac{D-1}{yD},\qquad
 T=2x E'+E,\qquad J=\frac{3(T-1+H^{-1})}{1-T}.
$$
Then the number of nonzero rooted forms at odd size $b$ is
$$
 \boxed{[x^b]\left(\frac{z}{1-z}
          +\frac{J(x)+J(-x)}2 E(x)\right).}                      \tag{6}
$$
The first term counts strict chains including elementary disks.
The second uses a parent of even size with a chosen incident
face at its root, then inserts an odd elementary child there.

Here are the details for the marked face. Every nonempty disk
has a unique outer elementary piece, with arbitrary fillings
of its faces. Thus $D=1+D E(yD^2)$ and $E$ counts elementary
pieces. There are $2i+1$ faces for a piece of size $i$, so
$T$ counts a piece with a distinguished face.

To count faces incident to a fixed exterior corner, let $H_p$
count such a choice in a filled $p$-gon with distinguished
vertex zero. Use $H_2=0$ and the polygon series $D_p$ and $B$
from the height count. For $p\ge3$, peeling the face on
$(0,1)$ gives
$$
 H_p=D_p+\sum_{j=2}^{p-1} D_jH_{p-j+1}
           +y(H_{p+1}-D H_p-H_3 D_p).
$$
The first term marks the peeled face. In a boundary split only
one polygon retains zero. At an interior third vertex, forbidden
fillings using the old chord contain a triangle filling and a
polygon filling, both at zero. Put
$A=\sum_{p\ge2}H_p u^{p-2}$ and $B=\sum_{p\ge2}D_p u^{p-2}$.
Then
$$
 (1-u B-y/u+yD)A=B-1-yH_3 B .
$$
The quadratic for $B$ gives $B(y,y)=D$ by substituting $u=y$.
Consequently $H_3=(D-1)/(yD)=H$. If $H^E$ counts the incidence
in an elementary piece, filling every face in the outer piece
and distinguishing the one containing the chosen incidence
gives $H=1+H H^E(x)$. Thus $H^E=1-H^{-1}$.

Each face has three corners. Removing the three exterior
incidence counts leaves $3(T-H^E)$ incidences with an interior
vertex in an elementary piece. This vertex is the root in
the terminal piece. Each previous elementary piece has one
face selected for descent. Summing all such sequences gives
$J$, as required. Ordered outer vertices are used throughout.
Inside each chosen face fix the order from its oriented
boundary and a deterministic starting corner. There is no
extra factor of three.

## Separate terms and exact controls

The base term is nonzero somewhere on exactly the supported
disks without a corner child. The replacement term is nonzero
somewhere on exactly the supported disks of root degree above
three. Indeed at a trivalent root the three incident weights
are fixed up to scale by planar equilibrium, so $V=0$. The
corner cases require the replacement. On an elementary disk
(1) proves the replacement assertion separately since $d-3>0$.

On a strict chain with at least one separator the same argument
using $\sigma=0$ works separately for the replacement by
multiplying by $\sqrt D\,\sigma^{k-3}$. Its top index $k$
replaces one $z$ by $V$. To see the trace is generically
nonzero, use as row coordinates all the ancestor blocks and
the nonroot coordinates of the terminal piece, solving the
root constraint for the terminal root coordinate. Take one
shape block and log scale per ancestor, and terminal shapes
only, with terminal scale one. The resulting square $z$
matrix is block upper triangular. The terminal nonroot rows
use only terminal shapes. The bottom diagonal block is the
terminal $z=\sigma_t U$ on nonroots. The $V$ matrix uses only
terminal shapes. Thus $\operatorname{tr}(z^{-1}V)$ equals
$\operatorname{tr}(U^{-1}V)/\sigma_t$ on that piece. The
terminal root has the full root degree and the generic trace
is nonzero by (1), valid also in even size.

The [program](rooted_chains.py) evaluates (6) in the integers
through size 31, with the following first values. Its
[receipt](rooted_chains.json) also compares the elementary
piece and incident face counts with all triangulations through
size seven.

| Size | Elementary | Strict with a separator | Corner | Total |
|---:|---:|---:|---:|---:|
| 1 | 1 | 0 | 0 | 1 |
| 3 | 3 | 9 | 9 | 21 |
| 5 | 60 | 213 | 198 | 471 |
| 7 | 1,687 | 6,065 | 5,580 | 13,332 |
| 9 | 53,361 | 193,314 | 177,405 | 424,080 |
| 11 | 1,812,756 | 6,601,884 | 6,056,625 | 14,471,265 |

Independently of the induction, the program constructs a signed
stress for every elementary piece of sizes three through seven
by sequential orthogonality to the previous nonneighbors. All
tests are modulo $1000003$. Every $b-1$ rows are independent.
The modular assignments lift over the rationals by solving
the successive independent linear equations with unit pivot
minors and lifting free coordinates. Kernel bases and affine
coordinates lift by the same argument. Each output digest
covers the piece index, trial, the three determinants adjoining
the negative corner columns to $dL\,v$, and for each root
its label, $\det(2U)$, twice area and $\operatorname{tr}(U^{-1}V)$.
It checks the full stress rank, uniqueness, every displayed
determinant, area, trace and the bracket in (2). At most 21
terms of products of two residues, or twice that bound for
symmetric sums, enter the matrix contractions before reduction.
All intermediate values fit signed 64-bit integers. The first
two sizes have no stress tests.

~~~sh
OPENBLAS_NUM_THREADS=1 python3 -B rooted_chains.py | cmp - rooted_chains.json
~~~
