# Auxiliary frame changes with internal open and closed fields

The [prescribed frame obstruction](auxiliary-frame.md) uses a frozen
auxiliary sector. Can internal fluctuations in the two stacks, or
homogeneous closed exchanges between them, restore descent? We prove
a conditional obstruction **with those internal lines allowed**.
The key is to test only the first variation transverse to a plane
of normal coordinates. All connected endpoint corrections to this
variation vanish by characters, even for transfers with arbitrarily
many compact mixed leaves.

For $k,N\ge2$, a change of polynomial special linear frames preserves
the integrated result for *every* determinant-one polynomial tag,
modulo the absolute D3 differential, exactly when both frames are
constant. Infinitesimally one needs only tags in two linear forms,
at which the class is the unit. A single elementary linear change
already fails at $k=N=2$. The result applies even if the proposed
assignment only asks for differences along frame orbits to be exact.

## Local graph hypotheses

Keep the [two coordinate sheaves and mixed point modes](../perpendicular/README.md),
with $N$ colors on D3 and $k$ copies of each auxiliary parity.
Consider a local connected expansion before integrating the mixed
point modes. The remaining external arguments are the following.

* D3 holomorphic Taylor letters, including the absolute constant ghost.
* Copies of one polynomial tag $m(w)$ from the odd auxiliary summand
  to the even one. Expand at the split object, multilinearly in these
  copies.
* Optionally, insertions of the
  [D3 flux](../../annular-ward/backreaction.md#1-the-bulk-boundary-condition)
  on closed flags.

There are no free auxiliary fluctuations or other bulk inputs in
this coefficient. Allow internal propagators for the auxiliary
self fields, D3 fields and mixed strings, and closed propagators.
Require simultaneous covariance under coordinate rotations in
every unitary normal frame, with the holomorphic volume character
retained, and under constant auxiliary changes of basis preserving
the two summands. The spatial contractions leave matrix indices
unchanged. Require the following weights in each of the five
coordinate directions, where a coordinate has weight one.

1. An open trace vertex, with any closed inputs, requires total
   argument weight $-1$. Include disks with just closed arguments
   here if present. A pure closed vertex has valence at least three
   and requires weight $-2$. One may increase either required
   weight by a nonnegative integer equal in all five directions.
2. The two slots contracted on an internal open or closed line
   have joint weight $-1$ or $-2$, respectively. Equivariant
   homotopies and regularizations preserve these weights.
3. When only open vertices of weight $-1$ occur without closed
   inputs, use the cyclic open cubic and its kinetic pairing.
   On a single mixed pair use the
   [unit-preserving Koszul transfer](../perpendicular/tachyon.md#2-eliminating-the-nonzero-mixed-modes),
   or an equivalent calibrated single-pair disk as specified below.

For the ordinary open trace there is one holomorphic volume held
fixed. In a disk coupling made by tensor contractions of polyvectors
and derivatives followed by this trace, the contractions add no
character. The [closed wedge trace](README.md#why-the-graph-amplitudes-obey-these-conditions)
pairs the top polyvector and top antiholomorphic form, each of
weight $-1$ per direction. The inverse pairings consume arguments
of precisely these trace weights. Holomorphic divergence and
Dolbeault heat homotopies preserve rotation weights. The descendant
parameter is neutral. An extra holomorphic derivative in each
direction increases the required weight by one. Each flux insertion
has weight $-1$ per direction from the angular normal form and
tangent bivector. These checks explain the hypotheses for homogeneous
graphs. They do not assume a construction of a coupled quantization.

Remove the connected terms without mixed endpoints before the
[point Berezin integral](../perpendicular/README.md#4-auxiliary-tags-and-the-relative-character).
They are independent of the tag, as seen below. Set the even point
antifields to zero and use the fixed mixed measure. Compare in
the [absolute D3 complex](../../finiteN_k2/quantum-brane/README.md).
In particular we keep a specified physical differential on this
target. A treatment that also changes the target, integrates away
the retained mixed cohomology at an earlier step, introduces inverse
tags, a new point measure or independent vertices outside these
hypotheses is beyond the result.

## The weight of a connected endpoint term

Let $V_o,V_c$ be the numbers of open trace and pure closed vertices
and $E_o,E_c$ the numbers of open and closed internal edges. Suppose
there is at least one pair of mixed endpoints. Form the subgraph
on open vertices using only open edges, counting isolated vertices.
Let $c$ be its number of components and $u$ the sum of their cycle
ranks. Contract each such component and let $v$ be the cycle rank
of the connected graph remaining. Multiple edges and self-loops
are permitted. Then
$$
 E_o=V_o-c+u,\qquad E_c=c+V_c-1+v.
$$
Write $b$ for the number of flux flags and $s$ for the sum of
increases in vertex weights allowed above. The required sum of
external weights, excluding flux, in *each* direction is
$$
 H=E_o-V_o+2(E_c-V_c)+b+s=c-2+u+2v+b+s\ \ge -1.              \tag{1}
$$
Indeed internal contractions remove their joint negative weight
from the vertex totals, and each removed flux flag adds one.
Equality requires $c=1$ and $u=v=b=s=0$. Then $E_c=V_c$,
so the $2V_c$ closed edge ends cannot supply at least $3V_c$
flags at the pure closed vertices unless $V_c=0$. Equality means
a pure open tree.

Let $r$ count pairs of mixed endpoints. Balance between the two
orientations follows from the central color character. Let $t$
be the number of tags. If $i$ columns and $j$ rows are odd point
variables, the two auxiliary block phases give
$$
                 t=i+j-r\le r .
$$
The tag contributes one plus output, an odd column one plus input
and an even row one plus output. Every internal edge cancels
between dual labels, including edges changing summands. In
particular $r=0$ implies $t=0$. On the integration slice $i=j=r$,
so each action term has exactly $r$ tags. Saturating the odd
integral gives exactly $kN$ tags overall. Thus the answer is
polynomial in any finite set of tag coefficients, even in a
formal graph expansion where coefficients are taken order by
order.

Let $d_j$ count normal coordinate factors of the tags and $k_j$
normal contractions of the D3 letters in direction $j$. Let $p_a$
be the total Taylor orders in the two tangent directions.
A mixed pair supplies weight $-1$ in each direction by the
[compact calculation](../perpendicular/README.md#2-what-can-couple-at-the-point).
Thus
$$
                   d_j-r-k_j=H,\qquad p_a-r=H.                \tag{2}
$$

**First variation.** Let $P(z)=m(-z)^{\mathsf T}$, where $z$
now denotes the three displaced scalar arguments. Suppose
$P_0$ uses only coordinates one and three and $P'_0$ has degree
at most one in coordinate two. At parameter orders zero and one
we have $d_2\le1$. Equations (1) and (2) imply $r\le2$ and
$t\le2$. Polarize each homogeneous scalar coefficient of each
of these at most two tags into powers of linear forms. There is
a normal line on which both forms vanish. In a unitary frame
adapted to this line the corresponding $d_j$ is zero. Decompose
the other inputs in the new frame before applying (2). It follows
that $r=1$, $H=-1$ and $p_1=p_2=0$. This last test needs no
bound on $d_2$ in the new frame. The same proof holds for any
choice of the omitted coordinate.

Every surviving connected term on the integration slice therefore
uses one mixed pair and one tag on a pure open tree. There is no
need to evaluate any multiple-pair tree or to assign powers of
the loop parameter to flux insertions. The unital single-pair
disk gives the mass obtained by replacing each monomial of $P$
by its average over all scalar orders. The constant ghost can
occur only in its bare point gauge coupling, which vanishes on
the integration slice. Indeed an insertion of the spatial unit
on the mixed line adjacent to a homotopy is killed by the
unit-preserving side conditions. With one tag of degree $d$ the
normal character requires $d$ exterior contractions, and the line
needs $d$ intervening homotopies to balance them. Thus there are
$d$ D3 insertions, each a scalar, as in the
[one-pair calculation](../perpendicular/tachyon.md).

Equivalently for this last disk it suffices to assume spatial
unitality, the indicated degree balance, the one cyclic matrix
contraction, normal unitary covariance and calibration on a
commuting scalar displacement. Indeed on a power of a linear
form choose it as the first coordinate up to scale. Only the
first scalar can enter by (2), in one matrix word. The coefficient
is fixed by the displaced value $m(-\gamma)^{\mathsf T}$ on a
scalar line. Rotation and polarization give the stated average
for every monomial.

Consequently **through first order in this variation** the
integrated representative is exactly
$$
                          \det\operatorname{Sym}P(A,B,C),       \tag{3}
$$
where $A,B,C$ are the three D3 scalar matrices in order.
There is no restriction to first order in $\hbar$ in (3).

## Exact family of elementary frame tests

Use the matrix units $E_{ij}$ in auxiliary size $k\ge2$.
For polynomials $p,R$ in one variable and parameter $a$, take
$$
 P_a=(I+(p(z_3)+a z_2R(z_3))E_{21})(I+z_1 E_{12}).
$$
The frame multiplying $P_0$ on the left is $I+a z_2 R(z_3) E_{21}$.
Both determinants are one. The frame is the identity at the
origin, and the complexes are contractible by their polynomial
inverses. The class at zero is the unit by the two-variable
[Wick calculation](../perpendicular/mass_period.md#component-size-and-covariance).

Write $(\lambda_i,b_i,c_i)$ for the three scalar values and
$x_i,y_i$ for the odd ghost jets at color $i$. Set
$M_{ij}=(x_i-x_j)(y_i-y_j)$. For a fixed pair, let an overline
denote the integral from zero to one along the straight segment
from $(\lambda_j,c_j)$ to $(\lambda_i,c_i)$, with linear
parametrization. The derivative of the class at $a=0$ in the
[Wick coordinates](../perpendicular/ghost_period.md) is
$$
 \hbar\sum_{i<j}\rho_{ij}M_{ij},\qquad
 \rho_{ij}=-2\left(\overline R\ \overline{\lambda p'}
                      -\overline{\lambda R}\ \overline{p'}\right).       \tag{4}
$$
Here $p',R$ use the segment coordinate $c$. Indeed only one $B$
can occur in this derivative, so with $A$ diagonal at most one
pair of $B,C$ can contract. The ordinary diagonal determinant
has zero derivative. For the remaining term the
[two-color secant formula](../perpendicular/secant_period.md#two-colors-and-arbitrary-tag-size)
is $-2$ times the determinant with rows $P_j,J_1,J_2,J_3$ in
order $11,12,21,22$, with $J_l$ the segment average of
$\partial_l P$. Only $J_2$ need be differentiated, since it
vanishes at zero. The first two pivots are one and the remaining
two rows are $(\overline R,\overline{\lambda R})$ and
$(\overline{p'},\overline{\lambda p'})$. Extra identity blocks
have no effect.

For fixed nonconstant $p$, the kernel in $R$ is exactly the
line spanned by $p'$. In fact the coefficient of $x_i y_j$
for $i\ne j$ isolates a single pair. At $c_i=c_j+\epsilon$
the coefficient of $\epsilon$ in $\rho_{ij}$ is
$$
      -\frac{\lambda_i-\lambda_j}{6}(R p''-R'p')(c_j).
$$
Its vanishing forces the derivative of $R/p'$ to vanish in
the rational function field. Conversely $R$ proportional to
$p'$ makes (4) zero. For $p$ constant the response is always
zero. In particular $p(c)=c^2$ and $R=1$ give
$\rho_{ij}=-(\lambda_i-\lambda_j)(c_i-c_j)/3$.
For $p(c)=c^{m+2}, R(c)=c^m$, $m\ge0$, the pair from $(0,0)$
to $(1,1)$ gives
$$
                     -\frac{2}{(m+1)(m+2)(m+3)} .
$$
The frame fixes every jet through order $m$ at the origin.
The [absolute independence](../perpendicular/ghost_period.md#why-an-absolute-primitive-cannot-kill-these-classes)
of the measured classes excludes cancellation by an absolute
primitive. At a unit base class, adding a transport preserving
the unit in cohomology also cannot cancel the derivative.

## Universal stabilizer for dynamical internal lines

Act on $P$ by a pair $(L,R)$ of special linear polynomial matrices,
sending $P$ to $L P R^{-1}$. These are the original frames
$L(z)=g_-(-z)^{-\mathsf T}$ and $R(z)=g_+(-z)^{-\mathsf T}$.
Call an infinitesimal pair invisible if the response is exact on
every determinant-one plane tag, allowing any two linear forms.
The generators are traceless matrix polynomials. Constant pairs
act trivially by the auxiliary covariance and the determinant-one
change of variables in the mixed integral.

Suppose a nonconstant infinitesimal pair is invisible. The space
of invisible pairs is linear and invariant under special unitary
changes of the three normal coordinates. Indeed all the graph
weights in (1) are identical in the three directions and hence
trivial on determinant-one rotations. The D3 differential commutes
with these rotations, which preserve the odd top measure. Plane
tags are carried to plane tags. This step concerns the response
of the full transfer, before using (3).

Let $d\ge1$ be the highest degree of the pair. Rotate so the
coefficient pair $(D,F)$ of $z_3^d$ is nonzero, using a unit
vector on which the top homogeneous pair is nonzero. For
$|t|=1$ the substitution
$\operatorname{diag}(t^{-1},t^{-1},t^2)$ isolates just this
monomial at weight $2d$. More than $3d$ equally spaced values
suffice. Differentiate a real rotation of coordinates two and
three at zero. This extraction is also a finite linear
combination of values, since the rotated polynomial has finite
Fourier support. Thus the pair
$$
                           z_2z_3^{d-1}(D,F)                  \tag{5}
$$
would be invisible. It has precisely the degree-one dependence
needed for (3).

At the scalar point $(0,0,1)$ take plane tags
$$
                  P_0=(I+z_1 U)(I+(z_3-1)V)T
$$
for $T$ special linear constant and $U,V$ arbitrary simultaneous
conjugates of $E_{12},E_{21}$. These inputs have determinant one
and unit class. At coinciding scalar triples the ghost-pair
coefficient in the derivative from (5) is
$$
                  2\operatorname{Tr}\big(U[D-TFT^{-1},V]\big).
                                                               \tag{6}
$$
Indeed the [coincident secant formula](auxiliary-frame.md#which-changes-preserve-the-entire-assignment)
is $2\operatorname{Tr}(A_1[A_2,A_3])$ with
$A_j=(\partial_j P)P^{-1}$, by simultaneous conjugation of
the left logarithmic derivatives. Only $A_2$ varies to first
order at this point, by $D-TFT^{-1}$. The secant calculation
requires only the determinant-one condition through first order,
also realized by formal frame exponentials.
For $N\ge2$ the coefficient of $x_1 y_2$ detects (6) up to sign
and the factor $\hbar$.

The commutators $[V,U]$ span the traceless matrices. Conjugation
of a diagonal difference by permutations gives all diagonal
differences, and conjugation by $I+E_{ij}$ of the $i,j$
difference adds $-2 E_{ij}$. Nondegeneracy of the trace pairing
now forces $D=TFT^{-1}$ for every $T$. Both matrices must be
scalar and traceless, contradicting the choice of the top term.
This proves that even the infinitesimal stabilizer tested only
on plane tags consists of constants.

Finally let the finite stabilizer require exact differences on
all determinant-one tags. It is a subgroup, by substitution and
addition of differences. If $g$ lies in it and $A$ is any constant
pair of off-diagonal matrix units supported in one factor, then
$$
                g(I+aA)g^{-1}(I-aA)
$$
is in it for every $a$. Here the identity and the products are
taken in the pair group. Coefficient extraction is valid by the
polynomiality of the integral proved above. Thus $g A g^{-1}-A$
is a constant pair by the infinitesimal result. In each factor
conjugation on all off-diagonal units is independent of the
normal point. Comparing with the value at zero shows that the
frame differs from that value by a scalar polynomial matrix,
necessarily constant since its determinant is one. This proves
the finite claim. Among based pairs the stabilizer is trivial.

The result restricts which **local graph prescriptions** could
select a source from the unframed complex. It does not determine
a source or a boundary condition in a bulk theory without the
chosen residual point integral.

## Finite separating tests

There is a finite list for every degree bound. Put
$J=\sum_{i=1}^{k-1}E_{i,i+1}$ and
$$
                 B(d)=3(k^2-1)\binom{d+2}{2}(3d+1)(2d+1).
$$
To separate infinitesimal pairs of degree at most $d\ge1$, use at
most $B(d)$ plane tags of degree at most two, as follows.

* In the test for (6), use the $k^2-1$ choices giving the diagonal
  differences against the last index and the conjugated differences
  giving each off-diagonal unit as above. Take $T=I,I+J,I+J^{\mathsf T}$.
  Commutation with $J$ and $J^{\mathsf T}$ implies a scalar since
  $I-J^{\mathsf T}J=E_{11}$ and both shifts generate all matrix
  units from it.
* For the initial rotation use a special unitary matrix carrying
  the third coordinate vector to the normalization of $(a,b,1)$,
  one for each pair of nonnegative integers $a+b\le d$. Evaluation
  on this grid detects every nonzero homogeneous term of degree at
  most $d$. After removing normalization the dehomogenized
  polynomial is determined by the triangular grid, using the basis
  $\binom{x}{i}\binom{y}{j}$ for $i+j\le d$.
* Follow each such coordinate substitution by the $3d+1$ torus
  phases and then by $2d+1$ equally spaced real rotations of
  coordinates two and three. The latter circle has frequencies
  between $-d$ and $d$. Thus both the top torus extraction and
  the subsequent rotation derivative are finite combinations.
  By covariance one tests the original pair on the inversely
  rotated plane tags. The same list works for a lower actual top
  degree.

For a given finite frame pair $g=(L,R)$ of degree at most $D\ge1$,
take $d=kD$. Failure of invariance of a nonconstant pair can be
seen on a tag of degree at most $kD+2$. Indeed, for each plane
test $P$ above put $Q=g^{-1}\cdot P=L^{-1}P R$. The adjugate
formula gives the indicated degree bound. Test the finite change
by $g$ at $Q$ and at
$$
       (I+aM)Q,\qquad Q(I+aM),\qquad
       M=J,J^{\mathsf T},\quad a=1,\ldots,kN.
$$
Here right multiplication uses frame pair $(I,(I+aM)^{-1})$.
There are at most $(4kN+1)B(kD)$ tests. Relative to the central
test at $Q$, the terms before applying $g$ are unchanged by
constant frames. After applying $g$ the tags depend affinely on
$a$, so interpolation of the answers of degree at most $kN$
recovers the derivative there. If all the finite differences
are exact, we have exact responses at each $P$ to the left
generators $L M L^{-1}$ and the right generators $-R M R^{-1}$.
Their degrees are at most $kD$. Hence all four are constant
by the finite infinitesimal tests. Commuting with both shifts
after comparison with the value at zero forces each frame to
be constant. This proves the finite bound without any assumed
upper bound on the loop order.

## Exact checks

The [replay](local-descent.py) enumerates 148,292 connected
multigraphs with one through four vertices and at most six edges,
including self-loops and both edge types. It fixes the first
vertices to be open for each split of the labels and supplies
the minimum flux flags for closed valence at least three. This
tests the weight identity on an enlarged set of skeletons without
requiring the amplitudes to be nonzero. Precisely $1,1,3,16$ have
$H=-1$ at the respective vertex counts.

For profile degree $d=0,\ldots,12$ it takes
$p(c)=\sum_{n=1}^{d+1} n(-2)^n c^n$ and recovers rank $d$ in
(4) on $R$ of degree at most $d$. It checks the grid determinants
and both finite rotation extractions through degree twelve.
For $2\le k\le9$ it tests the centralizer and the degree-$k$
coefficient of $(I+zJ)J^{\mathsf T}(I+zJ)^{-1}$. This coefficient
is $(-1)^{k-1}E_{1k}$. For $T=I$, $V=E_{k1}$ and
$U=(I+V)E_{1k}(I-V)$, (6) gives $4(-1)^k$ with that left coefficient
and zero right coefficient. Interpolation is checked on every
parameter power through $kN$ for $2\le k,N\le9$.
Reproduce the [record](local-descent.json) from this directory.

~~~sh
python3 -B local-descent.py | cmp - local-descent.json
~~~
