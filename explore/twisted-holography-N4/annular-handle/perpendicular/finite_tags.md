# Which polynomial insertions can acquire endpoint corrections?

Use the [transverse pair](README.md) with $N$ colors and $k$ copies
of either auxiliary parity. The auxiliary fields stay frozen. Use a
single polynomial matrix tag from the odd auxiliary block to the
even one, the [ordinary tree transfer](all_tags.md), and local loop
terms with the stated coordinate characters in every unitary frame.
The dependence on the external Taylor coefficients is polynomial at
fixed tag order. We work with endpoint terms, disregarding the
source-independent scalar normalization of the vacuum.

**Universal criterion.** Include the integer ghost grading and
the insertion Ward identity. For positive integers $N,k$ the above
constraints force the tree answer for **every** one-way polynomial
tag precisely when
$$
                         N=1\quad\text{or}\quad kN\le2.
$$
Outside this range explicit endpoint additions satisfy the same
constraints. The converse describes the freedom in local cochains.
Evaluating the actual loop transfers could remove that freedom.
At every size the coefficient containing no D3 ghosts keeps the
tree answer.

## A finite-rank bound including the antifields

Let $r\ge1$ be the number of mixed pairs, $t$ the number of tags
and $h\ge1$ the number of loops. Among the $r$ columns let $i$
be of type $T_+\psi$, and among the $r$ rows let $j$ be of type
$S_-\bar\psi$. The remaining $r-i$ and $r-j$ entries are the even
antifields $u,\bar u$, so they have no Grassmann bound. However
the auxiliary block characters require
$$
       t=i-(r-j)=j-(r-i).
$$
Indeed the tag has one plus output, each $\psi$ one plus input
and each $\bar u$ one plus output. The minus equation gives the
second expression. The mixed point modes have no independent jets.
Consequently $i,j\le kN$ and
$$
           t\le\min(i,j)\le kN,\qquad t\le r\le 2kN-t.
$$
Every term with $t\le2$ vanishes by the
[polarized character test](all_tags.md#local-loop-terms-and-convex-separation).
In particular **every polynomial tag at $kN\le2$** has exactly the
tree point interaction and integrated determinant of that calculation.
There is no bound on its normal degree. This includes the rank-two
color calculation with one auxiliary copy of each parity.

## A loop bound without a degree restriction

In the integer grading, give the tag ghost degree zero as for
the integrated mass. The coupling of a connected term is
$\hbar^d$ with $d=r+h-1$. Indeed cubic trace vertices carry
$\hbar^{-1}$, propagators $\hbar$ and each mixed external
coefficient $\hbar^{1/2}$ by [rescaling](README.md#3-signs-of-the-mixed-cyclic-cubic).
The [ghost grading](../../finiteN_k2/quantum-brane/README.md)
gives $\hbar$ degree $-2$, a D3 jet with $l$ exterior generators
degree $1-l$, and each even endpoint degree $-1$. Thus for
a ghost-neutral local term there are at least $2d+r-t$ ghost
letters. Only these letters have positive degree. The two
tangent characters allow a total derivative order of $2d$ across
**all** D3 inputs.

Let $g_0,g_1,g_2$ count ghost letters with zero, one, or at
least two derivatives, respectively. It follows that
$$
 g_1+2g_2\le2d\le g_0+g_1+g_2-(r-t),
 \qquad g_2\le g_0-(r-t).
$$
The odd matrix entries imply $g_0\le N^2$ and $g_1\le2N^2$.
Consequently
$$
                    3\le t\le r\le d\le 2N^2-(r-t).
$$
In particular for **one color and arbitrary auxiliary size** all
positive-loop endpoint terms vanish for every polynomial tag.
For general sizes they cannot affect the term containing no D3
ghosts. This last assertion includes products of such insertions
in the exponential, since Berezin integration over the mixed rows
and columns contracts no D3 ghost.

There is a stronger conclusion for corrections independent of the
constant ghost after extracting its prescribed gauge coupling.
Then $g_0=0$ forces $r=t$, $g_2=0$, $g_1=2d$ and $d\le N^2$.
Every endpoint is odd. The other D3 inputs have degree zero and
no derivatives, hence are precisely the three scalar matrices.
This argument classifies relative terms and does not require that
every possible absolute transfer have this form. Conversely an
even simultaneous invariant in these odd endpoints, scalar
matrices and first ghost derivatives satisfies the insertion Ward
equation when added to the mass. The proof for (2) below uses
only those properties.

## Cubic tags

For any matrix polynomial of total degree at most three, write $d_s$
for the total number of coordinate factors $w_s$ in the tags and
$k_s$ for the number of D3 normal contractions in direction $s$.
Then
$$
 3t\ge\sum_s d_s=3(r+h-1)+\sum_s k_s\ge3r\ge3t.
$$
At equality **only one loop** can contribute, $t=r=i=j$,
all tags are homogeneous cubic parts and there is no normal
contraction. Only gauge ghost jets can occur as D3 letters.
The two tangent derivative totals are each $r$. The endpoint
variables are all odd. In particular no correction contributes
to the ghost-free coefficient of the integrated determinant.

Suppose now $k=1$. Let $f$ be the homogeneous cubic part, with
the lower terms unrestricted. The possible normal coefficients
of loop terms are precisely the polynomials of degree $r$ in $f$
of the form
$$
                 \sum_{4a+6b=r} c_{ab}\,S(f)^a T(f)^b.            \tag{1}
$$
Here “possible” means allowed by the characters. Below we also
show sharpness for the local insertion Ward identity. We do not
infer which coefficients a specific loop integral realizes.

In particular, the bare tree source remains exact for the following
classes, including arbitrary noncommuting color arguments.

* For $N\le3$ every scalar cubic tag is allowed.
* For $N=4,5$ it suffices that $S(f)=0$. In particular $f=x^3+y^3+z^3$
  works although its Newton polytope contains $(1,1,1)$.
* At every $N$ it suffices that $S(f)=T(f)=0$.

Here $x,y,z$ are the three normal coordinates. A source power of
positive tag order with no mixed endpoints violates the auxiliary
characters. For the stated classes the
[ordered quantization](tachyon.md#3-ordered-coefficient-and-the-sign-of-movement)
of the full tag is therefore the mass on a single mixed pair.
Its determinant, including all lower terms, gives the source with
the prescribed Berezin orientation.

## Proof of the invariant calculation

For $f(w)=F(w,w,w)$ use its symmetric trilinear tensor $F$.
To define $S$, put one copy at each of four vertices. At the face
opposite each vertex contract the three indices, one at each
incident vertex in increasing order, with the alternating tensor
$\epsilon^{123}=1$. Multiply over the four faces and sum the
indices. For $T$, let $H(f)$ be the cubic determinant of the matrix of
second derivatives of $f$, and $D H_f$ its derivative as an endomorphism
of the ten-dimensional space of cubics. Take
$$
                  T(f)=\operatorname{Tr}((D H_f)^3).
$$
Composition of $f$ with a matrix $g$ multiplies $S$ by $(\det g)^4$.
Since $H(f\circ g)=(\det g)^2 H(f)\circ g$, it multiplies $T$ by
$(\det g)^6$.

With $k_s=0$ the characters require the coefficient $P$ to obey
$P(f\circ g)=(\det g)^r P(f)$ for each diagonal rotation in each
orthonormal frame. This gives the identity for all unitary matrices
by diagonalization, then for all invertibles by polynomial continuation
of diagonal entries and singular value decomposition. All remaining
color, tangent and endpoint indices can be held fixed.

Here is a short proof of the classical ternary cubic invariant result
in these conventions. Put $F_0=x^3+y^3+z^3$. The translates of
$a F_0+6bxyz$ contain a complex open set. At $F_0$ the nine infinitesimal
linear changes give the independent monomials $w_i^2 w_j$ and the $b$
variation supplies $xyz$. A coordinate transposition fixes this
two-parameter family, excluding all odd $r$. At $r=2$ polarize on
two cubes of linear forms. There is an unused third direction in
which to scale, forcing the bilinear coefficient to vanish. Cubes
span by polarization. At degree four the face product gives
$$
 S(a F_0+6bxyz)=24b(b^3-a^3).
$$
In fact the only index patterns are all mixed at the four vertices
or three pure and one mixed. For all mixed there are 24 signed units
in total. For three pure, choose the mixed vertex and permute the
three pure colors, giving 24 negative signs. One can check the
first count by fixing the first face, then summing the remaining
three alternating tensors as in the [finite calculation](finite_tags.py).
At $F_0$, $D H$ maps a cube to $216xyz$, sends $xyz$ to zero
and sends $w_i^2 w_j$ to $72 w_j^2 w_l$ for distinct $i,j,l$.
Thus $T(F_0)=6\cdot72^3$.

The orbit closure of $F_0$ over the complex numbers is irreducible
as the closure of the image of the invertible matrices. Its dimension
is nine by the differential just computed and the dimension of the
domain. Its ideal is generated by an irreducible polynomial dividing
$S$, since a height-one prime in a polynomial ring is principal.
The generator is homogeneous by scaling and transforms by a character,
since its line is preserved. On diagonal matrices this character is
a Laurent monomial with equal exponents by permutation, and scalar
matrices fix the exponent to be the polynomial degree. This determines
the character on the dense diagonalizable set. The exclusions through
degree three force the generator to be $S$ up to a constant.

For any degree $r>0$ with $P(F_0)\ne0$, scaling the first coordinate
by a primitive cube root forces $3\mid r$. As $r$ is even, subtract
a multiple of $T^{r/6}$ to make the value zero. Every remainder
zero at $F_0$ vanishes on its orbit, hence is divisible by $S$.
The quotient has weight $r-4$. Induction proves (1). Restricting
a relation to scalar multiples of $F_0$ eliminates its terms with
no $S$. Dividing and repeating proves independence. The resulting
dimensions also hold over the rationals since both generators and
the coefficient systems are rational.

## A sharp test at the level of the local Ward equation

For a nonzero polynomial $P$ in (1) at positive degree $r\le N$ set
$X=\partial_{z_1}c$ and $Y=\partial_{z_2}c$. Take the ordinary
matrix difference $XY-YX$ with Grassmann entries. A local term is
$$
       \hbar^r P(f)(\bar\psi\psi)^r\,
                  \operatorname{Tr}((XY-YX)^r).                    \tag{2}
$$
Each pair contributes one power of $\hbar$ by
[endpoint rescaling](README.md#3-signs-of-the-mixed-cyclic-cubic)
at one loop. The $2r$ ghost jets cancel its
[ghost degree](../../finiteN_k2/quantum-brane/README.md).
The auxiliary, tangent and normal characters all balance.
Classically the two derivative ghosts transform by the graded
adjoint action of $c$ since $Q_0 c=c^2$. Thus the trace is
invariant, as is $\bar\psi\psi$ under the simultaneous action.
The term is independent of both antifields. Adding any multiple
to the mass interaction preserves the
[insertion equation](tachyon.md#4-quantum-equation). In fact
every positive-order operation differentiates at least two
superfield slots at the common odd coordinate. Ghost derivatives
supply all three exterior factors and scalar derivatives supply
two, so the product vanishes also on every power of the insertion.
The point Laplacian has zero action on the added exponential and
its cross term with the ghost coupling is just the simultaneous
gauge action.

The [independent proof](../../../../notes/reviews/2026-12-13-finite-tags.md)
shows nonvanishing of the trace for every even $r\ge4$, using
traceless off-diagonal entries supported on an $r$-dimensional
block. At $r=N=4$ the [replay](finite_tags.json) uses four
independent odd coefficients in each of $X,Y$, on the matrix
units with zero-based indices
$$
 X:\ (01,02,03,10),\qquad Y:\ (01,10,20,30).
$$
There are 32 closed words and their common top coefficient sums
to $-32$ in this order. The paired odd integral multiplies it by
$4!$, giving $-768$ before the invariant and $\hbar^4$. For $f=6xyz$
the invariant $S$ is $24$. This changes a coefficient of the
integrated source at the level of cochains. Thus the range of
the scalar-cubic vanishing criterion is sharp for these constraints.
No claim of cohomological independence or of generation by a
particular annulus graph is needed here.

## Exhaustion of the other sizes

Only $N=3,k=1$ and $N\ge2,k\ge2$ need witnesses beyond (2).
For the first take the degree-four piece of the tag and evaluate
on three copies of it the symmetric form sending fourth powers
of three linear forms to their determinant to the fourth power.
This form is well defined by polarization in each variable. At
$x^4+y^4+z^4$ its value is six. Use this coefficient in (2),
with $\hbar^4$, three endpoint pairs and the fourth trace power.
Here $h=2$, and each normal and tangent direction has the required
total four. The [exterior calculation](../../../../notes/reviews/2026-12-13-finite-tags.md)
gives $-1584$ in the indicated order. With two auxiliary copies
and two colors, the same calculation instead gives a nonzero
three-tag invariant at one loop. Extending either a color or an
auxiliary matrix by zeros preserves these polynomial tests, since
one may check a coefficient supported entirely on the original
indices. This covers every remaining case.

Run in this directory with SymPy.

~~~sh
python3 -B finite_tags.py | cmp - finite_tags.json
~~~

The [matrix example](../../../../notes/reviews/2026-12-13-finite-tags.md)
uses two copies of each auxiliary parity and two colors. It already
gives an allowed term of order three in the tag with a nonzero
coefficient $-216$ in the indicated exterior order. Thus the
scalar assumption in (1) is essential.
