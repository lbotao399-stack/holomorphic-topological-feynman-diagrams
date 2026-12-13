# The bare third-order curvature fails the classical cocycle condition

On the holomorphic fivefold, the bare third-order integrated ten-cochain
$O_3$ has **nonzero Chevalley–Eilenberg differential**. With the common
loop factor stripped as in the [local curvature calculation](../README.md),
the following are three exact coefficients.

| Algebra | Eleven-slot test | $(Q_0O_3)$ |
|---|---|---:|
| $\mathfrak{sl}_N$, $N\ge8$ | Three paired projectors and a five-cycle | $-1/72$ |
| $\mathfrak{sl}_N$, $N\ge5$ | Three paired projectors and a two-dimensional block | $-1/36$ |
| $\mathfrak{sl}_2$ with the cyclic basis and identity metric | [Eleven waves in three colors](../sl2/README.md) | $1850472337/19440000$ |

In these algebras $O_3$ therefore does not by itself define a classical
cohomology class. A change $O_3\mapsto O_3+Q_0B$ cannot repair
nonclosure since $Q_0^2=0$. This is the bare open prescription,
with its [nonzero one-loop anomaly](../../cs-class/REPORT.md) still
present. Cancelling lower orders by extra sectors or changing the
lower operations would change the question. No assertion about a
coupled theory is needed. These tests do not classify every Lie algebra.

## Which cochain is tested

Use translation-invariant integrated ghost polynomials, equivalently
their alternating plane-wave coefficients at $\sum_i p_i=0$.
Each label is $L_i=(X_i,p_i)$ with color $X_i$ and holomorphic
covector $p_i$ in five coordinates. The classical variation
$Q_0c=-[c,c]/2$ acts by
$$
 (Q_0 O)(L_0,\ldots,L_m)
 =\sum_{0\le i<j\le m}(-1)^{i+j}
 O\big(([X_i,X_j],p_i+p_j),L_0,\ldots,\widehat L_i,\ldots,
                                      \widehat L_j,\ldots,L_m\big).
$$
The hats omit the indicated entries. In particular all terms respect
momentum conservation. This tests the differential **modulo total
derivatives**. A nonzero value there also rules out closure before
taking that quotient.

Here is the full ten-slot formula. Use the 83 unrooted graphs marked
as bulk graphs in [rooted.jsonl](../rooted.jsonl). They have fourteen
cubic vertices and sixteen internal edges. Their ten bivalent vertices
carry one external slot each, ordered by vertex number. At every vertex
use the cubic tensor $f(X,Y,Z)=\langle X,[Y,Z]\rangle$ in incoming,
external, outgoing order with incident edges in edge order. Contract
the internal indices with the inverse metric. Denote the resulting
ordered tensor by $C_G$ and the sign of moving the local triples to
ordered internal tail-head pairs followed by external slots by $\chi_G$.
Write $K_G$ for the [five-coordinate projective kernel](../../../../code/htk/CONVENTIONS.md)
with the designated sources at the corresponding vertices and zero
elsewhere. The final vertex is grounded. With $\pi$ running over
permutations of the ten labels,
$$
 O_3(L_0,\ldots,L_9)
 =\sum_G\frac{\chi_G}{|\operatorname{Aut}G|}
   \sum_{\pi}\operatorname{sgn}(\pi)
   C_G(X_{\pi(0)},\ldots,X_{\pi(9)})
   K_G(p_{\pi(0)},\ldots,p_{\pi(9)}).
$$
There is no division by $10!$ for this polarized coefficient. At one
and two loops use the identical rule on the hexagon and on the four
theta graphs, respectively.

Pairing the nine-wave local curvature on one undifferentiated ghost
with the tenth color at the balancing momentum gives this $O_3$.
Indeed all positive operators through three loops require at least two
inputs. Only $Q_3Q_0$ acts, and the two assignments at $Q_0$ cancel
its factorial. The inserted vertex becomes a marked bivalent position.
Summing its possible marks with their stabilizers gives precisely the
unrooted divisor above. [detector.py](detector.py) checks the transported
local sign against $\chi_G$ for every one of the $83\cdot 10$ choices.
This identifies the tested cochain, including its sign, independently
of the nonzero nine-wave number.

## Direct evaluation with three paired projectors

Use the fundamental trace form on $\mathfrak{sl}_N$ and write $E_{ij}$
for a matrix unit. Let $e_1,\ldots,e_5$ be the unit covectors. Put
$H_i=E_{ii}-I/N$ for $i=1,2,3$. The first six labels are the three
colors $H_1,H_2,H_3$ in that order at momentum $e_1$, then the same
three in that order at $e_2$. Take the four remaining colors
$B_1,\ldots,B_4$ supported in the complementary block on indices
$4,\ldots,N$. Their momenta $q_1,\ldots,q_4$ have sum $-3e_1-3e_2$.
Write $r_j$ for their last three entries.

For these slots the entire cochain is
$$
 O_3=\frac{\det(r_1,r_2,r_3)^3}{4320}
      \sum_{\pi\in S_{\{2,3,4\}}}
       \operatorname{tr}(B_1 B_{\pi(2)} B_{\pi(3)} B_{\pi(4)}).
 \tag{1}
$$

### Color multiplicity

The trace form permits the full matrix-unit propagator since the
central direction vanishes at every cubic. The same observation
permits replacing $H_i$ by $E_{ii}$ separately in every color tensor.
Expand each cubic as the difference of its two cyclic traces. Joining
the traces along a spanning tree gives one word, and each of the three
remaining edges increases its number of words by at most one.
A trace containing a projector and a complementary-block letter, or
two distinct projectors, is zero. To survive, the three projector
colors each require their own trace and the remaining block requires
one more. Thus there are exactly four occupied traces with lengths
$2,2,2,4$. In particular no empty trace can supply a power of $N$.

The three projector pairs can be assigned to the three two-letter
words in $3!$ ways. Their simultaneous permutation on the two triples
has positive sign. All $2^3$ choices of which end of each pair gets
the first momentum are retained. For any cyclic order of the four
remaining letters, the four possible starts have identical combined
scalar and exterior sign. This gives the factor $3!\cdot4=24$
per cyclic order after fixing the pair orientations. The six cyclic
orders have the same coefficient by the determinant calculation below.
A directed four-cycle of distinct matrix units extracts one such
coefficient, with trace one.

### Scalar coefficient and its independent replay

Along a bivalent chain orient the edges consistently. In the current
determinant the two adjacent cycle columns have the same cycle vector.
Subtract consecutive columns to obtain the cycle vector tensored
with the source at that bivalent site by conservation. For the two
triples the resulting six columns fill the first two coordinates in
each of the three cycles. A nonzero term needs both three-by-three
cycle minors. Its residual determinant sees only the last three
coordinates. In these coordinates the four remaining momenta have
sum zero. Relative to the reference triple of unit vectors and
fourth vector $(-1,-1,-1)$, their common linear transformation
contributes $\det(r_1,r_2,r_3)^3$, one determinant per cycle.
The identity extends to singular triples by polynomiality. Exchanging
any two of the four labels changes this factor by a minus sign, which
cancels the exterior sign. This proves the cyclic multiplicity and
the dependence on all momenta in (1).

[detector.py](detector.py) traverses the trace cycles for every local
ordering at each of the 83 graphs. For the determinant it contracts
the six bivalent sites using the
[series reduction](../curvature_check.py). A segment of $l$ edges
and total resistance $R$ contributes $R^{l-1}/(l-1)!$, with two extra
powers of the cycle determinant retained in the denominator. The
two possible types of reduced core use beta integrals and the
[tetrahedron cut](../../../nonSP/verify/k4_periods/core.py).
The [receipt](detector.json) gives every signed contribution.

[independent.py](independent.py) first expands the nested matrix
commutators on a spanning tree. It cuts the resulting trace at its
three chords by the inverse trace pairing, enumerates the surviving
matrix-unit assignments, and uses the **original five-coordinate
determinant** on each remaining group. It uses the
[original numerator integrator](../third_order.py) in place of the
three-coordinate contraction. The two calculations agree separately
on the rational and $\zeta(3)$ coefficients of all 83 graphs. There
are 2,421 integrated groups in each calculation. Their sum in this
order of coefficients is $(1/4320,0)$.

### The eleven-wave differential

Keep the six projector labels and take five complementary-block
momenta
$$
 e_3,\quad e_4,\quad e_5,\quad (0,0,1,2,3),\quad (-3,-3,-2,-3,-4).
$$
They supply the required momentum balance. Only brackets within the
last five colors can be nonzero.

* For $N\ge8$ use
  $(E_{45},E_{56},E_{67},E_{78},E_{84})$.
  With the entries numbered from zero within these five slots,
  the only nonzero pairs in lexicographic order are
  $(0,1),(0,4),(1,2),(2,3),(3,4)$.
  Using (1) their signed numerators over $4320$ are
  $1,1,1,-64,1$. Thus $Q_0O_3=-60/4320=-1/72$.
* For $N\ge5$ take $E=E_{45}$, $F=E_{54}$, $H=E_{44}-E_{55}$
  and use $(E,F,H,H,H)$. The seven nonzero pairs in lexicographic
  order have numerators $12,-32,32,4,4,-108,-32$ over $4320$.
  Their sum gives $Q_0O_3=-120/4320=-1/36$.

The script computes all 55 matrix brackets in each test and all
six cyclic traces in every surviving term. Formula (1) proves that
the quoted results are unchanged in larger ranks for the indicated
traceless projectors. By complexification the nonclosure also holds
on the compact real forms.

## The inhomogeneous Ward identity

Here is an independent route for deciding closure. In the conventions
of [matrix_cycle.py](../matrix_cycle.py) it gives
$$
 Q_0O_3+Q_1O_2+Q_2O_1=0 .
 \tag{2}
$$
The scalar integration uses $K_a$. The rooted operation $Q_a$ has
factor $(-1)^a$ in front of the Wick removal in reverse edge order,
head before tail, divided by the root stabilizer. At order zero its
two output slots give divisor two. This gives the stated $Q_0$.
The unrooted $O_b$ uses the forward tail-head sign $\chi$ as above.

To prove (2), sum over connected graphs of fifteen cubic vertices
with seventeen internal edges and eleven labelled external ghosts.
Allow the two external flags at a vertex when present. In particular
a bridge with a terminal cubic carrying two outputs must be included.
Fix the last vertex as ground, with total external momentum zero.
For a spanning tree $T$ let $B_T$ be its grounded incidence minor
with positive tail sign. Let $\sigma_T$ be its determinant times
the permutation sign of moving its edges first. On projective
resistance space of dimension sixteen take the fifteen-form
$$
 (-1)^3\sigma_T\,d^5 y_{c_1}\wedge d^5 y_{c_2}\wedge d^5 y_{c_3},
$$
where the $c_j$ are the ordered cotree edges. Multiply by the ordered
color tensor and $\chi$ of the full graph. The form is closed, and
the product with its domain orientation is invariant under vertex
and edge relabelling, edge reversal and changes of the local flag
orders. In particular changing the final ground changes the oriented
tree minor according to the vertex permutation, as follows from the
zero sum of the full incidence columns.

Use the [resistance-sector Stokes argument](../../../six-d-Q3/direct-color/README.md)
with five current coordinates. Explicitly the tree-flow numerator
and tree denominator on each ordered ratio cube divide by the same
minimal monomial of the denominator. Greedy spanning trees give its
positive constant term after division, so every boundary restriction
is regular. Equal-time faces cancel. On shrinking a proper edge
set the surviving trees restrict to maximal forests in the set
and to trees outside. Their weights factor. The outside currents are
those of the contracted graph, and the inside sources are corrected by
subtracting the signed outside divergences. This proves the same
spoke-current insertion rule on integrated cochains, including all
spectator momenta.

For a shrinking set of loop number $b$ the inside projective dimension
must be $5b$ and the outside one $5a$, where $a=3-b$. This follows
by counting inside and outside cotree differentials, since only the
inside block can differentiate the inside ratios. Multiple nontrivial
components have a null relative scale. A missed internal edge leaves
a quotient self-loop with zero current differential. Thus a contributing
collapse consists of one connected induced subgraph with $5b+1$
edges and $4b+2$ vertices. The quotient has $4a+1$ ordinary vertices
and the collapsed insertion. In either tight graph any subset of
loop number $h>0$ must have at least $5h+1$ edges. Its cycle-law
differentials are supported on those edges and kill their common
scaling direction, so a violation would make the top form zero.
Consequently only the admissible tight graphs can contribute.

To see the signs, take the edges of the inside graph first, its
own ground last among its vertices, and order all vertices as the
inside vertices except that ground, then the ordinary outside
vertices, then the inside ground. This last vertex is the full
ground. The inward scaling parameter at zero gives outward sign
$(-1)^{5b+2}=(-1)^b$ in the projective orientation, while the
tree minor is block triangular and shuffling its rows gives
$(-1)^{b(4a+1)}=(-1)^b$. Also
$(-1)^3=(-1)^a(-1)^b$, precisely the conversion from cycle-major
current forms to the two $K$ kernels. In dimension five this
conversion is $(-1)^n$ at loop order $n$ by the differentiated cycle
equations.

For the color sign move the $4a+1$ outside triples past the $4b+1$
initial inside triples to put the outside interaction before the
inside word. This contributes $-1$. Remove the inside pairs with
the unrooted sign. The remaining removals are those of the rooted
operator, since a spoke now hits an inside output. Reversing the
order of pairs is even, and reversing the two ends in each of the
$5a+1$ outside pairs gives $(-1)^{5a+1}$. The combined sign is
$(-1)^a$, exactly the one in the rooted convention.

At $b=0$ the inside sum resolves a four-valent vertex. The three
flag pairings have the same residual sign and give the Jacobi tensor
paired with the fourth flag, hence zero. For the other faces,
labelling all vertices and dividing by $15!$ gives the factor
$$
 \binom{15}{4b+2}\frac1{15!}
 =\frac1{(4b+2)!(4a+1)!}.
$$
The inside external flags are uniquely the remaining spectators
and the assignments bound to the outside spokes. This is the
ordinary labelled expansion of the integrated cochain followed by
the rooted operator, with both symmetry divisors. The three remaining
face types therefore give (2).

For the directed hexagon use local order incoming, output, outgoing.
Here $\chi=-1$ and $K_1=-\det(p_1,\ldots,p_5)/120$ by integrating
the constant projective one-cycle density. Its dihedral divisor is
12 and there are $6!$ assignments. The color polynomial is the trace
of the sixth power in the adjoint representation. Thus $O_1$ is
one half of the momentum determinant times the symmetric polarization
of $\operatorname{Tr}_{\rm ad}((\operatorname{ad}X)^6)$.
On the three-dimensional simple algebra with cyclic bracket and
identity metric the trace is $-2\langle X,X\rangle^3$. Its polarization
gives $O_1$ equal to $-1/15$ times the determinant times the sum over
the fifteen pairings.

The [three-dimensional color calculation](../sl2/README.md) proves
$O_2=0$ in that algebra and evaluates $Q_2O_1$ by all seventeen
rooted theta graphs. [check_sl2.py](check_sl2.py) uses the same
scalar minor expansion and independently contracts the nine cubic
tensors and the six-index pairing tensor, retaining all $3^{11}$
external color entries at each root. For each ordered product of
three minors it sorts the slots first by color, then by membership
in those minors. An inversion has sign $(-1)^{1+j}$ if its slots
belong to $j$ common minors. Equal color and equal membership of
even size kill that summand by alternation. The remaining
$3!3!5!$ assignments within colors are evaluated explicitly. All
seventeen separate rational coefficients agree. Inserting the
hexagon normalization into (2) gives
$$
 Q_0O_3=-Q_2O_1=\frac{1850472337}{19440000}.
$$
This result and the direct matrix-block calculations are independent.

## Reproduction

Run in this directory with Python, NumPy, SymPy, NetworkX and
python-flint.

~~~sh
python -B detector.py | diff - detector.json
python -B independent.py
python -B ../sl2/insertion.py
python -B check_sl2.py
~~~
