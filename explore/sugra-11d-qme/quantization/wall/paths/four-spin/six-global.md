# Global gauge calculation on six spinors through open weight six and three types at seven

Work on the [six-axis bundle](six-projective.md) in the sign
of the underlying permutations of the determinant-one signed axes.
Use first the open spatial filtration, so closing a path is suppressed.
All existing currents are separate factors with arbitrary jets.
Let $E$ be the five first derivative directions, $k$ the relative
spinor momentum order and $N$ the sum of $k$ and the open first-jet
letter count. Take the exterior first-jet projection on each open
path. Splitting a second jet gives a symmetric sum in adjacent
directions, which projects to zero. Higher splits and Taylor orders
give higher jets on open paths. Filtering by momentum order and
using [open splitting](../#the-open-paths) gives the comparison on
this graded piece. Joining two exterior words uses the wedge
product of their directions, so the projection respects the frame
changes as well.

At $0\le N\le6$ the only possible summands through order three
of the shifted gauge groups are as follows. Entries at zero
are upper bounds. The entry at one is exact.
$$
\begin{array}{c|c|l}
 N&k&\text{spatial module}\\ \hline
 1&0&E\\
 3&0&\Lambda^3E\\
 5&0&\Lambda^5 E\oplus(\Lambda^2E\otimes\Lambda^3E)\\
 6&1&E\otimes\Lambda^2 E\otimes\Lambda^3 E
\end{array}
$$
Here the shifted degree is $N-k$. In terms of the gauge
cohomology sheaves it is $N-l+c-3$, with $l$ the remaining
momentum order and $c$ the sheaf degree. Thus $k=l+3-c$.
For $l>0$ the support is on the split lines by the generic
singleton contraction. Every sheaf differential from $E_2$
onward has target either zero or a positive-order group in
sheaf degree at least two, hence zero. Indeed its bidegree
is $(r,1-r)$ on $(c,-l)$ with $r\ge2$. The table therefore
bounds **every** constituent. In particular $k=1$ comes entirely
from $l=0,c=2$. At $k=2$ the positive orders would need $c\ge2$,
so only $l=0,c=1$ remains.

## Taking sections first

Every open word of length $m$ carries $\Lambda^m E$ and two
creation ends. The species factor is $\operatorname{Sym}^2 Z$
at odd $m$ and $\Lambda^2 Z$ at even $m$, by reversal. Take
graded symmetric products with parity $m$ modulo two. Write $W$
for the five relative axes, the permutation representation on
the six labels modulo its constant line. The momentum factor
is $\operatorname{Sym}^k(E\otimes W)$. At path count $p$ the
sum of the first two species rows is at most $2p\le12$
in the terms used for the ranks.
The [four-row test](six-projective.md#the-four-rows) leaves
only section degree three. This holds also with the joining
terms in the bundle, by its path filtration.

Thus take the ordinary maps $D_k$ on third cohomology. Each
differentiated momentum on axis $i$ supplies the skew action
on the same spinor. The new letter comes first in ghost order.
The simultaneous action in the constant direction vanishes
on the exterior words by symmetry of the colour product with
the fresh letter. The adjacent compositions vanish by the
gauge identity. For a spatial shape $\lambda$ let $a_k$ be its
signed multiplicity on the terms. The required upper bound is
$$
            a_k-\operatorname{rank}D_k-\operatorname{rank}D_{k+1},
                     \qquad D_0=0 .
$$
Only lower bounds for the ranks are needed.

### Characters

Write $U$ for the four-dimensional half-spin representation of
the axes, $\mathcal O(-1)\subset U$ for the tautological line
on $\mathbb P(U)$ and $R=U/\mathcal O(-1)$. Then
$Z^*=R(-1)$, since the annihilator plane at $[z]$ is $z\wedge U$.
After Serre duality the common twist is $\mathcal O(16)$.
In the representation ring each pair of dual ends costs
$\mathcal O(-2)$, with the remaining character
$$
\begin{aligned}
 \operatorname{Sym}^2 R
 &=\operatorname{Sym}^2U-U\mathcal O(-1),\\
 \Lambda^2 R&=\Lambda^2 U-U\mathcal O(-1)+\mathcal O(-2).
\end{aligned}
$$
Use the symmetric-power character of $U^*$ on $\mathcal O(d)$
at $d\ge0$ and the negative of that of $U$ in degree $-4-d$
at $d\le-4$. Intermediate twists have Euler character zero.

The [character computation](six-global.py) takes the cycle
index on equal-length words, with the sign on odd lengths.
A cycle of length $j$ substitutes $j$th powers of eigenvalues
and multiplies each internal spatial cycle length by $j$.
Within each word the spatial signs are alternating. On momentum
labels use ordinary symmetric powers, then pair the resulting
power sums with the symmetric-group character of $\lambda$.
At the axis average, a cycle of length $a$ with sign product
$\epsilon$ has eigenvalues the $a$th roots of $\epsilon$.
The two lists of cycle lengths give all 23040 signed rotations
with their multiplicities. Lift three reciprocal eigenvalue
pairs to the four half-spin weights. Also average the conjugate
half-spin values. An orientation-reversing signed reflection
normalizes the full rotation
group and interchanges the two choices without changing the
permutation sign. The central ambiguity acts trivially.

The three reductions of the 960th roots give identical
multiplicities. These are exact integers. To bound them, use
the multilinear spatial space on at most six labels. There are
at most $2^6$ choices of momentum slots and $203$ set partitions
of the rest. The dual ends embed in the constant six-space
via $Z^*\subset\Lambda^2U$. Each word therefore costs at most
36 dimensions and each momentum slot at most five. With
$\dim H^0(\mathcal O(16))=969$, the bound
$969\cdot203\cdot36^6\cdot2^6$ is below the product of the
three character primes.

### Matrix elements

For a rank lower bound take the Serre dual of evaluation at a
point for an input vector. For the output test take a constant
dual word functional in a second big cell. This extends to a
global twisted dual section. To see the extension, in a basis
starting with the line use a matrix $g$ on $U$ with
$L=g_{00}\ne0$. In the ordered pairs of complementary planes use
the annihilation basis $e_0\wedge e_i$ and the creation basis
$e_j\wedge e_k$ for cyclic $(i,j,k)$ of $(1,2,3)$. Factoring $g$
as lower unipotent times block diagonal times upper unipotent,
the surviving end matrix and the contraction of two successive
ends are
$$
 A_{ij}=(g^{-1})_{ji}/L,\qquad
 C_{ij}=-\epsilon_{ijk}g_{0k}/L .
$$
Here $i,j,k$ are basis labels, with the last expression zero
when $i=j$ and the remaining $k$ used otherwise. The first
matrix is the cofactor of the three by three Schur complement,
whose determinant is $1/L$. The second follows by moving the
annihilation part of the left end through the right one.
The twist contributes $L^{16}$. On an input with $p'$ paths
and an output with $p$, there are $2p$ surviving ends and
$p'-p$ contractions. The pole order before the twist is at
most $p+p'\le12$, proving regularity. This argument requires
no claim that the chosen finite sets of vectors span.

For a fresh singleton on axis $i$, use its creation and
annihilation coordinates $c,d$ in the input frame. Its two
surviving end factors use $Ac$. A contraction of its end on
the left against old end $j$ uses $(c^{\mathsf T} C)_j+d_j$.
Reverse the sign when the order is reversed. These are the
three parts of the Clifford action before changing the output
frame. The code obtains the axes from exterior multiplication
and contraction on three fermions. In the even half-spin basis
the invariant pairing with odd degree is exterior reversal
followed by top coefficient. The resulting six alternating
matrices encode the six axes in $\Lambda^2 U^*$. The entries
$0j$ are the creation coordinates, the complementary cyclic
entries the annihilation coordinates. The common scale of the
axes rescales the map uniformly.

For each output path, sum all orderings of its input words and
both orientations of each. Reversal of length $m$ gives
$(-1)^{m+1}$. Between consecutive words insert the indicated
contraction and on the outer ends use $A$. This is Wick
expansion with closed cycles omitted. A surviving chain has
two orientations corresponding to its two endpoint tests,
so this convention uses the unnormalized symmetric or
alternating test on those two ends. It only rescales the
output functional. The sign from sorting all the spatial
letters into the output exterior words includes exchange of
whole odd words. In particular a join from two contractions
of the fresh action is retained.

The [rank test](six-global.cpp) sums these coefficients over
the signed rotations. Adjacent quarter turns generate the
group. Modulo its central scalar there are $11520$ matrices.
The old momentum entries use $r_j$ for the first five slots
and dual tests $\delta_i-\delta_6$. Apply the row symmetrizer
after the column alternator on the multilinear spatial labels.
This has rank one in the symmetric-group representation of
shape $\lambda$ and zero in the others. The test uses arbitrary
sampled rows and columns. A discarded duplicate or a deficient
sample can only decrease the exhibited rank. All frames are
products of elementary matrices and the denominators tested
are units. The rank bounds over either prime thus apply over
characteristic zero.

The [record](six-global.log) lists the $a_k$, ranks starting
at $D_1$, and resulting bounds through $k=3$. The five positive
multiplicities are
$$
\begin{array}{c|rrr|r}
 \lambda&a_1&\operatorname{rank}D_1&\operatorname{rank}D_2&
                  \text{bound}\\\hline
 21111&230&61&167&2\\
 2211&275&62&211&2\\
 222&122&32&89&1\\
 3111&246&57&188&1\\
 321&268&54&213&1
\end{array}
$$
At $N=0$ use the same sign average on $\mathcal O(16)$,
which has no alternating summand.

## Detecting the relative derivative

Use the [marked tensors](six-source.md) $E_2=[Q,Q,F,F]_4$
and $B_3=[Q,F,F,F]_4$, with $Q=[\Psi,\Psi]/2$ and $F=\partial A$.
A derivative on the whole $B_3$ relative to $E_2$ has exactly
the five spatial multiplicities above. The product is gauge
closed with its full derivative by covariance. In the first-jet
projection at order one take its derivative on the spinor pair.

Here is a direct test of that leading symbol. Put the eight
Cartan coordinates into four blocks of two. Use three weights
and their opposites on the spinor slots, with each sign repeated
twice and divided by two. The sign rows are
$$
       w_1=(+,+,+,+),\quad w_2=(+,+,-,-),\quad
       w_3=(+,-,+,-),\qquad d=w_2w_3
$$
using entrywise products. Distinct nonopposite pairs cannot
bracket, by their Hamming distance four. For each opposite
pair fix its nonzero metric entry. Use the commuting first jets
$(d_j t+x_j,d_j t-x_j)$ on block $j$, with $t,x_j$ independent
odd one-form jets. Their Cartan action on all six spinors is
zero. Gauge boundaries therefore vanish, including the skew
splitting terms. Set
$$
       Y_i=\sum_{\substack{1\le j\le4\\\mathrm{blocks}}}
                          d_j(w_i)_j x_j^2 .
$$
On complementary pairs to $i$ the two-bracket trace uses the
block polynomial
$(d_j t+x_j)^2+(d_j t-x_j)^2=2(t^2+x_j^2)$ with sign
$d_j(w_i)_j$. The $t^2$ term sums to zero. On pair $i$ the
single-bracket trace uses
$2d_j(t^3+3t x_j^2)$ with sign $(w_i)_j$, so the $t^3$ term
sums to zero. The two traces thus test $2Y_i$ and $6tY_i$
times their common nonzero bracket and vector-trace factors.
Using the [Cartan normalization](source-colours.md#a-test-before-adjoining-old-currents)
each opposite bracket contributes its weight divided by two
times its metric entry. Exchanging entire spinor pairs is even.

Set two distinct pair-sum momenta to $P,-P$ and the third to
zero. Choose two distinct blocks where the products of the two
sign rows on those blocks differ. Extract the coefficient of
$t x_j^2x_{j'}^2$. With arbitrary spatial polarizations this
tests
$$
             P\otimes\big(A\otimes(B\wedge t)
                             +B\otimes(A\wedge t)\big)
$$
for arbitrary two-forms $A,B$. Indeed the two odd components
on each block polarize its square into a spatial exterior pair.
The annihilator on the last five indices is alternating on
slots $12$ and $345$, and odd under $(13)(24)$. Conjugating
$(35)$ gives $(15)$, so it would be alternating on all five
slots. The double transposition is even. Thus the annihilator
is zero.

Suppressing new closures does not weaken this test. One may
first retain every constant current at the same weight.
A relation modulo those currents lifts to a gauge boundary
plus a closed term with at least one constant current. At
order one every such term is exact by increasing current count
and the calculations at $N=4,2,0$. No positive jet of a current
is needed in this first-order map. For these small weights the
[projective comparison](six-projective.md) is already exact
before splitting. There are at most twelve vector labels, so
the orthogonal columns cannot violate the bound sixteen, and
no higher resolution shape can enter. Thus the test on the
actual constant comparison detects the open class as well.

This proves the order-one assertion. The calculation is on the
open graded pieces. On multiplying by additional old currents
one must still check relations coming from larger open weights
whenever those are present.

## Three spatial types at seven

At $N=7$ we test $k=2$ only in the three rows below. In
particular this is a calculation at $l=0,c=1$. On all terms
$0\le k\le7$ there are at most fourteen
ends, so again all projective cohomology is in degree three.
The three terms needed for the two adjacent ranks have
$1\le k\le3$. Thus they still have at most six paths,
and the denominator bound $p+p'\le12$ is unchanged.
In the character bound fix the momentum subset, using at
most $2^7$ choices. There is at least one momentum whose
axis costs five dimensions, and at most six remaining
labels. Thus
$$
  969\cdot203\cdot36^6\cdot5\cdot2^7
                  <1002241\cdot1003201\cdot1004161 .
$$
The [two-map record](six-seven.log) gives
$$
\begin{array}{c|rrr|rr|r}
 \lambda&a_1&a_2&a_3&
 \operatorname{rank}D_2&\operatorname{rank}D_3&
                   \text{bound at }k=2\\\hline
 4111&328&978&1445&288&689&1\\
 421&414&1207&1925&356&850&1\\
 43&111&318&576&92&226&0
\end{array}
$$
The two surviving copies occur in
$\operatorname{Sym}^2 E\otimes\Lambda^2 E\otimes\Lambda^3 E$
with multiplicity one each. Indeed the product of the two
exterior columns gives $11111,2111,221$, and appending the
horizontal two-strip gives $4111$ from $2111$ and $421$
from $221$. Neither can arise in another way.

For the lower bound take the second derivative on $B_3$
relative to $E_2$. With the same two nonzero pair sums as
above the two tested products of block signs must now agree,
since the squared momentum on both pairs is $P^2$.
For example use $w_1,w_2$ and blocks one and two. Both
products of the two signs $d_j(w_i)_j$ are $-1$.
The coefficient of $t x_1^2 x_2^2$ then gives the preceding
five-slot test tensored with $P^2$. These powers span
$\operatorname{Sym}^2 E$ by polarization. The
[three-bracket test modulo new cycles](three-colour.md)
detects this map after suppressing the closures, including
all derivative terms on the gauge letters. Equivalently in
the first-jet symbol, a new constant current at order two
leaves $N=5,3$ or $1$, where the order-two groups vanish.
With fourteen vector labels the ordinary comparison still
has no higher resolution term. This proves saturation of
both displayed bounds.

~~~sh
python3 -IB six-global.py | cmp - six-global.log
python3 -IB six-global.py 114689 | cmp - six-global.log
python3 -IB six-global.py 65537 seven | cmp - six-seven.log
python3 -IB six-global.py 114689 seven | cmp - six-seven.log
~~~
