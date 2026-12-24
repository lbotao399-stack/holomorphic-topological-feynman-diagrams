# An untruncated tenth pair through seven vectors

Use the [matched choice](matching.md) and the
[ordinary eighth row](second-spin.md) of the ninth coefficient
$H$. Write $d_S$ for transport and gauge variation with spinors
abelian and $\beta$ for insertion of the spinor bracket. Thus
$J_0,J_2$ lift the even pure and the two-spinor coefficients
at determinant ten. With $2m$ the exterior degree and $l$ the
relative spinor order, put $f=m-l$ as in the
[Clifford calculation](../clifford.md). One can arrange
$$
       E=d_S J_2+\beta J_0+T^{[2]}H=0
                       \qquad(h\le7)                            \tag{1}
$$
in **all** grades, on full lifts of the actual coefficients.
Here $h$ counts vectors. The change to the matched two-spinor
lift is confined to $f\ge7$. Consequently neither its
two-to-zero hexagon nor its [second pure contact](four-arms.md#the-two-loop-cutoff)
changes. We give the outgoing equation at eight explicitly.

## The odd part at eight

First use the [odd removal](odd-ten.md) through seven. At
eight the remaining actual odd pure coefficient $P^-_8$ is
gauge closed. In its gauge class we can arrange that each term
is a volume contraction of five single first jets and three
exterior triples, multiplied by one two-form current $D$,
allowing arbitrary old derivatives on this current. Derivatives
on the whole volume contraction may always be moved off it.
Here each triple acts as one skew matrix and the sixteen vector
indices on the eight matrices are alternated.

Indeed in the ninth-vector equation the odd part of the pure
contact on $H_9$ is of precisely this form. The only possible
volume trace uses five gauge actions against three exterior
triples in the [reduced ninth coefficient](eight-four.md#a-local-choice-through-eight).
The marked spin pair is undifferentiated. The integrated simplex
supplies the determinant on the five new letters and their
highest Clifford product is their exterior product. A tree has
no spin trace, and the pure ninth input is even. All earlier
two-spinor terms have at most one skew action or the spin
metric. A triple, triple and quintuple at nine was removed,
since the [local subtraction](eight-four.md#a-local-choice-through-eight)
there changes only the three-triple term with one current.

Take the quotient of actual point gauge cohomology with sixteen
skew letters and the sign character by the image of the displayed
volume terms. Its generators modulo translations have width at
most five. To verify this use the [two-copy filtration](odd-ten.md#all-positive-vector-counts).
At second-copy count zero this is the [one-head bound](../pure-nine/pure.md#a-six-dimensional-calculation)
at $Q=16$. At positive count only $Q=14$ with one two-form can
occur. At fourteen the [first jets](../odd.md#fourteen-gauge-letters)
give all the generators. They represent actual cocycles also
in the first complex of the two-copy resolution: the map from
actual cohomology onto that group is surjective in degree
fourteen, since any higher-count outgoing group has first degree
at most thirteen. Their products with the second-copy current,
and all translations, therefore lift this entire positive-count
piece. Under augmentation these products are the indicated
volume terms. The product image is stable under translations
and the adjoint projective operators, since the first jets are
annihilated by positive projective lowering and each current has
its natural action. The orthogonal splitting and the same
argument on the first-complex projection ensure that the width
bound passes to these quotient generators and that taking the
quotient commutes with integration with vector slots.

The class of $P^-_8$ in this quotient is transport closed by the
equation at nine. Move translations to the vectors and filter by
generator degree. For a generator of spatial type $v$ the
complementary vector weight $\lambda=(10-v_5,\ldots,10-v_1)$
satisfies $\lambda_1\le10$ and $\lambda_5\ge5$.
The [eight-vector vanishing](../spin-ten/upper/#seven-vectors)
therefore applies. Lift a transport primitive at seven by a
gauge cocycle and remove the remaining gauge boundary at eight.
Use the full simultaneous changes $-dV,-TV,-T_2V$ as in the
odd removal. These changes preserve the vanished lower odd rows
and alter the two-spinor part at ten only in $f=7$.

## A closed lift of the odd bracket

There is a gauge-closed formal lift of $\beta P^-_8$ in
$m=7,l=0$. To see this keep the alternating sixteen indices of
the volume terms free. They now give a cochain with values in
$\Lambda^{16}V$ in variable orthogonal dimension, equivariant
under rotations of $V$. In varying a skew input by $\beta$ use
each rotation plane in the [fixed metric](jacobi.md#contraction-with-the-jacobi-tensor).
Instead of contracting the resulting sixteen indices with the
volume and multiplying by the plane action on the spinor pair,
contract the same plane into the alternating sixteen indices
and use its fourteen remaining indices on the spinor pair.
Use the sign and coefficient of Clifford multiplication on
positive chirality: on a unit oriented volume the resulting
matrix is the given spin action of that plane. This is exactly
the Hodge identity in dimension sixteen. It defines a formal
contraction in every larger dimension. Derivatives on the new
spinors act only on their bracket and can be moved off them.

Here is the gauge check before specializing dimension. Use the
Euler derivative in the varied skew slot. In the gauge variation
of a bracket insertion, variation of the bracket itself is its
adjoint action. Together with variation of the other slots this
gives the negative variation in that slot of the *full* gauge
differential of the alternating tensor. This product-rule
identity is the ordinary $d_S\beta+\beta d_g$ identity with the
colour slots left free. Equivalently, differentiate the gauge
variation of the tensor in a skew variation $u$, including
$[A,u]$ from differentiating the gauge variation of $A$.
Product differentiation and this last commutator account
respectively for the spectator variations and for the gauge
action on the two spinors. The contraction to fourteen ends
intertwines the constant rotation on all labels.

The full gauge variation of the sixteen-tensor before taking
its volume is just the rotation of those sixteen ends by the
undifferentiated gauge ghost. Indeed the first jets transform
by that rotation, and the separate metric current and all its
derivatives are gauge closed. Only the undifferentiated ghost
can leave a positive term upon differentiation in $u$.
For the plane $ij$ this term is proportional to
$$
          \iota_j\iota_i\,\rho_{\Lambda^{16}}(T_{ij}) .
$$
Here $\iota_i$ contracts a basis direction and $T_{ij}$ is the
rotation generator. This operator vanishes because the rotation acts
nontrivially on an exterior basis word only when it contains
exactly one of $i,j$, and the result still contains only one.
This proves formal gauge closure without treating a volume form
as invariant in arbitrarily high dimension.

## The last Clifford filtration

Let $K_S$ be the two-spinor evaluation kernel in $f\ge7$ at
determinant ten. A degree-twenty-five element of $K_S$, counting
the two spinors, closed through eight vectors is exact through
seven in $K_S$. The following calculation proves this assertion
for derivative weight $50+h$ and $q=23-h$ skew letters.

Use the [generator filtration](../spin-ten/comparison.md#the-generator-filtration)
restricted to the stable higher grades. At $m\le8$ the only
symbols are $(m,l)=(7,0),(8,1)$. The second resolution family
has offset $17+m\ge24$ and cannot occur on the middle diagonal.
The first family is a subcomplex there and its constant
insertion preserves $f$. The free quotient $m>8$ is bounded by
ordinary splitting first. Its singleton, triple and quintuple
counts $x,b,c$ satisfy
$$
        x+3b+5c+2s+4r=23-h,\qquad x\le5,\qquad m=x+b+c ,
$$
where $s,r$ count two- and four-form currents. Keep each
allowed relative momentum strip of length $l\le m-7$.

For the first family use the [simultaneous joining and insertion](../spin-ten/first.md).
The $X_{22}$ contraction removes the relative momentum, leaving
$f=7$. There is no artificial negative edge. Both sides of the
odd chain replacement must now be retained. On the chain edge
$t=15-2(7+i)\ge0$ forces $i=0$, $t=1$. On the cochain edge
$t=3+2j$ and the excess budget $12-j$ must be at least $7+t$,
so $j=0$. The [edge words](../spin-ten/first.md#replacing-the-last-odd-chain)
are $a$ head-head singletons, $b$ triples and $c$ quintuples
with a symmetric strip of the given length. The two weight
equations are
$$
\begin{array}{c|c|c|c}
  & a+b+c & 2b+4c+2s+4r+h & \text{strip}\\ \hline
  \text{chain} & 9 &13&2\\
  \text{cochain}&10&12&3 .
\end{array}
$$

On the [seven-row shuffle](../spin-ten/first.md#the-seven-dimensional-skew-matrix)
let $p$ denote the even chain degree, $j$ the odd cochain degree,
$W$ the marked words, $i_1,i_2$ their two head counts, and $e_W$
the sum of their lengths minus one per word. With $L$ the
second column weight, $M$ the omission count and $\beta_1,\beta_2$
the shuffled two-row weight one has
$$
\begin{aligned}
 L&=i_1-|W|-2-p,\qquad \beta_2\le L\le\beta_1,\\
 2L-\beta_1-\beta_2+i_2-i_1
      &\le L+i_2-i_1=i_2-|W|-2-p <0.
\end{aligned}
$$
The strict sign follows from $L\ge0$ and $i_1+i_2\le2|W|$.
Hence $p=0$. Put
$$
\begin{aligned}
 e_0 &=13-h-2s-4r-j,\qquad d_0=e_0-e_W,\\
 M&=d_0+L+2+i_2-j .
\end{aligned}
$$
Each mark costs its length minus two plus its number of tail
ends in $M$, at least one. There are at least $L+2$ marks
with two first heads. Consequently $M\le11-2j-L$, so $j\le5$.
At $M=10$ both first rows would be omitted, requiring $L\ge5$,
impossible. Thus the first paired length is bounded by $10+h$.
Also $d_0\ge-\beta_2\ge-L$ by the shuffle formula. The total
cost $\sum_{k\ \mathrm{in}\ W}k-i_1=e_W-L-2$ therefore lies
between two and $e_0-2$. These are the finite loop bounds of the
[enumeration](high-ten.py).

## Transport on the higher filtration

Use the [passive weight tests](../twelve/transport.md) with
complementary exponent ten after attaching the old currents.
At strict degrees six and seven the first row is at most ten.
Writing $P$ for the sum of positive parts, every retained weight
satisfies one of the following alternatives in its row:
$$
\begin{array}{c|l}
6 & \lambda_4\ge3,\quad\lambda_5\ge2,\quad
                   (\lambda_2\ge5,\ P\ge13)\\
7 & \lambda_5\ge3,\quad\lambda_3\ge5 .
\end{array}
$$
The [marked-vector bounds](../spin-ten/upper/#six-vectors)
and the [higher tests](../twelve/transport.md#six-through-eight-vectors)
exclude these. In the last alternative at six the quadratic row
is impossible since negative size is at most six. At lower
strict degrees use the recorded lists, also for the terms with
positive linear cohomology. The [record](high-ten.log) leaves
only the following possible open types $w$ before the currents:
$$
\begin{array}{c|cc|r|l}
 h&s&r&\text{types}&\text{bounds}\\\hline
 1&3&0&24&w_1=10,11,\quad w_2=5\\
 1&4&0&5&w_1=4 .
\end{array}
$$

Use the [relative quotient](../spin-eleven/#strict-vector-arguments)
through strict excess two. In this quotient take the generator
filtration, then the cycle filtration before gauge cohomology.
At fixed cycle count take the open derivative degree filtration,
leaving the full action on the current jets. The passive tests
above already give zero at all positions other than the two
rows in the table. We check those rows using the actual current
action, before passing back from this filtration.

With three currents split off a passive symmetric power of
degree $w_1$ by horizontal Pieri. The remaining shape
$(w_2,\ldots,w_5,0)$ has width five. With four currents there
is no extra strip and the width is four. After dualizing the
remaining tensor the determinant power is respectively five
and six. Thus in both cases there are four ordinary momenta,
of which at least three are active, and the power is $s+2$.
Choose the first four coordinate covectors as momenta on the
open frame. On a quadratic insertion $Y$ the missing direction
needs all $s$ potentials and both lower indices of $Y$. Thus
every potential is the fifth covector, all auxiliary vectors
are horizontal and only $Y=(z^5)^2e_j$, $j\le4$, needs testing.

Choose distinct **active** rows $i,k$ avoiding $j$ and set
$X=z^i z^k e_k-(z^i)^2 e_i/2$. For the one-vector coefficient
$F$ the two-quadratic equation is
$$
            [X,Y]=0,\qquad
            \mathcal L_X F(Y)=\mathcal L_Y F(X).
$$
If $j$ is passive there is no momentum action on that row.
Otherwise the shear of row $j$ towards the fifth covector fixes
both lower directions of $X$. In the transformed frame there
are still too few fifth labels. The potential corrections on
either side vanish since the output directions are horizontal.
The left side has the [triangular action](../eleven-six/#a-quadratic-with-triangular-action)
with diagonal $-\mu_i(\mu_i-1)/2$, where $\mu_i$ is $s+2$ plus
the number of auxiliary labels $i$. All derivatives there use
the two active rows, so the passive row makes no change.
This proves $F(Y)=0$. The cubic equation follows by generation
from quadratics. No higher equation is needed in this quotient.

Lift a primitive from the relative quotient and subtract its
full differential. On the remaining subcomplex use the true
gauge cohomology and filter by total coefficient derivative
degree. The passive tests now suffice, since the strict
one-vector cohomology uses only quadratics, already removed.
Positive linear degrees were included separately. At each
successive vector count through seven the outgoing equation
makes the gauge class transport closed. Lift the transport
primitive by a gauge cocycle, then remove the gauge boundary
at that count. All changes lie in $K_S$, as claimed.

## Using the outgoing equation

Start with full lifts as in the [second source](second-source.md).
On the **ordinary** coefficients the first differentiated
identity gives
$$
                   d_S T^{[2]}H=-\beta T^{[0]}H
                                       \qquad(h\le8)
$$
in every grade. Indeed the kernel at the Jacobi tensor has at
most one action from $Z$ and four more on the hexagon. The
[plane sum](jacobi.md#contraction-with-the-jacobi-tensor) kills
all its skew degrees. The ordinary four-spinor differential
holds through eight before tracing. This proves $d_SE=0$
through eight, since $dJ_0=-T^{[0]}H$ through nine.

The error through seven already belongs to $K_S$. At eight
add the closed lift of $\beta P^-_8$ constructed above to restore
zero evaluation. Also add the difference between the paired and
ordinary contact at eight in the retained grades. This last
difference lies in the evaluation kernel and has an all-grade
gauge-closed lift. In fact the [only extra residue](matching.md#where-the-extra-term-starts)
at eight comes from the transport primitive at eight on first
jets, with no relative spinor derivative. Its residue uses the
same first jets and undifferentiated spinors. The no-new-vector
hexagon leaves that order zero, supplying the determinant on
five new first jets. The gauge differential is zero in every
grade by equivariance and positive splitting on first jets.
One can therefore retain only its $m\le5$ components, which
evaluate to zero separately. The two additions at eight change
no outgoing gauge equation at that count. By matching the
modified error now belongs to $K_S$ also at eight.

Apply the high-filtration result and subtract its primitive
from $J_2$. This gives (1) without changing any lower
quotient equation. In the [corrected source](second-source.md)
the term $T^{[2]}(0,E)$ can now occur through seven only by
the tree on the remaining eighth row. In the quotient it is
exactly that tree applied to the ordinary-minus-paired contact
difference. The tree inserts two pure metric currents and
preserves the omitted filtration. This argument does not drop
the eighth-row difference.

## The remaining tree on the paired residue

Let $\Delta_8$ be the extra paired residue at eight, $G_0$ its
four-to-two hexagon with no vector added, and $A$ the part of
the first tree substituting a spectator vector by two pure metric
currents. This is the $r=0$ vector-lowering term of the
[wall tree](../../inserted.md#three-operations), with the
original coefficient and left sign. In the retained grades
$E_8=-G_0\Delta_8$. On these terms
$$
          A G_0+G_0 A=0,\qquad
          (T^{[2]}(0,E))_7=-A G_0\Delta_8=G_0(A\Delta_8).
$$
Indeed $G_0$ differentiates only the two spinor flags and
creates five skew letters, while $A$ differentiates only vector
flags and creates no spinor. The two inserted operators are
odd. Before momentum elimination the vector substitution
transfers the sum of its own two current momenta into the old
vector slot, while the simplex currents depend only on the five
new skew arguments. This proves the identity also with all
original derivatives.

Equivalently, in the [two-spinor source](second-source.md) take
the four-spinor tree using the matched extra paired residue and
the other terms with the ordinary pairings. Then
$$
              \Gamma=G(\beta J_2)+G((TH)^{[4]})+W
                                \qquad(h\le7)
$$
with this convention on the second term and the
[signed correction](second-spin.md#the-signed-correction) $W$.
The only use of the extra eighth row on the right is precisely
$G_0(A\Delta_8)$. Its evaluation in the quotient is zero.

Run the support and plane checks with Python 3.11 or newer and
python-flint.
~~~sh
python3 -IB high-ten.py | cmp - high-ten.log
~~~
