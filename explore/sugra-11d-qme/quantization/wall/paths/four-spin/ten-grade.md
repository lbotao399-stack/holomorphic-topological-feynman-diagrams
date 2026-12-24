# Local descent at determinant ten with two independent spinor orders

Use the [paired frames](six-residue.md#residue-at-the-paired-root)
and the [shifted differential](source-poles.md#principal-parts).
At $h$ vector arguments let $Y_U$ be the rational component of a
degree-twenty preimage. It has $21-h$ skew letters, four spinors
and spatial degree $50+h$. We give the local test on $d_S Y_U$
that suffices for its residue error to vanish under the four-to-two
hexagon $G$ modulo Clifford grades $m-l\ge7$. Here $2m$ counts
exterior ends on the output pair and $l$ is its relative order.
The test requires the outgoing equation through eight vectors.

## Two orders at infinity

Use the frame at infinity with $s=1/z$. For a term of order $j$
in $s$ let $d_1,d_2$ count the ends of the two creation species.
In momentum variables keep the difference of the pair sums and
the two within-pair differences. Denote the orders in the latter
by $u_1,u_2$. Use the two grades
$$
                g_1=d_2-j+2u_1,\qquad g_2=d_1-j+2u_2.
$$
Each grade is nonincreasing under $d_S$. In the paired Clifford
model the constant Weyl change interchanges creation on species
one with annihilation on species two, and conversely, up to signs.
The subsequent upper triangular change adds $s$ times the
opposite creator to each annihilator. These facts follow by
conjugating by the two elementary factors of
$g_\infty(s)=g_\infty(0)\exp(-s e)$, with $e$ the upper elementary
matrix. Thus one action on the first pair raises $d_2$ by at most
two and raises $d_1$ only with a factor of $s$ for each such end.
Differentiating once in its transverse momentum pays the first
cost. The argument on the second pair interchanges one and two.

With no transverse derivative the two spinor flags of each pair
have the same substitution. Their summed action is a one-end
substitution preserving the species degrees, plus mixed creation
multiplied by $s$. This follows also from the diagonal action
and the active axis in the [single-axis calculation](axis-local.md#choosing-a-frame).
Gauge splitting preserves both grades. On a vector insertion a
transverse derivative restores at most one power of the same
transverse momentum, and derivatives in pair sums alone give
only pair sums after adding the two flags. No spectator variation
increases either transverse degree.

Pass to the quotient by all terms with $g_1\le6$ **or** $g_2\le6$.
For regular sections the quotient is finite at the given spatial
degree. Suppose $Y_U$ is regular and $d_S Y_U$ vanishes in this
quotient through eight. In the signed physical component one can
subtract a local $d_S$-boundary to make $Y_U$ zero there through
seven. For the local argument only the pure second rotations of
the [signed permutation group](lattice-three.md#the-second-rotation)
are required. They act on these species by diagonal matrices or
exchange and on the momenta by the corresponding signed exchanges.
The two tests together are invariant.

## The gauge calculation

With $p=(d_1+d_2)/2$ the number of nonempty paths, the mean grade is
$$
             w=(g_1+g_2)/2=p-j+u_1+u_2 .
$$
At fixed associated $w$ the two individual grades must both stay
constant. Hence the required part is a direct summand of the
[one-grade complex](source-grade.md#a-filtration-on-the-full-stalk),
also after the second rotations. Its gauge cohomology and induced
transport sit in the corresponding summand. Equivalently each
transverse Koszul contraction deletes a singleton of two ends
and restores the matching transverse derivative. Both grades
are preserved. We may bound the whole associated grade $w\ge7$.

After the single-axis reduction write $n$ for the open letter
count. With $s_2$ closed two-forms $D$ and $r$ closed four-forms
$C_4$ one has $n=21-h-2s_2-4r$. For the
[root torsion](root-torsion.md#filling-the-empty-factors) let
$k_3,k_5$ count frozen perpendicular triples and quintuples.
Then
$$
              k_3+k_5=w-1\ge6,\qquad n=1+3k_3+5k_5.
$$
Only $h=0,2$ occur. At zero the cases are $n=21$ with no
current and $n=19$ with one $D$. Before the single momentum
strip in the former case there are twenty boxes for four
required rows of ten. Before both momentum strips in the latter
there are $18+1=19$ for three rows of ten. At two there is only
$n=19$ without currents. The [strict vector calculation](../spin-ten/upper/#marking-a-vector)
leaves only quadratics at this width. Moving the two upper vector
labels to the target, the available $18+4=22$ boxes before the
strip do not cover four rows of ten. Thus no torsion contributes.

For the image in generic gauge cohomology intersect two spatial
bounds. Each exterior word contributes one vertical strip.
Locally the non-torsion part is represented at relative order
zero. Write $x$ for the number of active singletons and $n_i$
for the number of words of length $i$ from two to five. Then
$$
 \begin{aligned}
 n&=x+2n_2+3n_3+4n_4+5n_5,\qquad 0\le x\le5,\\
 x+n_2+n_3+n_4+n_5&\ge7 .
 \end{aligned}
$$
The $x$ singletons form one exterior column. At odd $n$ there
must be an odd number in each of the three odd directions by
the pure second rotations. The active singleton occupies only
one of them. Hence $n_3+n_5\ge2$. On the generic fibre there
are no singletons, no path-count restriction and at odd $n$
at least three odd words. In either test $n_5\le3$ since each
quintuple species is odd and its spatial column is one-dimensional.
The generic bound follows by filtering by path count after the
singleton contraction. The local bound follows by lifting a
class at order zero and projecting by the finite rotations.
Both apply to the same image.

## Transport with all current derivatives

Filter by [open spatial degree](axis-local.md#translation-and-transport)
so the open coefficient has only the linear action and the
currents retain their Lie derivatives. First make the currents
passive as well. A current of degree $i$ adds a column of
height $i-1$ and a nonempty horizontal strip. For total type
$v$ use the complementary vector weight
$\lambda=(10-v_5,\ldots,10-v_1)$.
The [enumeration](ten-grade.py) gives the counts below before
the currents, summing over current counts.

| $h$ | 0 | 1 | 2 | 3 | 4 | 5 | 6 | 7 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Open types | 403 | 538 | 233 | 325 | 127 | 184 | 58 | 92 |

For positive linear degrees remove $3,5,7$ from $h$ as applicable.
The [passive lists](../twelve/transport.md#one-further-row-of-the-marked-vector-calculation)
include these tests through strict degree five. At six and seven
retain $|\lambda|\ge h$ and negative size at most $h$. The allowed
strict weights all fall in the following vanishing ranges, with
$P$ the sum of positive entries:
$$
 \begin{array}{c|l}
 6&\lambda_5\ge2,\quad\lambda_4\ge3,\quad
                 (\lambda_2\ge5,\ P\ge13)\\
 7&\lambda_5\ge3,\quad\lambda_3\ge5,\quad
                 (\lambda_2\ge6,\ \lambda_3=4).
 \end{array}
$$
Here it suffices to meet any one test on the indicated line.
Use the [higher bounds](../twelve/transport.md#six-through-eight-vectors),
the [second-row test](../spin-ten/upper/#six-vectors) and the
[width-ten extension](ten-width.md).

At $h\le2$ with only $D$ currents the remaining open widths at
$(h,n,s_2)=(0,11,5),(1,12,4),(1,10,5),(2,11,4)$ are at most
$3,6,4,3$ respectively. Decompose the open type into exterior
columns. The [point contraction](../marked-scaling.md#point-assertion)
has base weight $100+10v'-10b$ with $v'$ vertical ghosts and
$b$ vertical indices. It is positive since $b\le6$ and the
rank-deficient locus has codimension three.

All other possible middle classes are strictly quadratic and
have linear degree zero. Filter the strict cochains by vector
excess. The first differential after the bracket is the action
of one quadratic raising the strict degree and excess by one.
To show zero at the middle it suffices to use its arrows on the
quadratic rows in degrees $h-1,h,h+1$, with no cutoff on the
outgoing cohomology. Polarize the $D$ slots and filter by the
remaining current orders, retaining one [active label](../../../odd/sextic/#the-quadratic-action).
Write $K_h^*$ for the quadratic cohomology and $T_m$ for the
closed two-form symbol of type $(m,1)$. Test
$$
 K_{h-1}^*\otimes T_{m+1}\longrightarrow
 K_h^*\otimes T_m\longrightarrow K_{h+1}^*\otimes T_{m-1},
 \qquad T_0=0 .
$$
For each intermediate weight combine the passive current strips
first. The width is at most $10+h$ by the vector index count.
If the complementary weight is $\tau$ and the quadratic type
is $\nu$, interlacing gives $1\le m\le\tau_1-\nu_5$.
The [record](ten-grade.log) gives the following ranks.

| $h$ | $n$ | $s_2$ | $r$ | Open types | Weights | Incoming | Middle | Outgoing |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 1 | 10 | 3 | 1 | 5 | 12 | 0 | 12 | 12 |
| 3 | 10 | 4 | 0 | 10 | 571 | 249 | 3473 | 3224 |
| 3 | 12 | 3 | 0 | 2 | 40 | 0 | 113 | 113 |
| 5 | 10 | 3 | 0 | 3 | 102 | 0 | 432 | 432 |

The rational quadratic products are reconstructed before
reduction modulo $1009$. At every weight the adjacent composition
is zero and the ranks exhaust the middle dimension. This gives
exactness over characteristic zero. Undo polarization by averaging.
This proves transport vanishing on each indicated gauge group.

## Local primitive and the paired residue

Start at the largest mean grade in the quotient. At the first
nonzero vector count $h$ the coefficient is gauge closed. The
equation at $h+1$ makes its gauge class transport closed. Lift
a transport primitive by a gauge cocycle at $h-1$ and remove
the remaining gauge boundary at $h$. At zero only the latter
step is necessary. Continue through seven and then to the next
lower grade, restarting at zero. This gives the asserted local
primitive. The required Taylor polynomial extends to a rational
section, as only finitely many $j$ occur in the quotient.

More explicitly, suppose $\mathbb D(B_U,Y_U)=-(B_A,Y_A)$
in the [principal-part model](source-poles.md#principal-parts).
Move the source pole at infinity by adding $\mathbb D(0,W_A)$
for its negative-power Laurent part $W_A$ and subtract $(0,W_A)$
from the preimage. Move the preimage pole by adding
$\mathbb D(0,W_U)$ in the same way. Now $Y_U$ is regular there,
$d_S Y_U=Y_A$, and both evaluations are preserved. It suffices
that the original $Y_A$ and $W_A$ be in the low grades through
the required counts, since $d_S$ cannot raise either grade.
More generally the test applies to the resulting $Y_A$.
Use the full permutation sign before moving the pole. The local
changes can be averaged over the pure second rotations. On the
formal residues impose even degrees, the two negative transposes
and pair exchange. These preserve evaluation, and the bounds are
invariant under exchanging the two grades. No averaging over other
roots is required after the move.
The formal contraction of the resulting source must be checked
after any move. Apply the preceding local correction by another
$\mathbb D(0,W)$ with $W$ regular at infinity.

For a remaining term the [frame transition](six-residue.md#residue-at-the-paired-root)
uses $\exp(zT) z^{2p-18-j}\exp(-C/z)$, with $T$ the mixed
creation and $C$ the mixed contraction. Both change the two end
counts equally. With $a$ creations and $b$ contractions one needs
$$
 2p-18-j+a-b=-1,\qquad
 d_i+a-b=17-d_{3-i}+j=17-g_i+2u_i .
$$
If $g_i=6$ the count is odd. For $g_i\le5$ the count is at
least $12+2u_i$. If this pair is traced, five skew actions can
use only ten ends. If it remains external, the relative order
is at most $u_i$, and $m-l\ge6$ gives $m-l\ge7$ after
[negative transpose](../clifford.md#the-filtration-by-symbol-order).
The sum of the finite residues is the negative of the infinity
residue coefficientwise. This proves
$$
   G_{\rm pair}\big(R(\operatorname{pp}Y_U)\big)=0
                                 \qquad(h\le7)
$$
in the Clifford quotient. The same zero holds on any additional
local summand with $\max(d_1,d_2)-j\le6$ because neither pair
can be traced. This last test is on the summand itself and need
not be preserved by its differential.

Thus for a preimage as above with the required local source,
$d_S G_{\rm pair}(R(B_U))=G_{\rm pair}(R(B_A))$.
Exchange of the two hexagons gives
$B G_{\rm pair}(R(B_U))=0$ by the
[paired identity](jacobi.md#an-arbitrary-four-spinor-input).
Existence of the preimage and matching $G_{\rm pair}(R(B_A))$
to the required source are separate conditions.

~~~sh
python3 -IB ten-grade.py | cmp - ten-grade.log
~~~
