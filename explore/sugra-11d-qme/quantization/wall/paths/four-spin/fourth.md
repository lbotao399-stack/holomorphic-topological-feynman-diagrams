# The fourth row at seven vectors and two unrestricted point images

Write $\lambda$ for a decreasing signed spatial weight, $|\lambda|$
for the sum of its entries and $P$ for the sum of the positive
ones. For the strict divergence-free vector algebra $\mathfrak n$
in five directions the following groups vanish.
$$
 \begin{aligned}
 H^6(\mathfrak n)_\lambda&=0
    &&(\lambda_1\le13,\ \lambda_3\ge3,\ |\lambda|>6),\\
 H^7(\mathfrak n)_\lambda&=0
    &&(\lambda_1\le12,\ \lambda_4\ge3,\ P\ge15).
 \end{aligned}
$$
The first holds also for $P\ge13$ in place of $|\lambda|>6$.
These tests apply also in the presence of the linear fields.

## Marked products

Use the [Euler injection](../spin-ten/upper/#marking-a-vector).
On marking one of six vectors the unmarked fifth type $\nu$
has $\nu_1\le14,\nu_2\ge3$. Thus by the
[fifth calculation](../twelve/transport.md#one-further-row-of-the-marked-vector-calculation)
it has excess five. In the second test one can first remove
$\lambda_3\ge5$ by the [width-twelve calculation](width.md).
Marking one of the seven gives an unmarked sixth type with
$\nu_1\le13,\nu_3\ge3$, hence again only its quadratic row.
The assumption on $P$ excludes excess seven.

In degree $j=6,7$ this leaves the two marked arrows
$$
 K_{j-2}^*\otimes L_{m+1}^*\longrightarrow
 K_{j-1}^*\otimes L_m^*\longrightarrow K_j^*\otimes L_{m-1}^*,
 \qquad m=|\lambda|-j+2 .
$$
Here $K_i^*$ is the quadratic row of the strict cohomology
in degree $i$ and $L_m$ is the space of order-$m$ fields.
At seven interlacing also restricts the targets in $K_7^*$ to
third entry at least three. The [replay](fourth.py) uses the
[quadratic products](seven-three.py) through this range
with their rational reconstruction. Both arrow ranks are
taken modulo $1009$. The composition is zero at each weight
and the two ranks exhaust the middle multiplicity there.

| $j$ | Weights | Incoming | Middle | Outgoing |
|---:|---:|---:|---:|---:|
| 6 | 1653 | 2865 | 39721 | 36856 |
| 7 | 357 | 116 | 3350 | 3234 |

At positive linear degree the remaining strict degree is at
most three or four, respectively. In these widths only the
quadratic row is possible then. Its positive size is at most
six or eight, excluded by the specified weights. This proves
the absolute assertions.

## The two point images

Use $K_S$ and $K$ of the [joint calculation](../twelve/joint.md),
including the cutoff on relative spinor order there. At a point
count only skew letters. Take any translation and positive-field
subquotients of
$$
                    H^{19}(K_S),\qquad H^{23}(K)
$$
preserved also by the auxiliary adjoint projective operators.
Their seventh integrated transport groups vanish at determinant
exponents eleven and twelve, respectively. Thus the reductions
of the [triple](triple.md#the-two-transport-images-before-projection)
through six do not require its spatial hypothesis on $M$.
The separate test on the final metric image still uses a
spatial bound. There one may now allow also
$$
              \mu_2\le7,\qquad
     \sum_{\substack{i\in\{1,\ldots,5\}\\\mathrm{rows}}}
              \max(10-\mu_i,0)\ge15
$$
as an alternative for a gauge generator $\mu$, since these
two inequalities give the new seventh test even after deleting
boxes from the shifted generator.

For both groups use the projective splitting and the filtration
by generator degree of the joint calculation. At determinant
exponent $N$ the coefficient type $v$ modulo translations
leaves complementary weight $(N-v_5,\ldots,N-v_1)$.
A vector cochain can use only $v_1\le N+7$. For the strict
degree seven test keep $|\lambda|\ge7$ and $P-|\lambda|\le7$.
The [enumeration](seven-images.py) uses the new test and the
three ranges of the width-twelve calculation. It separately
tests every linear contribution using the lists for strict
degrees four, two and zero. Each two- or four-form current adds
one exterior column of height one or three respectively, then
a nonempty horizontal strip.

### Two-spinor side

Repeat the [first family](../spin-eleven/first.md#spatial-bounds)
at skew degree nineteen and spatial width eighteen. With grade
$f=m-l$ odd at most five, current degree $q_c$, cochain index
$j$ and lowering index $p=0,1$, the excess and omission budget
are
$$
                 e_0=2+f-q_c-j+p,\qquad
                 e_0+f-j-7=2f-5-q_c-2j+p .
$$
Only $f=3,5$ occur. The budget is at most six. On the artificial
negative columns $m<0$ the excess is $3+m+i-q_c$ at chain degree
$i=0,1$. There must be at least $16-m-(3+m+i-q_c)$ even-even
singletons, hence $m=-1,\ q_c=0$. Apply the
[singleton weights](../spin-ten/first.md#the-end-tests) with
$t\le1$ at $i=1$, keeping the two commuting strips and a
relative strip of even length. At the odd edge the inequality
$2+m'\ge7+15-2m'$ at $m'\le7$ leaves only $m'=7$.
The available excess nine is odd while all the allowed odd
words and currents contribute even excess. At the opposite
cochain edge even $1+f-j$ is below $7+17-2f+2j$.

In the [second family](../spin-eleven/second.md#extending-the-momentum-complex)
the budget at nineteen is zero, hence $\ell=17$ without
currents or odd cochains. The last-label test after contraction
gives $2m\le10$, $m$ positive odd. At the upper edge the
budget is at most one, so $2m\le12$ excludes the entire
edge. The negative edge has negative budget. The third family
starts at degree twenty-five. In the free grades $m>8$
the possible singleton, triple and quintuple counts and
current degrees are
$$
             (4,5,0;0),\qquad (5,3,1;0),\qquad (5,4,0;2).
$$
Indeed $19\ge3m-10$ forces $m=9$. Use a relative strip of
even length at least four.

The following counts are before adding the current jets. The
rows without currents include all remaining momentum strips.
The second-family row for $m=5$ is empty.

| Family | No currents | One two-form | Two two-forms | One four-form |
|---|---:|---:|---:|---:|
| First $f=3$ | 67 | 3 | 0 | 0 |
| First $f=5$ | 665 | 104 | 10 | 10 |
| Negative | 1655 | 0 | 0 | 0 |
| Second $m=1$ | 749 | 0 | 0 | 0 |
| Second $m=3$ | 279 | 0 | 0 | 0 |
| Free | 490 | 194 | 0 | 0 |

The new fourth-row test removes ten and forty additional
weights in the first family and ten in the second, with
no weight left.

### Pure side

Use the [two-copy resolution](../twelve/README.md#the-54-transport-tests).
At point degree twenty-three the generator bounds are
$1290,121,5,5$ types respectively at open degree twenty-three
alone, twenty-one with one two-form and nineteen with either
one four-form or two two-forms. All terms with a current pass
the passive tests. Without currents the fourth-row test removes
ninety-two weights. For the thirty left use the
[rectangular calculation](../twelve/rectangular.md) at each
fixed generator weight. The [record](seven-images.log) gives
eighteen middle dimensions, all detected by the outgoing
one-box arrow. No longer move is needed. All weights here are
tested on ordinary linear subquotients, so the same exclusions
apply to the specified point images.

~~~sh
python3 -IB fourth.py | cmp - fourth.log
python3 -IB seven-images.py | cmp - seven-images.log
~~~
