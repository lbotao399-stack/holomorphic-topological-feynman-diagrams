# A simultaneous free representative at six and seven vectors

At determinant nine use the [old metric completion](all-source.md#the-input-after-metric-completion).
Thus $Z'$ is the two-spinor term after subtracting the spin metric
variation of the pure coefficient $P$, and $C'$ is the four-spinor
term after both metric replacements have been subtracted. Use
$Q=[\Psi,\Psi]/2$ and $F=\partial A$ in the
[explicit bracket conventions](five-source.md).
There are choices for which $Z'_7$ has only single paths,
$C'(7)=0$ and $C'(6)$ is a sum of just the following free marks.
The $s,r$ columns count the old $D,C_4$ slots, with arbitrary
derivatives on each of them.
$$
\begin{array}{c|l}
 \text{mark}&(s,r)\\\hline
 [Q,Q,F,F]_4 &(5,0),(3,1),(1,2)\\
 [Q,Q,F,F,F,F]_6 &(4,0),(2,1),(0,2)\\
 [Q,F,F,F]_4\otimes[Q,F,F,F]_4 &(3,0),(1,1)\\
 [Q,F,F,F]_4\otimes[Q,F,F,F,F,F]_6 &(2,0),(0,1)
\end{array}
$$
On the last two rows allow arbitrary derivatives on the **whole**
bilinears. Use odd exchange and integration by parts, including
relative order zero. The equation is
$$
                       d_X C'(6)=-\delta Z'_7
$$
on these free coefficients before colour evaluation. Here $\delta$
varies the explicit letters and fourth traces only. This result
uses the full outgoing equation on seven vectors.

## Passive tests

Write $\mu$ for the nonnegative spatial type of a coefficient,
padded to five rows, and $\lambda=(9-\mu_5,\ldots,9-\mu_1)$ for the
required vector weight. On filtering by increasing vector Taylor
excess, the [marked six- and seven-vector tests](../spin-ten/upper/)
give the following necessary conditions at passive transport degrees
six and seven:
$$
 \begin{array}{c|c}
    6&\mu_3\ge7\ \text{or}\ \mu_4\ge5\\
    7&\mu_3\ge5 .
 \end{array}
$$
In fact if $\mu_3\le6,\mu_4\le4$ then $\lambda_2\ge5$ and
$\lambda_1+\lambda_2+\lambda_3\ge13$. The first inequality excludes
higher excess at six, the second the quadratic row. At seven one
uses $\lambda_3\ge5$. Positive linear cohomology leaves at most
three or four strictly nonlinear fields respectively, also excluded
by the [lower rows](source-types.md#which-types-are-needed).
The bounds hold on every linear subquotient.

## Removing the three paths from the two-spinor coefficient

At seven the [exterior representatives](../lower-nine/) have
$3b+5c+2s+4r=13$, with $b,c$ triple and quintuple counts,
$b+c$ odd and $c\le1$. All three-path terms are separately
transport closed since $d_XZ'=-\beta_4P$ uses a single triple.
For two triples and a quintuple there is only one $D$, giving
$\mu_3\le4$ by removing its horizontal strip. For three triples
and a fourth trace the same bound uses its one potential column.

For three triples and two $D$'s the initial shape is
$(3,2,2,2,0)$ or $(3,3,1,1,1)$ by
[exterior duality](../spin-three.md#spatial-types). Append one
potential box for each current, then two horizontal strips.
For $\mu_3\ge5$ both boxes must go in the first row. Interlacing
now gives
$$
           \mu_3=5,\qquad \mu_4\le3,\qquad\mu_5\le2 .
$$
The [additional vector test](seven-three.md) excludes precisely
these complementary weights. Take the full six-vector transport
primitive of each three-path term. Its gauge variation is zero
on the first-jet representatives, so the simultaneous wall change
introduces no earlier two-spinor coefficient. Keep the change of
$C'(6)$ coming from its spinor bracket, including all accompanying
metric terms. The remaining single-path list is
$$
 \begin{aligned}
 b=1,\ c=0&:\quad(s,r)=(5,0),(3,1),(1,2),\\
 b=0,\ c=1&:\quad(s,r)=(4,0),(2,1),(0,2).
 \end{aligned}
$$

## Lifting the gauge class at twelve skew letters

At six the actual $C'(6)$ is gauge closed. Its class has
$d_X[C'(6)]=-[\delta Z'_7]$ by the seven-vector equation.
The prescribed right hand side is closed already on the free
marks, by the [same variation](four-vectors.md#the-source-is-closed-before-colour-evaluation):
$\delta$ anticommutes with vector transport and
$\delta^2 C_4=6\partial^2[Q,Q,F,F]_4=0$.
Use the evaluation map from the indicated free coefficients to
the actual gauge class at twelve skew letters. We prove
surjectivity on the degree-six passive list and injectivity on the
degree-seven list.

First pass to the [shifted bundle](bundle.md) in the physical
sign. On the six-vector list, $\mu_1,\mu_2\ge5$, and on the
seven-vector list $\mu_1\ge5$. Thus the
[comparison cone](seven.md#gauge-support) vanishes at gauge
degree twelve on the first list and eleven on the second.
These are exactly the directions of comparison needed here.
The shifted group has a subspace $H^1(\mathcal H^{12})$
and quotient $H^0(\mathcal H^{13})$.

In the first subspace fix the positive-derivative current
arguments and call the remaining skew count $q'$, including all
constant currents. If there are no such positive arguments then
$|\mu|=12$ and $\mu_3\le4$, excluding both lists.
At $q'=10$ there is one positive two-form, hence one potential
box and one horizontal strip. Before the box the shape has width
at most five and third row at most three. Thus
$\mu_3\le6,\mu_4\le4$. On the second list, to reach $\mu_3\ge5$
the second row before the strip must be at least five. The first
row **before the box** must then be at least five as well.
Consequently all needed types are covered by the
[full and diagonal lattice tests](lattice.md#dual-sections-and-the-exact-rank-test),
including $q'=10$. For $q'\le8$ those tests cover every type.

We can therefore separate the existing current slots as in the
[first-jet selection](source-colours.md#keeping-all-currents).
Count now the open letters $q$, with all constant currents also
outside. On the first list only $q\le8$ remains. At $q=8$ the
possible sharp case requires two metric currents. A single
fourth trace gives $\mu_3\le5,\mu_4\le3$ and is excluded.
For the two-form case, add two potential boxes before their strips.
The first row then has length at most six, so $\mu_3\le6$.
To have $\mu_4\ge5$ requires the initial open shape $(4,4)$.
All four words are then doubletons and the
[physical sign calculation](lattice-sign.md) gives zero.
At $q\le6$ that calculation leaves only the first two marks
and the relative-order-zero pair of triples. They are
independent also on the second list by the same calculation
and the full lattice ranks. A mixed triple and quintuple at
relative order zero has shape $(2,2,2,1,1)$ before the old
currents. It has no type on either list.

For $H^0(\mathcal H^{13})$ use first the
[non-torsion section bound](free-sections.md#global-rank-calculation).
At least nine open letters are required. Without currents
$|\mu|=13$ is too small. With one current the open count is
at most eleven and its potential adds one vertical strip of
height one or three. Before the horizontal strip the second
and third rows are at most six and four respectively.
With two currents both are two-forms and there are nine open
letters. The [section list at nine letters](free-sections.log)
has width at most three. After the two potential boxes the
first two rows are at most five and four respectively.
Thus there is no such contribution on the six-vector list.

For [torsion at a root](root-torsion.md), take $k_3,k_5$ frozen
triples and quintuples. There is one horizontal momentum strip and
$$
        1+3k_3+5k_5+2s+4r=13,\qquad
                  k_3+k_5\ge2\ \text{even}.
$$
Four triples leave no current and give $\mu_3\le4$.
Two quintuples leave just one two-form and give $\mu_3\le3$.
What remains is two triples or one triple with one quintuple.
The [paired residue](paired-roots.md) identifies these spaces
with all positive relative orders of the last two marks. This
calculation applies directly at the present counts. It uses
the same active-axis derivative on a pair momentum and the
quarter-turn sign. In particular it is injective on the
positive-order products at the seven-vector test, regardless
of any other section there.

The comparisons are triangular for decreasing relative order,
then by the constant-current filtration, at fixed Lie weight.
In fact a derivative transferred to an old current lowers the
open order and a derivative transferred to a vector raises
the Lie weight. This gives the two assertions for the full
map. The [strip enumeration](six-free.py) checks the support
bounds independently of the colour ranks.

Apply the [transport mapping cone](four-vectors.md#lifting-the-inhomogeneous-equation)
at degree six. Its cokernel contribution on the first list and
kernel contribution on the second are zero. The Lie-weight
filtration is finite, so the actual class and free source can
be lifted simultaneously. Subtract the transport of an actual
gauge-closed primitive at five vectors and a gauge boundary
at six. This gives $C'(6)$ in the stated form with its free
differential exactly $-\delta Z'_7$.

## Removing the coefficient at seven

Now $C'(7)$ is gauge closed as a cochain and its transport class
is closed by the equation at eight, since $Z'_8=0$.
At eleven skew letters the physical shifted comparison again
surjects on the seven-vector list. Its first group
$H^1(\mathcal H^{11})$ requires at least three odd words by the
[quaternionic flips](lattice-three.md#the-second-rotation).
With no current the size alone gives $\mu_3\le3$.
Otherwise there is just one two-form and three triples.
Their width is at most three, so $\mu_3\le4$.

The other group $H^0(\mathcal H^{12})$ has no physical torsion
at even count. In its non-torsion part, without currents the
size gives $\mu_3\le4$. Otherwise it has ten open letters and
one two-form. The first two rows before adding the potential
box have sum at most eight by the
[section list](free-sections.md#global-rank-calculation).
Thus the second row before the strip is at most four, again
giving $\mu_3\le4$. This proves vanishing already on the
shifted group. Subtracting the lift of a transport primitive
at six and a gauge primitive at seven removes the whole
coefficient $C'(7)$ without changing $C'(6)$.

## Paired lift on the new representatives

Use the [three pairings](four-vectors.md#the-paired-contact)
at six. For the terms starting at eight apply
[the principal-part construction](source-poles.md) with
$A=\delta\sum_{h\ge9}Z'_h$. The argument is unchanged except
for its lower endpoint. In the cone it gives a derived primitive
starting at seven. Its first term is gauge closed with transport
class closed by the equation at eight. The just-proved vanishing
on the shifted group at eleven skew letters allows the derived
primitive to start at eight. All simultaneous changes are taken
with their induced order-ten and order-eleven insertions.

At the [local high-grade step](source-grade.md#the-primitive-at-five)
the possible correction now starts at seven, in the evaluation
kernel. The first local transport primitive has eleven skew
letters and is undifferentiated on spinors. In grade at least
seven it can have only the five active singletons and two
perpendicular triples. Its paired residue has $p=7$ nonempty
paths, $j=0$ and no old cycles or even words. By the
[residue count](all-source.md#compatibility-at-four-and-five-vectors)
the first contraction satisfies $2a+m\le p+5=12$. Its further
pure contact vanishes by pair exchange. In particular it is
invisible to the projection to nine or more metric factors by
the cycle bound. This constructs the simultaneous identities
with no five-vector kernel term.

Run
~~~sh
python3 -IB six-free.py | cmp - six-free.log
~~~
