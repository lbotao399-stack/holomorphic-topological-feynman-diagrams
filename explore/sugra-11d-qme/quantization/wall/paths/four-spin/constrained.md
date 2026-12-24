# The four-spinor comparison with the source through seven vectors

At determinant ten write $\mathbb D$ for the differential on
[shifted sections](source-poles.md#principal-parts) and $d_S$ for
abelian-spinor gauge and vector transport. Count the skew and
vector arguments, leaving the four spinors out of the degree.
Use spatial degree $50+h$ at $h$ vectors. Take **finite** poles
for the principal parts $B$, and a rational section $Y$ regular
at infinity. In addition require at infinity the
[local restriction](ten-grade.md#two-orders-at-infinity)
$$
               g_1\le6\qquad\text{or}\qquad g_2\le6
$$
on each term of $Y$, with the pure second rotations imposed.
Call the resulting subcomplex the constrained sections. The
restriction does not impose a cutoff on a coefficient at a
finite pole. Evaluation is into the four ordered Dirac
arguments. On the physical tensors use the extension by
simultaneous reflection and zero mixed chiralities.

Suppose an actual $C$ of degree twenty and constrained
$\mathcal A$ of degree twenty-one satisfy
$$
                 d_SC=-\operatorname{ev}\mathcal A,\qquad
                 \mathbb D\mathcal A=0
                           \qquad (h\le7).                       \tag{1}
$$
There exist constrained sections $\mathcal U$ of degree twenty
such that
$$
          \operatorname{ev}\mathcal U=C,\qquad
          \mathbb D\mathcal U=-\mathcal A+D_7
                           \qquad (h\le7),                       \tag{2}
$$
where $D_7$ is supported at seven, has zero evaluation and is
gauge closed in the constrained complex. Moreover the entire
space of these errors meets the hypotheses of the
[seventh-vector triple](triple.md), using its paired contact.
In particular no eighth source equation is needed for this
reduction. The separate outgoing equation on the corrected
metric projection remains necessary.

## Through six

First forget the constraint. Apply the [cone proof](ten-cone.md#lifting-the-comparison)
through six with the equation at seven. The relative quotient
requires equations only through strict excess four. Above that
quotient each step through six uses just its next vector equation.
This first supplies equalities (2) through six with no error
there and $C-d_SV$ in place of $C$ for an actual $V$ of
degree nineteen. Add $\mathbb D$ of any cochain lift of $V$,
obtaining the stated evaluation. It is enough to impose the
pure second rotations, since this procedure restores the
given physical $C$ itself.
Move any pole of the preimage at infinity by a full boundary.
Since the source is already regular there, the result through
six has regular rational component $Y_U$ because the source
has no principal part at infinity. At seven set $Y_U=0$
temporarily and impose the evaluation equation in (2).
The lifts at each step exist on cochains. Indeed take a formal Clifford
lift of the four ordered Dirac arguments by the orthogonal
invariant theorem, using a fixed finite pairing and replacing
every empty bridge power by its principal part. Average over
the pure second rotations. The same argument gives surjectivity
at a point with unrestricted spinor momenta.

Let $K^u$ be the evaluation kernel before the high local
restriction and $K^c$ the one after it. Both now have finite
poles and regular rational component at infinity. Let $Q$ be
the regular local quotient by the indicated low grades with
degree shifted so $Q^k$ has $k+1$ ordinary arguments and
differential $-d_S$. There is a short exact sequence
$$
             0\longrightarrow K^c\longrightarrow K^u
                    \xrightarrow{\,Y\,} Q\longrightarrow0.        \tag{3}
$$
Indeed the quotient uses only a finite Taylor polynomial in the
local parameter in any fixed jet degree. It extends to a rational
section regular at infinity with zero principal-part component
$B$, so has zero evaluation.

Write $D_7^u=\mathbb D\mathcal U+\mathcal A$ at seven. It is a
gauge cocycle in $K^u$ by (1). Its image in $Q$ is the seventh
component of a full boundary in $Q$, zero through six. Thus its
gauge class is transport closed. For this assertion take the
square of the differential in $Q$, extending the preimage by
zero. No corresponding square involving the source at eight
is required. The point image
$$
             I=\operatorname{im}\big(H^{14}(K^u)\longrightarrow
                                                H^{14}(Q)\big)
$$
uses gauge cohomology only. Its seventh integrated transport
group is zero by the calculation below. This is the step that
prevents losing another vector degree in the local descent.

Lift a primitive in $I$ to a gauge cocycle of $K^u$ at six
and subtract it from $\mathcal U$. Its degree is thirteen on
the gauge side. This preserves (2) through six and makes
the image of $D_7^u$ gauge exact in $Q$. Lift that gauge
primitive by (3) at seven and subtract it as well. Now $d_SY_U$
vanishes in the local high quotient through seven. Use the
[local descent](ten-grade.md#local-primitive-and-the-paired-residue)
through six and extend the local primitive to a rational
section $W$ regular at infinity. The change by
$\mathbb D(0,W)$ puts $Y_U$ in the low grades through six and
preserves the evaluation. Finally replace $Y_U$ at seven by
zero, leaving $B_U$ there unchanged. All components of
$\mathcal U$ are constrained through seven. Equation (1)
gives gauge closure and zero evaluation of the residual $D_7$
in (2).

## The point modules

Use [spinor half-densities](../twelve/joint.md#the-last-spinor-error)
for the auxiliary transport with arbitrary positive vector
fields. These commute with evaluation, principal parts and the
gauge differential. They preserve each local low grade.
The divergence term on a spinor can only lower its derivative
order. On a pair, the sum of the two flag actions differentiating
only the sum momentum never creates a difference momentum.
Thus (3) and the maps on gauge cohomology respect translations
and the auxiliary projective operators. The two operators
are adjoints with the scalar and spinor norms of the joint
calculation, taking the colour and line factors as spectators.
The same proof applies on $Q$, with no restriction on the total
spinor momentum.

For clarity, one may first bound the finite pole set and orders
of the actual sections in this argument and then enlarge the
bounds. The bundle differentials are regular and do not increase
the pole orders. The bounds can be made invariant under the
finite second rotations. At fixed spatial degree these spaces
are finite dimensional. The Koszul estimate on the four-spinor
point coefficients in the [triple calculation](triple.md#the-two-transport-images-before-projection)
applies to each cochain and all invariant subquotients in these
degrees. In particular gauge cohomology and images commute
with integration with vector spectators, and inclusions stay
injective, including at eight vectors. Enlarging the bounds gives
the same statements for rational sections. Equivalently on the
gauge side the unrestricted sum of the four spinor momenta eliminates
total translations on each of (3), as all the conditions use
only orders transverse to this sum.

It suffices to test the linear types modulo translations of
$H^{14}(K^u)$ and $H^{13}(Q)$. The first bounds the generators
of $I$, so its seventh passive vanishing justifies the lift used
above. Both together bound the gauge classes in $H^{14}(K^c)$
by the exact sequence (3). The projective splittings justify
passing to subquotients also modulo translations.

## The unconstrained kernel

On allowing all principal parts the gauge cohomology of $K^u$
is unchanged. The quotient is the principal part at infinity
of $B$ and the polar part of $Y$, with their connecting
isomorphism, so is acyclic. Surjectivity here follows by
extending the polar part rationally and offsetting any evaluation
of $B$ at infinity by a finite principal part.
The unrestricted evaluation is onto on cochains. Thus
$H^{14}(K^u)$ is the gauge group of the [comparison cone](ten-cone.md)
at **effective degree thirteen**. This comparison is on
ordered spinors, so imposes no further permutation condition.

At this degree the [two-tail family](ten-double.md#the-full-radical-calculation)
and its successors are absent. In the
[excessive species](ten-extra.md#first-ends) there are no
currents since $2\le M\le2-q_c$ for current degree $q_c$.
The two-line calculation applies directly with contracting
spin at least six. It leaves width at most four before two
momentum strips, giving $\mu_3\le4$. The extra one-row
quotient would need $2\le M\le1-q_c-j$ and is empty.
The [upper correction](ten-edge.md)
has negative budget.

Apply the [one-axis calculation](ten-cone.md#the-one-axis-test)
to the remaining two families. Before the possible axis strip
and the currents the [enumeration](constrained.py) gives

| Two-form currents | Four-form currents | No axis | One axis | Width bound |
|---:|---:|---:|---:|---:|
| 0 | 0 | 42 | 42 | 5 |
| 1 | 0 | 4 | 4 | 3 |
| 2 | 0 | 0 | 0 | |
| 0 | 1 | 0 | 0 | |

There is no section-degree-zero term without an axis, since
$q'=14$ would require both $\beta<0$ and $\beta\ge0$.
The current degree cannot exceed five by the original
offset. Thus without a current $\mu_2\le5$ and with one
current $\mu_3\le4$ after the potential box and two strips.

Here the enumeration bounds the generators even before
any width restriction from vector arguments. In the
[balanced profiles](vector.md#the-remaining-labels) use $q'=13$,
$\beta\ge1$, $0\le j\le\beta-1$. The negative-difference
inequality in the one-axis calculation forces $d_0\ge0$.
For omitted positions $i<i'$ numbered from zero let $z(i)$
denote the paired length there, with paired list
$(z_1,z_1,z_2,z_2,z_3,z_3,0)$. The nonpure first count
$A=\lceil(18-2\beta+j-2n)/2\rceil$ is at most eight. Thus
$$
 d_0+G=A-k_2+H-5\le13,\qquad
 g_2=z(i')+6-i'\le G,\qquad
 d_0=z_1+z_2+z_3-z(i)-z(i').
$$
Here $G$ is the head count in the shuffle, $H\le10$ the
omission budget and $g_1,g_2$ the two output counts of that
shuffle, unrelated to the local grades. Hence $z_2\le13$
and also $z_1\le13$ if neither first position is omitted.
Omitting both first positions would make
$d_0=z_2+z_3-z_1$ and $g_2=z_1+5$, so again $z_1\le13$.

If just one first position is omitted, $k_2=1$ implies
$G\ge g_1$ by the profile inequalities. For $k_2=0$ and
$z_1>13$ one can reduce $z_1$ to thirteen in testing existence.
Indeed $d_0$ is unchanged, $g_1=z_1+5-i$ remains at least $G$,
and the inequalities reduce to $g_2\le G\le g_2+L$ with $L$
the number of head slots on marks. The highest spatial row
in the reduced test is at most fifteen. The [enumeration](constrained.py)
has no profile omitting even the first position. This justifies
the finite paired-length bound independently of the later
momentum strips.

## The local quotient

The second test is on $H^{13}(Q)$, hence fourteen skew
letters in the [local gauge calculation](ten-grade.md#the-gauge-calculation).
Root torsion requires at least nineteen. With $n$ open letters
the intersection of the generic and local bounds gives
$$
 \begin{array}{c|ccc}
 n&14&12&10\\\hline
 \text{types}&43&29&10\\
 \text{width at most}&7&6&4 .
 \end{array}
$$
There are no smaller open counts. With fourteen open letters
$\mu_1\le7$. With one current add its potential column to the
open type. This gives thirteen boxes both for a two-form on
twelve letters and for a four-form on ten. Hence the second
and third rows are at most six and four, respectively. The
momentum strip gives $\mu_3\le6,\ \mu_4\le4$. With two
two-forms on ten letters put the two potential boxes first.
The width is at most six. If six is reached both boxes were
used on the first row, leaving the second at most four.
Two further horizontal strips therefore give $\mu_3\le5$
or $(\mu_3=6,\ \mu_4\le4)$. All the tests in
[the triple](triple.md#hypotheses) hold.

## Contact and the extra tree

Take the finite-pole residue followed by the ordered paired
projections and the four-to-two hexagon, denoting the resulting
map by $G$. Use the [full Dirac trace](jacobi.md#an-arbitrary-four-spinor-input)
on its contracted pair. For constrained sections the term
$\operatorname{pp}Y$ has residue killed by every $G_j$ in
the quotient $m-l<7$, by the
[local end count](ten-grade.md#local-primitive-and-the-paired-residue).
This argument allows arbitrary positive vector actions with
half-densities since they use no Clifford ends. Hence
$$
         d_S G+G\mathbb D=0,\qquad BG=0
$$
where $B$ in this equation is the two-to-zero hexagon.
On the constrained evaluation kernel each $G_j$ maps into
the two-spinor kernel by ordered Dirac evaluation. These
identities apply also on gauge primitives. In particular (2)
gives
$$
                d_S G(\mathcal U)=G(\mathcal A)-G_0D_7
                                     \qquad(h\le7).              \tag{4}
$$

The [extra eighth-row tree](high-ten.md#the-remaining-tree-on-the-paired-residue)
has the same admissible form. The change giving $\Delta_8$
is a finite principal part $B_\Delta$ with zero evaluation,
on first jets with undifferentiated spinors. Its gauge
differential vanishes by equivariance and positive splitting.
The vector-lowering tree $A$ contracts one vector with the
two metric currents and commutes with evaluation. Its
anticommutator with the gauge differential is zero, since the
two currents are gauge closed. Thus $(AB_\Delta,0)$ at seven
is a gauge cocycle in $K^c$ with fourteen skew letters. The
extra $G_0(A\Delta_8)$ in the source can be included by adding
this cocycle to the subtracted $D_7$ in (4) when that source
is written with its extra positive term.

The comparison assumes (1) and uses the contracted source
$G(\mathcal A)$. Constructing that source, including the
six-spinor contribution, is a separate step.

~~~sh
python3 -IB constrained.py | cmp - constrained.log
~~~
