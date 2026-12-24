# A representative at eight vectors for the four-spinor coefficient

At determinant nine use the [metric completions](all-source.md#the-input-after-metric-completion)
and the [free terms through seven vectors](six-free.md). Write
$Q=[\Psi,\Psi]/2$, $F=\partial A$ and
$\delta=\beta-\beta_D$ for the bracket variation away from the
metric currents. Use the [marked tensors](five-source.md)
$B_j=[Q,F,\ldots,F]_{j+1}$ and $E_j=[Q,Q,F,\ldots,F]_{j+2}$,
with $j$ exterior first jets in each word.

One can keep these earlier terms, take $Z'_9$ without the product
of two triples and a quintuple, and take $C'(8)$ in the following
span. Here $s,r$ count old closed currents $D,C_4$ respectively.
$$
 \begin{array}{c|l}
 \text{term}&(s,r)\\\hline
 E_2 &(4,0),(2,1),(0,2)\\
 E_4 &(3,0),(1,1)\\
 B_3 B_3 &(2,0),(0,1)\\
 B_3 B_5 &(1,0)\\
 \delta(\text{three exterior triples on the spinor pair}) &(1,0)
 \end{array}
$$
Allow the old current jets and all derivatives on the two **whole**
bilinears in the product rows. In the last row keep the original
Clifford exterior product on the old two spinors. Varying one
explicit letter leaves two intact triples, two individual skew
first jets in the cut triple, and $\partial Q$. Thus only four
independent matrix labels are needed there besides the new bracket.
The assertion concerns the **actual** coefficient. In particular the
gauge variation of the last row need only vanish by the actual
spinor Jacobi identity.

## A marked vector test

For the Lie algebra $\mathfrak n$ of divergence-free vector jets of
orders at least two let $\lambda$ be the signed highest weight and
$|\lambda|$ the excess. Use the [Euler insertion](../spin-ten/upper/#marking-a-vector)
on a class of positive excess in degree $j$. It injects into the
coadjoint group. An unmarked weight $\nu$ of degree $j-1$ then
satisfies $\nu_i\ge\lambda_{i+1}$ for $1\le i\le4$ and
$\nu_1\le\lambda_1+1$.

In degree six with $\lambda_1\le12$ and $\lambda_3\ge4$ an
unmarked fifth type has $\nu_1\le13$, $\nu_2\ge4$. The
[fifth list and its extension](../twelve/transport.md#one-further-row-of-the-marked-vector-calculation)
exclude all excesses above five on that type. Let $K_j^*$ be
the degree-$j$ quadratic row and $L_m$ the divergence-free vector
fields of homogeneous order $m$. For $|\lambda|>6$ it suffices
to test
$$
    K_4^*\otimes L_{m+1}^*\longrightarrow
    K_5^*\otimes L_m^*\longrightarrow K_6^*\otimes L_{m-1}^*,
                    \qquad m=|\lambda|-4 .
$$
The [ranks](eight-four.log) on 504 weights are
$45+3515=3560$, with equality separately on each weight and zero
composition. The [replay](eight-four.py) reconstructs multiplication
over the rationals, checks its reduction and gives both rank bounds
modulo $1009$ by the [marked calculation](../twelve/transport.py).
Thus the only strict sixth types in this range are the quadratic
ones
$$
                       (4,4,4,0,-6),\qquad(4,4,4,-3,-3).
$$
For degree eight at weight $(9,9,9,4,4)$ mark twice. The resulting
sixth weight has first row between nine and eleven and third row
at least four. Neither type can occur. Positive linear degree leaves
at most five strict arguments and the lower lists exclude the same
weight. This proves absolute vanishing on this type.

## The quotient at ten skew arguments

First remove the two-triple and one-quintuple term of $Z'_9$.
It is separately transport closed with no old currents. Its three
exterior columns have width at most three. For coefficient type
$\mu$ the vector weight is $\lambda=(9-\mu_5,\ldots,9-\mu_1)$.
Use the [degree-nine vanishing](../spin-ten/upper/#seven-vectors)
since $\lambda_5\ge6$. The primitive on the point representative
is gauge closed already at eight. Keep its induced bracket change
on $C'(8)$.

At ten skew arguments take actual gauge cohomology on four
spinors. In that coefficient module let $M$ be the image of
the five displayed rows. Take free spatial tensors on the
undifferentiated exterior words and the indicated current or product
jets, with their symmetries. All terms are gauge closed. In the
last row use the anticommutator of the abelian-spinor differential
with the bracket variation on the old exterior product, followed
by the exceptional Jacobi identity. Old currents are spectators.
All five families are preserved by point transport. On the last
one $\partial Q$ is transported as a covector.

Since $C'(7)=0$ and $Z'_8=0$, the equations read
$$
 d_g^{\rm spin} C'(8)=0,\qquad d_X[C'(8)]=-[\delta Z'_9].
$$
The right side is in $M$. For the single paths this follows from
the [two explicit variations](five-source.md#the-two-explicit-variations)
and variation of each fourth trace. The only other path choice
left is three triples with one two-form, exactly the last row.
Hence $[C'(8)]$ projects to a transport cocycle in the quotient
by $M$.

We show that this quotient has zero eighth transport cohomology.
Filter by [Lie weight](source-types.md#which-types-are-needed)
so the coefficient action reduces to its linear action. For the
coefficient types $\mu$ one needs
$$
           \mu_2\ge5,\qquad\mu\ne(5,5,0,0,0).
$$
Indeed $\mu_2\le4$ is excluded by the
[degree-eight test](../spin-ten/upper/#seven-vectors), and the
exception in this display by the new calculation.
The [cone bound](seven.md#gauge-support) at ten skew arguments
gives surjectivity from the shifted bundle. Consider its
[two sheaf degrees](descent.md#the-section-of-the-gauge-cohomology-sheaf).

* In $H^1(\mathcal H^{10})$ use first-jet words of length at
  least two and all current jets. With no positive current jets
  the only possible shape of second row at least five is the
  excluded $(5,5)$. Otherwise the raw count after removing the
  positive currents is at most eight. The [lattice ranks](lattice.md#dual-sections-and-the-exact-rank-test)
  allow the [separation of old currents](source-colours.md#keeping-all-currents)
  at these counts. At open count eight there is only one old
  two-form. Its potential box and one horizontal strip require
  width at least four before the box to reach $\mu_2\ge5$.
  This needs four doubletons, absent by the
  [physical sign](lattice-sign.md#open-degree-at-most-six).
  At lower open counts the same calculation gives only $E_2,E_4$
  and the relative-order-zero pair of triples.
* In $H^0(\mathcal H^{11})$ a non-torsion section needs at least
  nine open letters by the [section calculation](free-sections.md#global-rank-calculation).
  Odd open count requires three odd words by the
  [second rotation](lattice-three.md#the-second-rotation).
  Without a current there are thus at most four words, of width
  at most four in all. With a current one has three triples and
  a two-form. The potential box and strip still give $\mu_2\le4$.
  For [torsion](root-torsion.md), with $k_3,k_5$ frozen triples and
  quintuples,
  $1+3k_3+5k_5+2s+4r=11$ and $k_3+k_5$ is positive even.
  Two quintuples with the single momentum strip have $\mu_2\le2$.
  All others are the positive relative orders of $B_3 B_3$ and
  $B_3 B_5$ by the [paired residue](paired-roots.md#the-physical-projection).

The comparisons are triangular in relative order and old-current
count at fixed Lie weight. This proves surjectivity of $M$ on
every needed type. No injectivity on the outgoing list is used.
In particular this argument does not identify the ninth source
equation with an equality on free tensors.

Take a seven-vector primitive in the quotient, lift by a gauge
cocycle and subtract its full differential. Remove the residual
gauge boundary at eight. This gives the asserted representative,
with all lower rows unchanged. Each actual change at determinant
nine is accompanied by its changes at ten, eleven and twelve,
using the [full wall derivative](../../eleven.md#a-closed-pair-in-all-grades-at-nine)
through its third coefficient. No quadratic change of these
coefficients enters before determinant eighteen.

Run with Python 3.11 or newer and python-flint.
~~~sh
python3 -IB eight-four.py | cmp - eight-four.log
~~~

## A local choice through eight

If only the spinor source through eight is needed, one may
also **delete the last row** of the table. Let $U$ be its
two-spinor antecedent with eight vectors, three triples, one
$D$ and the same coefficient jets. It is closed under the
abelian-spinor gauge differential on the first-jet representatives.
Extend $U$ by its spin metric replacement $U^{(1)}$.
The zeroth wall differential then satisfies
$$
   (\delta_{\rm wall}(U+U^{(1)}))^{[2]}=d_XU,\qquad
   (\delta_{\rm wall}(U+U^{(1)}))^{[4]}
         =\delta U+(d_X U)^{(1)} .
$$
Indeed $d_g^{\rm spin}U^{(1)}=-\beta_D U$ and the metric
replacement commutes with transport. Subtract this full
boundary, including its six-spinor component. It changes $Z'_9$
by $-d_XU$, removes the last row from $C'(8)$ and changes no
earlier row. Include its three higher contact changes. In
particular there is no implied vanishing of $Z'_9$ on three
triples and one current.

With this choice all remaining eight-vector marks are gauge
closed already on the free tensors. Since $C'(7)=Z'_8=0$,
the spinor equation $d_SC=-\beta Z$ holds through eight
**before** tracing, with the metric replacements included.
By the [oriented identity](jacobi.md#an-arbitrary-four-spinor-input)
one can take $G(C)$ through eight using the three ordinary
pairings, with scalar spin trace on closed paths. Each
paired matrix at the mark is either a spin metric or one
skew action. A closed path then has at most six actions,
so this evaluates correctly. In particular
$$
              d_S G(C)=G(\beta Z),\qquad B G(C)=0
                       \qquad(h\le8),
$$
where $B$ is the full two-to-zero spinor hexagon. In the
second identity exchange the two independent hexagons with
all flag derivatives retained.

Thus the [tenth two-spinor comparison](../spin-ten/upper/)
gives a lift of the actual tenth two-spinor coefficient
through seven using **no paired kernel term at seven**.
Indeed its gauge and transport error is closed in the
evaluation kernel through eight by the preceding two
identities and the [first contact](jacobi.md).
The comparison works successively through seven because
it uses the outgoing equation at eight for that last step.
This local lift need not agree with the one used in the
[nine-current calculation](nine-high.md) and does not give
an equation at nine.
