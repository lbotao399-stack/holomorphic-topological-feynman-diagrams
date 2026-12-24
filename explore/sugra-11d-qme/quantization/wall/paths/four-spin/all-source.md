# Four spinors at determinant nine in every vector degree

Keep the [closed pair](../../eleven.md#a-closed-pair-in-all-grades-at-nine)
and the [lower removals](../lower-nine/). Write $C$ for the actual
four-spinor coefficient, $G$ for its four-to-two hexagon, $d_S$ for
the abelian-spinor differential and $\beta$ for bracket substitution.
There are simultaneous representatives and a formal choice of $G(C)$
such that the [source identities](source.md) hold **at every vector
count**. In the quotient by $m-l\ge7$, with $2m$ the Clifford degree
and $l$ the relative spinor order, they are
$$
 \begin{aligned}
 V&=T^{[0]}(P,Z), & S&=T^{[2]}(P,Z)+G(C),\\
 \operatorname{ev}S&=(T H_9)^{[2]},&
 d_S S&=-\beta V,\qquad T^{[0]}(0,G(C))=0 .
 \end{aligned}
$$
The last identity holds on formal pure traces. This result does not
increase the vector cutoff of the independent bulk consistency equations.

## The input after metric completion

Use the superscript $(j)$ for replacing $j$ metric slots in the
[five-vector calculation](five-vectors.md), and put
$$
 Z'=Z-P^{(1)},\qquad C'=C-P^{(2)}-(Z')^{(1)},\qquad
 \delta=\beta-\beta_D .
$$
Here $\beta_D$ varies the metric currents alone. On $Z'$ the operation
$\delta$ varies the explicit first jets and the fourth traces.
The point representatives give
$$
 d_g^{\rm spin}Z'=0,\qquad d_XZ'=-\beta_4P,\qquad
 d_SC'=-\delta Z'.
$$
Indeed $d_SP^{(2)}=-\beta_D P^{(1)}$, and applying the derivative to
$(Z')^{(1)}$ gives $-\beta_DZ'-(\beta_4P)^{(1)}$. The last term is
$-\beta_4P^{(1)}$ by variation on disjoint slots. These identities
hold with every derivative on its original slot.

At four vectors take the [free solution](four-vectors.md) and at
five take the [metric solution](five-vectors.md). Thus $C'(4)$ solves
the full source from $Z'_5$, and $C'(5)=0$. At higher vector counts $h$,
the [point reduction](../lower-nine/#reduction-to-point-transport)
gives, for each monomial of $Z'_h$,
$$
       3b+5c+2s+4r=20-h,\qquad b+c\ \text{odd},\qquad c\le1 .
$$
Here $b,c$ count odd triples and quintuples and $s,r$ count metric
and fourth-trace currents. The spinor pair is undifferentiated.
For $h\ge6$ there are no even $h$, and $b+c\le3$.

Remove the component $(h,b,c,s,r)=(7,3,0,0,1)$. It is separately
transport closed since the only source of $Z'$ is a single triple.
The three exterior columns and the potential column of the fourth
trace have width at most four. Its momentum adds one horizontal strip.
Hence the spatial type $\mu$ has $\mu_2\le4$. The complementary
weight $(9-\mu_5,\ldots,9-\mu_1)$ has first entry at most nine
and third entry at least five. The
[seven-vector theorem](../spin-ten/upper/README.md#seven-vectors)
excludes the relative class. Positive linear degrees leave at most
four nonlinear arguments.
For four nonlinear arguments the [degree-four list](source-types.md#which-types-are-needed)
requires $\mu_2\ge8$. For two arguments the
[degree-two list](passive.md) requires $\mu_2>4$.
The scalar requires $\mu=(9^5)$. These cover all partitions of seven
using the positive linear generators of degrees three, five and seven.
Filtering by the Taylor weight of the vectors therefore supplies a
point primitive at six vectors. Its gauge differential is zero.
Use the [full changes](../../eleven.md#a-closed-pair-in-all-grades-at-nine)
at nine, ten and eleven, including its four-spinor substitution at six.

Consequently whenever $\delta$ varies a fourth trace in the remaining
$Z'_h$ with $h\ge7$, the other pair has only one odd word. This is
the only removal used for the comparison of the contractions below.

## Matching the two equations

Separate $C'(4)$ from $C'$ and call the remainder $C_{\ge6}$.
Set $A=\delta\sum_{h\ge7}Z'_h$ with the sum taken over the remaining
vector counts. Then
$$
                         d_S C_{\ge6}=-A .
$$
Use the [lift of the inhomogeneous equation](source-poles.md) followed by
the [local calculation](source-grade.md). They give an actual change by
a four-spinor boundary starting at six vectors in its differential,
and a formal paired coefficient $U$ evaluating to the changed
$C_{\ge6}$. With $G_{\rm pair}$ the fixed-pair contraction using the
full Dirac trace, the result is
$$
                 d_S G_{\rm pair}(U)=G(A),\qquad
                 T^{[0]}(0,G_{\rm pair}(U))=0 .
$$
On the right use the original bracket pairings, including crossings.
A possible formal kernel contribution at five vectors is treated below.

For $C'(4)$ use the [original marked lifts](four-vectors.md#the-paired-contact).
Its gauge derivative vanishes and its vector derivative gives precisely
$-\delta Z'_5$ before the contractions. Thus the oriented identity
recovers the $G(\delta Z'_5)$ term even when the contact itself inserts
additional vectors.

In the two metric coefficients use the original spin metric on each
replaced slot and keep every internal Hessian placement. In a parallel
trace on the spin metric there cannot be a chiral volume term.
If the marked matrix on the other pair has six ends, a trace with five
further actions can reach sixteen ends. Its volume contribution on the
untouched spin metric has Clifford degree sixteen. Its relative order is
at most one, since the two spinor momenta $r_1,r_2$ of that slot enter as
$r_1\wedge r_2=(r_1+r_2)\wedge r_2$ times a polynomial in their sum.
It is therefore discarded. Crossings are open Clifford products.
The same metric differential calculation before tracing, and the
[oriented identity](jacobi.md#an-arbitrary-four-spinor-input), give
$G(\beta_D Z+\beta_4P^{(1)})$. Pair exchange cancels the second
contact separately for each of these lifts. Summing gives
$$
                 d_SG(C)=G(\beta Z),\qquad T^{[0]}(0,G(C))=0 .
$$
Now apply the [formal spinor Jacobi identity](jacobi.md).
The choice of the formal four-spinor representative does not enter
the pure source $V$.

## Compatibility at four and five vectors

The actual terms through five are unchanged. The formal
$G(C)(4)$ is unchanged as well. At five the only possible additional
term in the lift is the [local primitive](source-grade.md#the-primitive-at-five)
in the evaluation kernel. It comes from a paired four-spinor tensor
with undifferentiated spinors. Write $p$ for its number of nonempty
paths, $j$ for its order at the paired root and $w=p-j$.
The two pairs in the residue have a total of $2(17-w)$ ends.
At most eight paths are possible. Both degrees must be $2$ modulo
four and at most ten to contribute in the quotient. Thus $w=7$,
both degrees are ten and the inserted hexagon has five skew actions.
It supplies no additional vector, and the new two-spinor term has
$m=5,l=0$. Its gauge differential is zero and its pure contact
vanishes by pair exchange, including all transported hexagons.

Let $a$ count all closed cycles in this new term, $n$ the old
current count and $y$ the number of even paths before the residue.
Among the $p+5$ nonempty blocks, each resulting open path costs at
least one and each new cycle costs at least two, except for the
possible closure of one even path. A single odd path has zero trace.
The empty mixed factors only join endpoints. Hence
$$
                   2a+5\le 2n+p+5+y\le14 .
$$
The last inequality is the [finite list](all-source.log).
Thus $2a+m\le13$. In particular the extra term belongs to $M_5$ of
the [ordered calculation](next-projection.md#independent-operators-for-the-ordered-equation),
and all its identities through the eleven-current projection persist.

For the projection onto ten metric cycles even a further contact
requires $2a+m\ge15$. For nine it requires $2a+m\ge13$.
At equality the only possible inputs of this extra term have two
perpendicular triples and one of the following sets of other factors:
$$
 \begin{array}{c|rrrr}
 p&\text{active singletons}&\text{doubletons}&D&j\\\hline
 7&3&2&0&0\\
 7&5&0&1&0\\
 8&5&1&0&1
 \end{array}
$$
Their direct two-contact sum vanishes as above. This bound on the
extra term does not establish the projection of a primitive for the
entire tenth pair.

Run
~~~sh
python3 -IB all-source.py | cmp - all-source.log
~~~
