# The ordered primitive and the last symbol

Use the notation and [independent coefficient differential](ten-source.md#a-differential-on-independent-coefficients) of the source calculation. Write $J$ for the mixed primitive there. The auxiliary source of degree twenty-five is
$$
                    I(K_5)+I(K_6)+I(K_7)+S_Z .
$$
It is closed in the ordered quotient through eight vectors. Its projected contact vanishes there. We first work entirely in that independent complex.

## The two comparisons

Divide out $L<15$ and intact cyclic degree-four factors throughout. Above fifteen use the [singleton-free comparison](../spin-reduction.md#removing-the-spinor-derivatives) before imposing $f\ge7$ as a quotient. The first-jet differential placing both Clifford ends on a new path replaces a spinor momentum by a singleton. Its reverse replaces a singleton by a momentum. Their anticommutator, with the inverse coefficient on the reverse arrow, is the total number of singletons and momenta. Both arrows preserve $L$. All surviving classes have no singletons and no spinor derivatives, with actual representatives given by exterior triples, quintuples and current jets. The scalar is included on ordered pairs.

At exactly fifteen compare instead with the [full exterior symbol](../spin-seven.md#the-symbol-at-l9), retaining both the singleton and the momentum. At each fixed momentum order take positive gauge cohomology first. The differential on that page is gauge splitting on skew arguments, with the same paths and currents, since the first-jet operations on the spinor strictly lower its momentum order. This proves the comparison at fifteen even with $f\ge7$ retained alone or divided out. In particular the quotient by the full symbol is acyclic on this level. The two comparisons hold with a vector cutoff by filtering by vector count, and with the auxiliary differential by first filtering by the assigned labels.

For ordered degree twenty-five, to divide out $f\ge7$ above fifteen it suffices to have zero cohomology of the high part in degree twenty-six, by the exact sequence of the quotient. In that degree $q=24-h\le19$ since every label has assigned count at least five. On the gauge page use $m=x+b+c$, where $x,b,c$ count singletons, triples and quintuples. Since $x\le5$ and $l\le m-7$, one has $b+c\ge2$ and
$$
                    L\le q+x-b-3c-7\le q-4\le15 .
$$
The same bound excludes high singleton-free representatives. Equality in the ordered high part requires $(h,x,b,c,s,l)=(5,5,2,0,4,0)$. This lies in the level already compared without a restriction on $f$. Thus the ordered quotient by the [two subspaces](ten-source.md#the-coefficient-quotient) has zero cohomology in degree twenty-five, with the actual $f$ cutoff.

Take a primitive $J_*$ in degree twenty-four. Lift to ordered cochains, then project to negative formal transpose. In the resulting equation
$$
       I(K_5)+I(K_6)+I(K_7)+S_Z=d_S J_*+Q_*                         \tag{1}
$$
the left side also denotes its negative-transpose projection. The discrepancy $Q_*$ lies in the divided-out terms. At $L>15$ there is no singleton-free contribution after transpose by the [degree count](ten-spin.log). Lower $L$ arising from a transpose of an order-positive symbol at fifteen is harmless.

## The outgoing component

At $L=15$ a visible term needs $l=0$, five new gauge actions and one partner for each path. No triple or quintuple can then contribute to $\pi_{10}$, by the symmetric-trace test. The only remaining terms have
$$
          2s+x=15,\qquad (x,s)=(5,5),(3,6),(1,7).
$$
They occur at $h=8$ in (1) and at $h=7$ in the degree-twenty-four calculation below. In descending order of $x$, replace a singleton by one momentum in all positions, dividing by $x$ and the insertion coefficient. This is the reverse Koszul operation above at zero momentum order. Its primitive has $m=x-1,l=1$, so $f=x-2<7$ with the correct transpose parity. The other surviving gauge term can close a singleton, giving $(x-2,s+1)$. A transport or an extra coefficient differential preserves the positive order or lowers $L$. The leading singleton term is therefore removed by a full boundary, with no increase of $x$ among potentially visible terms. This proves the reduction for all three positions. The [replay](ten-spin.py) also checks the anticommutator on all 1682 monomials of total degree one through five.

Add these primitives to $J_*$ with the signs in (1). They have eight assigned plus explicit vectors and leave all earlier equations fixed. We now have $\pi_{10}B Q_*=0$ **through eight**, including the outgoing component. By the [first derivative identity](../spin-contact.md) and the zero projected contact of the independent source,
$$
                             d\,\pi_{10} B J_*=0
                                     \qquad(h\le8).
$$
The additional differential in (1) commutes with the contact with the graded signs. In fact it acts only on coefficient jets and $B$ varies only the two spinor slots. The same statement holds for the independent operator carrying the old current slots.

## Ten metric currents with a free coefficient

In the formal pure complex integrate off the one independent coefficient jet. Filter first by its assigned label, leaving ordinary operator transport. The [cyclic calculation](../../current.md#relative-colour-calculation) at the point retains the ten closed currents in gauge degree twenty. At total degree twenty-seven the explicit vector degrees remaining for labels of assigned count $i$ are
$$
 \begin{array}{c|rrr}
 i&5&6&7\\\hline
 27-20-i&2&1&0\\
 28-20-i&3&2&1
 \end{array}
$$
The second line gives exactly the outgoing tests available through eight. Filter by the finite orders of the scalar slots of an operator, so that its associated tensor has just the Jacobian action. For the $K_i$ all coefficient indices are upper, dual to derivatives on arguments. Their weight cancels the operand derivatives. The last hexagon adds five derivatives, giving determinant one. For $K_Z$ the original net weight is five, including the output exterior rank and the explicit first jets. The two hexagons give determinant three. Its only lower indices form at most one exterior column.

In the [rank-four frame](../marked-scaling.md#point-assertion) let $v,u,b$ count vertical ghosts, vertical upper and vertical lower coefficient indices respectively. The base weights for these two kinds of labels are
$$
                  10(1+v+u)\ge10,\qquad 10(3+v+u-b)\ge20 .
$$
Every term in the first line of the table therefore vanishes in point cohomology. The complement has codimension three and the explicit vector degrees are at most two. The argument uses free coefficient jets before any specialization, also on the linear subquotients in the operator definitions. Lift through the finite filtrations to obtain a primitive through seven. Substitution intertwines the independent equations through that count by [the last three actual equations](ten-source.md#a-differential-on-independent-coefficients). In particular
$$
       [\pi_{10} B(J+J_*)]=0\qquad(h\le7).
$$
Here $J_*$ now uses the actual operators. This statement is on the projected contact of a primitive of the **whole** ordered source. It does not require either single mark at seven vectors to be exact.

## Returning to the tenth pair

Use the spin metric completion $J_0^{(1)}$ of the [pure calculation](ten-pure.md#the-coupled-cut). Put
$$
                   J'_2=J_2-J_0^{(1)}+J+J_* .
$$
Modulo the three exclusions and the two exterior subspaces, $d_S J'_2=0$ through seven. Indeed the variation on old metric currents cancels, $V_8^{(1)}$ has an intact fourth trace, and the surviving pure sources are precisely the two single triples at levels seventeen and fifteen. All differences in the pure projection so far are boundaries.

To reduce this degree-twenty-four input, apply the two comparisons again on the actual fields. Above fifteen the obstruction to dividing out $f\ge7$ is in degree twenty-five. Odd transpose parity forces $L\ge17$. With $q=23-h$, use the [width and weight calculation](next-projection.md#the-remaining-tenth-pair). It gives the following complete [list through seven](ten-spin.log).
$$
 \begin{array}{c|rrrrrr}
 h&m&l&x&b&c&s\\\hline
 0&7&0&4&3&0&5\\
 0&7&0&5&1&1&5\\
 0&7&0&5&2&0&6\\
 1&8&1&5&3&0&4\\
 2&7&0&5&2&0&5
 \end{array}
$$
In particular the two higher vector counts introduce no new term. The rank-four point argument at determinant ten removes all rows, with at most five exterior factors and the outgoing degree-three equation retained. There is no high singleton-free term there. At exactly fifteen the full exterior comparison already incorporates the cutoff. Thus subtracting $d_S$ of a lifted primitive reduces $J'_2$ to the stated exterior subspaces. The pure contact changes by a boundary.

The level-fifteen terms with potentially visible contact have precisely the three singleton profiles above at $h=7$. Remove them by the same reverse operation. All remaining level-fifteen terms have zero projection. The terms **above** fifteen after negative transpose are exactly
$$
             (h,b,c,s)=(1,0,1,8),(1,1,0,9),(3,1,0,8).
$$
The first two coefficients are transport closed because the pure term at $(h,s,r)=(2,9,1)$ has already been removed. Their point groups vanish in degree one with a single exterior tensor. This leaves only the triple at three vectors and its source at four. No higher-symbol equation is changed by the level-fifteen reductions.

Run `python3 -IB ten-spin.py | cmp - ten-spin.log`.
