# Exact denominators for recovering the sixteen twistor readings

The [recovery problem](../../explore/circuit-general/twistor-completion/first/recovery.md)
admits a sharp integral refinement. In the 533 nonzero historical
charts, even allowing different integer linear decoders for every
source matrix, **thirteen** edge indices are necessary. Exactly
21 thirteen-index sets work, precisely the sets with a decoder
independent of the preparation. They therefore suffice on all
555 historical and 22 shifted charts.

Require instead rational recovery by conservation on all 577 charts,
including the original zero charts, with a common choice of ten
indices. Among the 131 qualifying sets the smallest possible common
denominator is **55,440**. Minimizing the largest of the individual
chart denominators gives **18**. Exactly the same six sets minimize
both. Take
$$
 5,7,9,12,13,14,15
$$
together with any two of $0,1,2$ and one of $3,4$.
The denominator means a positive integer clearing an entire decoder.

## Proof

The edges outside the chosen set must form a forest, since otherwise
a circulation on their cycle is invisible. Contract that forest.
The measured edges now have incidence matrix on its components,
with loops allowed. Let $V$ be the original integer source matrix
with three columns and $W$ the component sums of its rows, including
the balancing row. For a direction $s$ the measured divergences
on the contracted graph are $Ws$. Conversely they are the only
constraints on the measured currents given $s$, since every tree
can be solved by leaf removal if its total prescribed divergence
is zero.

A rational decoder exists precisely when $W$ has rank three.
In fact the least denominator $d$ is the least positive integer
such that
$$
 d\,\operatorname{span}_{\mathbb Z}\{\text{rows of }V\}
   \subseteq \operatorname{span}_{\mathbb Z}\{\text{rows of }W\}.
$$
Sufficiency follows from solving for $dVs$ using the component
divergences and then applying leaf removal with integer operations.
For necessity use a spanning tree of the connected contracted graph
to route $Ws$, setting all other readings to zero. This particular
choice depends integrally on $Ws$. Applying the cleared decoder and
taking original divergences now gives $dVs$ integrally from $Ws$.
The argument applies to conservation identities. On each nonzero
chart a linear decoder on actual currents must also be a conservation
identity, by the open-set argument in the recovery proof.

For full rank $W$, write $g(W)$ for the positive greatest common
divisor of its three-row determinants. This is the index of its
row lattice in $\mathbb Z^3$. Indeed integer row and column operations
of determinant one preserve both, and in diagonal form the equality
follows by multiplication. For each row $v$ of $V$, adjoining it
enlarges the lattice by a cyclic quotient of order
$g(W)/g([W;v])$, where the bracket denotes row concatenation.
Taking the least common multiple over $v$ gives the least $d$.
Taking a further least common multiple over the charts gives the
least common denominator for a prescribed edge set.

For universal recovery a component must contain at most one allowed
source vertex. If it contains two, the path between them carries an
invisible unit dipole. Otherwise the component divergences already
give every source and leaf removal works integrally.

The [independent enumeration](2026-12-13-recovery-lattice.py)
uses component mergers and integer determinants. It checks every
count, elimination trail and final set digest of both original
recovery tests. For integer recovery the 533 nonzero charts suffice
to eliminate all twelve-index sets by index 101 and to leave exactly
21 thirteen-index sets by index 221. Smaller sets fail by
monotonicity. The [receipt](2026-12-13-recovery-lattice.json)
also hashes the two denominator costs for all 131 ten-index sets.

~~~sh
python3 -B 2026-12-13-recovery-lattice.py | cmp - 2026-12-13-recovery-lattice.json
~~~
