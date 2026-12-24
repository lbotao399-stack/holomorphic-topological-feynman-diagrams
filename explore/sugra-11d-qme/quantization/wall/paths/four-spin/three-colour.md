# Three spinor brackets modulo new closed currents

Use the [six-spinor projective comparison](six-projective.md)
in the physical permutation sign and the
[marked traces](six-reduced.md). Write $F=\partial A$ for the
positive skew first jet and $Q=[\Psi,\Psi]/2$ for the spinor
bracket. Keep the old current factors $D,C_4$ with all their
jets. Filter by their number, dropping **new** closures on
the associated piece. The following marks inject on that
piece in shifted gauge cohomology.
$$
 \begin{array}{c|c|c}
 \text{open skew count}&\text{mark}&
      \text{relative order}\\\hline
 1&[Q,Q,Q,F]_4&0\\
 3&[Q,Q,Q,F,F,F]_6&0\\
 5&[Q,Q,Q,F,F,F,F,F]_8&0\\
 5&E_2 B_3=[Q,Q,F,F]_4 [Q,F,F,F]_4&k\ge0
 \end{array}
$$
In the last row take arbitrary symmetric derivatives of order
$k$ on the whole triple relative to the even mark. In every
row the exterior indices on each marked factor are independent.
This assertion concerns the map on the open graded groups.
The transport of the old current jets remains to be taken.

## The map before taking gauge cohomology

Use the ordinary pairings of three spinor brackets before any
chiral projection. At the point of the three ordered pairs
in the projective space take the three affine skew coordinates
$t_{12},t_{13},t_{23}$ of the raising subgroup. Their commuting
raising operators $T_{ij}$ insert one empty bridge between
creation species $i,j$. For a monomial with multiplicities
$a_{ij}$ of these bridges and remaining factor $U$ use the
local cohomology class
$$
 U\prod_{\substack{1\le i<j\le3\\\mathrm{pair\ labels}}}
       \frac{a_{ij}!}{t_{ij}^{a_{ij}+1}}\,
                         dt_{12}\wedge dt_{13}\wedge dt_{23}.
$$
Take its image in derived global sections. Equivalently use
the top term of the Cousin resolution at that point, modulo
terms regular in some coordinate in the displayed local
description. Normalize the trace by the ordered residue.
Pair the vacuum by the spin metric. Multiplication by
$\exp(\sum_{\substack{i<j\\\mathrm{pair\ labels}}}t_{ij}T_{ij})$
followed by the residue recovers the original diagram.
The [one-coordinate calculation](source-poles.md#principal-parts)
intertwines the gauge differential in each coordinate. Indeed
the three adjoint actions commute and the coefficient is the
product of the three binomial coefficients. Splitting and vector
transport commute with this prescription as well. This gives
a map on the complexes, also after the signed projection.
The evaluated positive-chirality tensor is precisely the
alternation on the six physical spinors.

A marked trace is gauge closed by covariance of $Q$ and
the first jets, and its whole derivative remains gauge closed.
In the free expression use integration by parts to eliminate
the momentum on the only mark or on $E_2$. At fixed old current
count filter further by the spatial degree off the old currents
and vectors. A transfer of momentum onto one of these spectators
reduces that degree. Thus the open test can use spinor and open
skew total momentum zero. The relative derivative on $B_3$
still includes all its gauge-letter terms.

## A common Cartan stabilizer

Use the exterior spin representation on eight directions. A
basis vector of positive chirality has an even mask $x$ from
$0$ to $255$, with bit positions $0,\ldots,7$. The operators
$c_i,c_{i+8}$ are exterior multiplication and interior
contraction, respectively, at position $i$. Use the symmetric
spin pairing
$$
 B(x,y)=
 \begin{cases}
  (-1)^{\sum_{\substack{i\in x\\\mathrm{occupied\ bits}}}i},
                  &y\text{ complementary to }x,\\
  0,&\text{otherwise}.
 \end{cases}
$$
This is the usual reversal followed by top coefficient. In the
hyperbolic vector basis let $T(i,j)$ act by
$z\mapsto (e_j,z)e_i-(e_i,z)e_j$. The corresponding spin
action is $[c_i,c_j]/2$. With the
[wall pairing](source-colours.md#a-test-before-adjoining-old-currents)
the defining trace is twice the coordinate pairing on the
Cartan. For the integer test only, multiply each bracket
matrix by four. Its entries are determined by
$$
 \operatorname{tr}\big(4Q_{xy}T(i,j)\big)
     =2B\big([c_i,c_j]x,y\big)
$$
where $Q_{xy}$ is the polarized bracket on the two flags.
The code checks all $120$ generators on all ordered pairs
of the six masks. The factor $4^3$ is common to every
tested mark.

In order take masks $0,63,120,135,192,255$. Their common
Cartan stabilizer contains the five-dimensional space $W$
spanned by the rows
$$
 \begin{pmatrix}
 1&-1&0&0&0&0&0&0\\
 1&0&-1&0&0&0&0&0\\
 0&0&0&1&-1&0&0&0\\
 0&0&0&1&0&-1&0&0\\
 1&0&0&-1&0&0&1&-1
 \end{pmatrix}.
$$
Take $A$ linear with independent first jets in $W$. Put
arbitrary waves on the six indicated spinors, with momenta
$(p,0,-p,0,0,0)$ for an arbitrary covector $p$. Both $[A,A]$
and $[A,\Psi]$ vanish identically, so every actual gauge
boundary evaluates to zero. Total derivatives vanish because
the skew first jets are constant and the spinor momenta sum
to zero. A boundary in the open quotient lifts to a boundary
plus terms with new closed cycles. This follows by lifting its
primitive before discarding the cycles and evaluating the full
projective differential. A closed cycle on these first jets
is an even trace, since the matrices commute. Through five
letters the only nonzero possibilities have lengths two and
four. A positive derivative on a cycle vanishes. We allow
arbitrary colour tensors in all remaining slots.

## Separating the placements

Polarize the skew slots before imposing spatial symmetries.
For a signed partition of the six flags into pairs write
$u,v,w$ for their three bracket matrices, with all three
choices of the distinguished last pair. All three commute
with each skew jet in $W$. The single-trace test thus takes
the diagonal of $(uv+vu)w$ against the product of the skew
jets. For $E_2 B_3$ take the diagonal of $uv+vu$ against the
two selected jets and the diagonal of $w$ against the three
others. Multiply by the $k$th power of the sum of the two
momentum coefficients of the last pair. These tests sum all
bracket orders with the fermionic permutation sign. Common
nonzero symmetrization factors do not affect the column ranks.
The derivative terms on $F$ vanish here. The three possible
momentum coefficients $0,1,-1$ give just the tests $k=0,1,2$
for zero, positive odd and positive even order. Varying $p$
detects every symmetric derivative tensor by polarization.

Test the resulting tensors on all tuples of basis rows of
$W$. At three letters the unwanted traces span at most
$3\cdot5=15$ dimensions. At five letters the ten choices
of the quadratic trace with arbitrary coefficients give
$10\cdot5^3$ columns. There are at least $15\cdot5=75$
independent relations, since two disjoint quadratic traces
can be inserted in either order. Indeed in each fixed
first-trace summand the three insertions of a second trace
times a linear form are independent. In an orthogonal basis
one may give the desired two slots the same label and the
last a different prescribed label. This proves independence
of all the stated identifications in the direct sum of the
ten summands. The fourth traces contribute at most $5\cdot5$
more. Thus the upper bound is $1250-75+25=1200$.

The [integer test](three-colour.py) gives the following
lower bounds on the combined ranks by reduction modulo $1009$.
$$
 \begin{array}{c|c|r|r|r|r}
 q&k&\text{tests}&\text{closure bound}&
   \text{additional columns}&\text{combined rank}\\\hline
 1&0&5&0&1&1\\
 3&0&125&15&1&16\\
 5&0,1,2&3125&1200&11&1211
 \end{array}
$$
The eleven columns at five are the single trace and the ten
choices of the two slots of $E_2$. At positive order even
the extra undifferentiated colour column is allowed in this
rank check. Signed 64-bit arithmetic suffices before reduction.
Each bracket is a signed partial permutation with entries of
absolute value at most two. The $15$ pairings, three choices
and two orders give a bound $720$ per diagonal entry or pair
of entries before the two sums of length at most sixteen.

Consequently a relation modulo new cycles has zero coefficient
on every placement. After this separation, arbitrary first-jet
spatial directions test the whole exterior tensor of each
factor. The argument therefore detects all spatial multiplicities,
including order zero where the two five-letter marks coexist.
Tensor with the old current groups on the graded piece, with
their jets retained, and average the labelled factors of each
kind. This preserves the injections.

~~~sh
python3 -IB three-colour.py | cmp - three-colour.log
~~~
