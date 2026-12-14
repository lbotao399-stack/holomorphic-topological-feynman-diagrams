# First moments of the cube with the three-segment dipole

All 48 signed first moments at historical index 298 are rational
combinations of ordinary multiple zeta values of weight at most seven.
The [exact reduction](cube_first.py) and [receipt](cube_first.json)
give a three-column tensor and the remaining two scalar inputs in
addition to the [bare input](cube_lift.md). This gives the period
class and explicit finite integrals. Evaluation of the individual
zeta coefficients is still open.

## Three columns

Write $K$ for the signed bare integral. Write
$Y_{uv}(i,j)$ for the electrical current from $u$ to $v$ under
injection at $i$ and withdrawal at $j$. Brackets mean integration
against the original oriented volume at the standard three sources.
Set
$$
 F=\langle Y_{57}(9,11)\rangle,\qquad
 D=\langle Y_{01}(10,11)\rangle .
$$
The 153 conservation and signed symmetry equations have rank 45
in the 48 entries at fixed $K$. In zero-based edge-major order
the free slots are 34, 38, 47. They are
$$
 F,\qquad D/2-5K/16,\qquad 3K/8.
$$
Indeed slot 47 is the [direct dipole](../source-support/words.md)
on the central segment $10\to11$. The equations give
$D=2\,\mathrm{slot}_{38}-\mathrm{slot}_{47}+K$.
The receipt lists all coefficients in order $K,F,D$, without
asserting independence. An arbitrary nonsingular change of the
three sources multiplies the density by its determinant to the
fifth power and transforms the currents linearly.

Use the [cube order](cube_lift.json) throughout. Denote by
$t_i$ the compressed resistances and by $U$ their sum of products
over tree complements. An original numerator monomial has coefficient
$c$ and powers $\beta_j-1$ on the 16 original edges. Set
$b=c\prod_j\Gamma(\beta_j)$ and let $a_i$ be the sum of the
$\beta_j$ in compressed chain $i$. Chain integration has coefficient
$b/\prod\Gamma(a_i)$ on the level-eight Schwinger integral
with powers $a_i$. Conditional on the total resistance of each
chain, the mean resistance fraction of segment $j$ is $\beta_j/a_i$
by simplex integration.

In particular $a_{11}=7$ in every monomial. For $D$ multiply the
bare monomial by
$$
 \frac{\beta_{15}}7\,Y_{01}(6,7).
$$
Indeed transferring unit charge between the two interior points
contributes to exterior edges by exactly the intervening fraction
of the chain. The polynomial $U Y_{01}(6,7)$ has 36 terms by
the tree formula. Each raises both face sums by at least two.
Consequently every term at level nine falls under the
[two-heavy-face theorem](cube_lift.md). The strict cuts follow
by adding a dual tree to an already strict tuple. Each set of
$k$ dual vertices contains at most $k-1$ of the tree's edges.

## Local transfer for the other column

Write $U_i=\partial U/\partial t_i$. Three polynomial identities
on the compressed graph are
$$
\begin{aligned}
 U Y_{57}(5,7)&=U-t_{10}U_{10},\\
 2U Y_{57}(3,5)&=t_8(U_4-U_{10}-U_8),\\
 2U Y_{57}(7,6)&=t_{11}(U_9-U_{10}-U_{11}).
\end{aligned}                                                    \tag{1}
$$
For the first use tree inclusion. For the next two, currents on
the three edges out of a trivalent vertex sum to zero on any
cycle. In the cycle metric the squared length of the edge
functional $i$ is $U_i/U$ by determinant differentiation.
Polarizing the sum-zero identity therefore gives each mixed
inner product. Subtract the cycle correction to a unit routing
on one edge, multiplying its functional by its resistance.
The signs in (1) are also checked by enumerating all trees.

By linearity the insertion for $F$ on the compressed monomial is
$$
 Y_{57}(5,7)+\frac{\beta_{12}}{a_8}Y_{57}(3,5)
       +\frac{\beta_{14}}7 Y_{57}(7,6).
$$
In the last term the contribution involving $U_9-U_{10}$ integrates
to zero after summation. The label interchange
$(2\;3)(4\;5)(8\;9)$ preserves the weighted numerator with
multiplier $\beta_{14}$ and interchanges 9 and 10 on the compressed
edges. The replay checks the coefficient symmetry directly.
Here the difference divided by $U$ and multiplied by $t_{11}$
is bounded by (1) and the tree bounds. The cancellation is taken
before any separation of the two terms.

Let $I(a)$ denote the unweighted dual position integral in 16
dimensions, with the [normalization of the bare formula](cube_lift.md#elimination-in-the-dual-octahedron).
Integration by parts replaces $t_iU_i/U$ by $a_i/8$ in a bare
Schwinger integral. The off-diagonal pair in (1) gives the
following total for $F$, summed over original monomials,
$$
 \frac1{16\Gamma(8)}
 \sum b\left[(16-2\beta_{11}-\beta_{14}-\beta_{12})I(a)
                 +\beta_{12}\,\Delta(a)\right],
 \qquad
 \Delta(a)= I(a+e_8-e_4)-I(a+e_8-e_{10}).                   \tag{2}
$$
Here $e_i$ adds one to position power $i$. A critical difference
in (2) is defined jointly as below.

For the shift, fix the scale at an untouched edge. Differentiate
$U^{-8}$ in the direction $\partial_4-\partial_{10}$, keeping
$t_4+t_{10}$ fixed. Integrating the derivative against the
monomial with the extra $t_8$ lowers the corresponding power.
For $a_j>1$ the factor $(a_j-1)\Gamma(a_j-1)=\Gamma(a_j)$
cancels the lower gamma shift. At $a_j=1$ the endpoint
$t_j=0$ gives the same coefficient with that parameter omitted.
The dual tree polynomial sets its edge to zero, exactly deleting
the corresponding position link. The upper shift gives the factor
$a_8$, canceling the share denominator. This proves (2) on the
strict tuples and also on the small real perturbations used next.
The diagonal integrations have zero endpoint flux by the strict
one-variable cuts.

## Resolving the paired logarithmic boundary

Complete the dual octahedron by the point $A$. Use $p_{ij}$ for
the position powers and $p_{iA}=16-\sum_{j\ne A}p_{ij}$. Thus
indices $8,4,10$ are links $25,32,35$ on the dual. Both shifts
in (2) raise $p_{3A}$ by one. If $p_{3A}=7$, neither new integral
is taken separately. Write $I(+ij,-kl,\ldots)$ for changes to
the indicated powers from $I(a)$. Then
$$
\begin{aligned}
 7\Delta(a)={}&(p_{35}-p_{32}) I(a)\\
 &+\sum_{i=0,4}p_{3i}
 [ I(+3i,+25,-35,-2i)-I(+3i,+25,-32,-5i)] .                 \tag{3}
\end{aligned}
$$
To prove this increase $p_{30}$ by $\epsilon>0$ and decrease
$p_{01}$ by the same amount before taking (2). Both shifted
integrals now satisfy strict cuts for sufficiently small
$\epsilon$. In fact the only equality on either shift before
perturbing is the pair $3,A$ and its complement, as the replay
checks. The Schwinger difference in (1) has a bounded current
multiplier, so it converges to its original integral by domination
using perturbations of both signs on the unshifted tuple.
The dual formula for real powers follows from the same positive
Schwinger integrals.

Send vertex 5 to infinity and integrate the divergence at vertex 3
along $x_3-x_2$. With $d_{ij}=|x_i-x_j|^2$, the constant contribution
is $p_{35}-p_{32}$. Each $i=0,4,A$ contributes
$p_{3i}(d_{2i}-d_{32})/d_{3i}$. Restoring the omitted links
gives (3) with $7$ replaced by $7-\epsilon$ on the left.
The flux vanishes at finite punctures by strict powers below
$15/2$ and at infinity by $p_{35}<8$ for the original tuple.
The right-hand side has strict cuts even at zero. Taking the
limit proves the identity. Strict cuts give locally uniform
domination by the [ordered-distance argument](wagner/README.md#strict-cuts-including-negative-powers).

## Signed links and exact counts

All resulting level-eight tuples have heavy vertices 4 and 5.
The four ordinary arms at 4 are positive. The only possible
negative finite links are $05$ and $24$, each of power $-1$,
and they never occur together. The first is an anchor-to-anchor
power. The second joins the heavy vertex 4 to its opposite 2.
Eliminate 4 using the [negative-star formula](cube_lift.md#negative-powers-at-a-conformal-star)
with both nonpositive links to $A$ and 2. The four positive
arms still end at $0,1,3,5$. The additional corrections can
only decrease direct powers from 2 or $A$, including their
mutual link. In particular the link from $A$ to 5 is still
nonpositive. The three cases at $A$ and the remaining bridge
argument of the two-heavy-face theorem apply unchanged. They
allow signed direct powers. Absolute convergence follows from
the strict cuts and the termwise bound in the negative-star
formula.

The 113,021 original terms give 53,888 different tuples before
cancellations. With the $\beta_{12}$ multiplier, 44,993 nonzero
ordinary differences and 8,124 critical ones remain. The former
use 10,530 boundary contributions. After (3), the complete
$F$ has 112,696 position tuples, including 8,124 for each
negative-link choice.

~~~sh
OPENBLAS_NUM_THREADS=1 python3 -B cube_first.py --archive /tmp/cube-first.gz | cmp - cube_first.json
~~~

Each archive line gives a tag, powers and integer coefficient.
Tag F uses the twelve dual links followed by $05,24$. Divide
its sum by $564480$. For tag D pair every row with each of the
36 tag T rows. Add powers, multiply coefficients and multiply
by $a_i$ for each raised power $i$ in the T row. Divide this
sum by $282240$. The D and T lists are stored separately to
retain the factorization.
