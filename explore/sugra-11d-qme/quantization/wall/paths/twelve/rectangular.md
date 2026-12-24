# The rectangular differential with all adjacent moves

Use the [translated scalar calculation](../eleven-scalar/#the-complex-at-fixed-cost) with its [spectator](../eleven-scalar/hooks.md#highest-coefficients-with-a-spectator). For generator type $w$ set $N=w_1$ and tensor with type $(N-w_5,\ldots,N-w_1)$ before taking the $N$th determinant. Write $E$ for the five spatial directions, $H$ for the three traceless colour directions and $W=E\oplus H$. The exterior omissions $\chi$ are dual to $\operatorname{Hom}(H,E)$. After taking out the determinant cube, the rectangular differential acts on the symmetric algebra of $\Lambda^2 W$ and on the marks.

For endpoint excess $\ell\ge17$, a marked path of length $k$ and charge $c$ costs $k-1-c$. At total cost $u$ the omission degree is $m=Q+15-2\ell-u$. The cost-preserving differential is
$$
 d_0+\partial,\qquad
 \partial=\sum_{\substack{r\in\{0,\ldots,4\},\ i\in\{0,1,2\}\\\text{spatial and colour directions}}}\chi^{ri}\wedge X_{ri}.
$$
Here $d_0$ is the rectangular action on the unmarked variables. The commuting operators $X_{ri}$ replace an odd end by an even end, adding a spatial letter to its exterior word as in the [mark formulas](../eleven-scalar/#the-complex-at-fixed-cost). In particular $k-c$ on each mark is fixed. Group terms by $\ell$, paired partition $\lambda$ on $W$ and the multiset of the $k-c$. The filtration by remaining odd ends is finite.

## The full transferred operator

Use [harmonic representatives](../eleven-scalar/#the-rectangular-cohomology) $v_I\omega_I$ for the $d_0$ cohomology, indexed by a shuffle $I=(i_0,\ldots,i_4)$ of spatial positions in the eight rows, starting at zero. Its omission degree is $\sum_{r\in\mathrm{spatial\ rows}}(i_r-r)$ and its spatial highest weight is $\alpha_r=\lambda_{i_r}+r-i_r$. Write $p$ for harmonic projection and $s$ for the inverse of $d_0$ on its image taking values orthogonal to its kernel, extended by zero on the orthogonal complement of its image. The differential on harmonic representatives is
$$
           p\partial(1+s\partial)^{-1}.
$$
Indeed substitute the finite series $(1+s\partial)^{-1}$ on a harmonic input. The contraction identity $d_0s+sd_0=1-p$ gives the chain identity and the comparison follows by taking the leading term in the odd-end filtration.

Before substituting the $X_{ri}$ treat them as independent commuting variables. The coefficient of order $d$ is equivariant in these variables for the two ordinary linear groups. It removes $d$ spatial boxes and adds $d$ colour boxes. Thus the new spatial highest weight is componentwise at most the old one. Since $\lambda_i-i$ strictly decreases, each spatial position can only move to the right. The total omission degree increases by one, so precisely one position $i_r$ moves across the next colour position. Put
$$
            t=i_r-r,\qquad d=1+\lambda_{i_r}-\lambda_{i_r+1}.
$$
The boxes change only in spatial row $r$ and colour row $t$. Pieri gives multiplicity one and forces a symmetric power in both groups. The map on the complementary mark weight is therefore the $d$ consecutive [one-box maps](../eleven-scalar/#the-first-differential) in spatial row $4-r$ and colour row $t$, up to a scalar.

To fix the scalar let $F$ be the reverse root from spatial row $r$ to colour row $t$ and put $v_j=F^j v_I$. Its root string has length $d-1$. For $0\le j<d-1$,
$$
 d_0(v_{j+1}\omega_I)
              =(j+1)(d-1-j)\,v_j\chi^{rt}\wedge\omega_I .
$$
The occupied pairs are killed by exterior multiplication. Among the other pairs all roots except $(r,t)$ either commute with $F$ or give an ordinary raising operator which kills $v_I$ and commutes with $F$. Further, $d_0^\dagger(v_{j+1}\omega_I)=0$ since each reverse occupied root commutes with $F$ and kills $v_I$. Thus the indicated inverse is precisely $s$. The last product uses $F^{d-1}v_I/(d-1)!$ as the target extremal vector. Taking the coefficient in the single variable at $(r,t)$ gives, besides the sign of sorting $\chi^{rt}$, the factor $(-1)^{d-1}/(d-1)!$. The one-box maps have highest component one at this pair.

These nonzero factors can be absorbed by rescaling the summands. Every shuffle is reached from the ordered initial one by adjacent exchanges. The paths to a given shuffle order the same inverted pairs, and two such orders differ by interchanges of consecutive incomparable pairs. These exchanges act on disjoint positions, so their root operators commute and their two scalars are unchanged. This also gives a consistent choice of extremal vectors. The sign left on a move is exactly
$$
                  (-1)^{\sum_{s\in\{0,\ldots,r\}}(i_s-s)} .
$$
This proves the formula used by [the longer moves](paths.py). Restricting to $d=1$ gives the first differential of the odd-end filtration. Its exactness in a specified group is already sufficient there.

## Two groups at omission degree zero

At $Q=29$ two groups have dimensions $131$ and $203$. Their four paired lengths are $(6,6,6,6)$ and $(7,6,6,6)$, respectively, at $\ell=17$. In the first the multiset of $k-c$ is eight twos and one three. In the second it is six twos and two threes. Every middle term has shuffle $(0,1,2,3,4)$, colour weight $(6,6,6)$, at least two odd-odd singletons $\Theta$, and at most five mixed doubletons. The highest mark weight $\mu$ has its first three rows equal.

The outgoing one-box test uses spatial mark row zero and colour row zero. Its three colour components are independent since the input colour representation is a determinant power. If the test vanishes, the same three equations hold in each of the first three spatial directions by the equal first three weights. Indeed the corresponding vector is invariant under the special linear group on those directions.

Take the least positive $\Theta$ count in the input. At one fewer only the action on $\Theta$ occurs. In a suitable basis of the three traceless mixed doubletons $T^{(\sigma)}$, the equations on this coefficient $f$ are
$$
   \sum_{\substack{j\in\{0,\ldots,4\}\\\text{spatial directions}}}
           T^{(\sigma)}_{ij}\,\partial_{\Theta_j}f=0
     \qquad(i=0,1,2\text{ separately, each colour }\sigma).
$$
The spatial words of $T^{(\sigma)}$ are alternating, and the doubletons are odd. The equations separate by multidegree in the three colours. Some colour occurs at most once, since there are at most five doubletons in total. If it is absent, a coefficient differentiated at $j$ is detected by $T^{(\sigma)}_{ij}$ for $i\ne j$. If the colour occurs once, fix its letter $T^{(\sigma)}_{kl}$ in a source monomial. Choose one of the first three directions $i$ outside $k,l$, then a singleton $\Theta_j$ with $j\ne i$, possible since at least two are present. The resulting coefficient at $T^{(\sigma)}_{ij}T^{(\sigma)}_{kl}$ can come only from that monomial, because just the first letter uses $i$. Thus every coefficient vanishes. Ascending the singleton count proves injectivity on both groups.

## Ranks

The [record](ranks.log) lists the ordinary incoming and outgoing ranks before longer moves, omitting the two groups just handled. The next column counts the additional dimensions removed by using the full transferred operator in unresolved groups. The last column is an upper bound before the change of cost.

| $Q$ | Middle | Incoming | Outgoing | Added | No omissions | Left |
|---:|---:|---:|---:|---:|---:|---:|
| 24 | 5 | 0 | 5 | 0 | 0 | 0 |
| 25 | 1 | 0 | 1 | 0 | 0 | 0 |
| 26 | 101 | 2 | 99 | 0 | 0 | 0 |
| 27 | 1055 | 15 | 1038 | 2 | 0 | 0 |
| 28 | 3625 | 145 | 3474 | 6 | 0 | 0 |
| 29 | 5238 | 351 | 4520 | 32 | 334 | 1 |

The [coefficient calculation](projected.py) constructs the spatial highest basis and then solves the colour equations before expanding the tensor product. Both dimensions must match the independent characteristic-zero character counts. The [row calculation](rows.cpp) applies the spatial move to each basis vector, leaving colour multiplication to the final linear combination. It uses the same fixed projection into 2039 rows per target shuffle as the [smaller calculation](../eleven-scalar/check.py). For the tests up to $Q=26$ the outgoing columns are compared entry by entry with the latter implementation. The spatial and colour formulas are over the local ring at $1009$. All Pieri denominators and root-string factorials are units there. The two dimension equalities give lifts of the computed highest bases by pivot elimination. Thus the projected ranks give lower bounds over the rationals. Each middle test compares ranks in one differential, either the first or the full one.

The spatial row recursion reduces modulo $1009$ after each multiplication and addition, bounded before reduction by $1009^2+1009$. The projected accumulators use signed 64-bit integers. For a fixed spatial basis vector the number of monomials at a fixed word length pattern is bounded by the product of at most ten spatial binomial coefficients, each at most ten. Each of five spatial components acts on at most ten paths with at most ten replacement terms, of coefficient at most two. Even the resulting bound $10^{10}\cdot5\cdot10\cdot10\cdot2\cdot1009$ is below $2^{63}$. The colour contraction has fewer than $2^{30}$ terms, each below $1009^2$.

The sole remaining group has $\ell=17$, paired lengths $(10,9,9,9)$ and two marks with $k-c=3$. Its middle weight has one odd-odd doubleton and one mixed triple, and shuffle $(1,2,3,4,6)$ at omission degree six. It is removed by the [next cost differential](creation.md).
