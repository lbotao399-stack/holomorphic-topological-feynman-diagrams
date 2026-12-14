# The first tensor of graph 148 and fifteen independent exceptional fields

[First tensor](current_148.json) · [One square](unit_148.json) ·
[Joint tests](direct_fifteen.py) · [Field and mean certificates](direct_fifteen.json)

## First readings and the square

As on [graph 146](unit_146.md), use the injections at $8,9,10$
against 11. Slots are numbered from zero in edge-major order.
The 36 incidence equations have rank 33. On edge $8\to9$,
eight times the difference of slots 45 and 46 equals three
times the bare integral by [direct-edge integration](chain_omissions.md).
The other fourteen free readings reduce at vertices 0 and 4 to
3,078,257 level-nine scalar terms. After 184,503 plane terms
there are no surviving diagonal contributions. Rational Euler
bounds give 18 positive and 30 negative entries.

Take the formal coefficients of $1,\zeta(3),\zeta(5),\zeta(3)^2,\zeta(7)$.
Modulo the bare row use labels $0,1,3,7,10$ in the
[projective rank test](one_square.md). The rank of the full
first tensor evaluated on a nonzero balanced charge is five,
except at ten projective directions of rank four. In coordinates
$(x,1,y,-1-x-y)$, the eliminant of $x$ has degree ten with
four real roots and determines $y$ uniquely. The squarefree
factor degrees at 109, 11 and 31 are respectively $(10),(1,9)$
and $(2,3,5)$. They give a transitive group with a point
stabilizer transitive on the other nine points, and a
transposition by taking the fifteenth power of the last cycle
type. The group is $S_{10}$.

Square the current on label 15 at unit injection at 9 against
11. The [chain and forest formula](unit_151.md#chain-compression-before-the-forest-sum)
sums 2,416 separating forests in 66 groups on 102 power blocks.
The 102 tested proper subsets through the marked chain have
minimum surplus two. After compression there are 1,785,840
numerator terms and, after star reduction, 498,184 scalar terms.
The 15,499 plane terms give
$$
\begin{aligned}
 &\frac{138286128918493680808477}{3228694463185551360000000}
 -\frac{463680261891621226913}{1245638295982080000000}\zeta(3)\\
 &-\frac{12561510096001999}{37746615029760000}\zeta(5)
 -\frac{23771819}{20595871296000}\zeta(3)^2
 +\frac{620057099}{833976000}\zeta(7).
\end{aligned}
$$

Take alternating cofactors of the bare row together with labels
$0,1,3$ in the degree-ten field. They annihilate every first row
there. Their coordinates span four dimensions over the rationals.
Multiplication by $2(x+1)y$ and by $y^2$ gives seven dimensions
together. Adding the contraction against the displayed square
times $(x+1)^2$ gives eight dimensions. Including all cofactor
coordinates times $(x+1)^2$ gives nine. By the
[one-coefficient criterion](z5_end.md#one-coefficient-on-the-defect-orbit)
the computed term cannot be canceled by the two unknown
coefficients. Thus the square restores rank five on the entire
exceptional orbit. The [ordered reduction](z5_quadratic.md#reduction-to-the-diagonal-of-the-defect-locus)
gives rank five for every list of at least two nonzero charges,
allowing repeated labels.

## Independent fields

Combine the ten cases of [the weighted calculation](direct_means.md)
with [130](unit_130.md), [135](unit_135.md), [146](unit_146.md),
148 and [182](unit_182.md). Each of these fifteen eliminants has
group $S_{10}$. The receipt recomputes all fifteen discriminants.
At the listed primes, coding a nonsquare by one and a nonzero
square by zero gives a binary matrix of rank fifteen. Thus the
discriminant square classes are independent and the joint
splitting group is $S_{10}^{15}$. In fact a nontrivial Galois
intersection with the next factor would contain its unique
quadratic subfield, contrary to independence since all characters
of the earlier product of order two are products of signs.

Consequently, prescribing $k_i$ distinct exceptional projective
directions on graph $i$ requires a field of degree divisible by
$$
              \prod_i\frac{10!}{(10-k_i)!}.
$$
Indeed the pointwise stabilizer in each factor is $S_{10-k_i}$,
and the second coordinate $y$ is determined over the field of $x$.
The directions themselves generate a field of exactly that
degree. Every choice of counts from $0,1,\ldots,8,10$ occurs
with no further rational exceptions over that field, since the
remaining stabilizers fix no other root. Nine necessarily imply
ten. In particular a field of degree not divisible by 10 sees
no first-rank defect on any of the fifteen graphs.

## Ordered words with a direct weight

The [degree-26 result](direct_means.md) extends to all fifteen
graphs. In the additional five cases use labels $0,1,3,7,15$
on 130, 135 and 182, and $0,1,7,10,15$ on 146 and 148.
The four matrix ranks in that proof are $4,11,21,10$ throughout
and the direct row on the direct dipole vanishes modulo the
bare integral. The square tests linked above supply nonvanishing
at mean $3/8$. Thus for direct transfer $\rho$ and each integer
$N\ge0$, inserting $\rho^i(1-\rho)^{N-i}$ before any ordered
word of at least two nonzero charges preserves rank five on
all fifteen graphs simultaneously for all but at most 390
integers $0\le i\le N$. This follows by union of the fifteen
sets at means $(3+i)/(8+N)$. All pairs $i=3r,N=8r$ with
$r\ge0$ integral succeed.

~~~sh
archive=$(mktemp -d)
python3 -B z5_more.py 148 --archive "$archive/htf148" | cmp - current_148.json
for worker in scalar angular
do
    python3 -B z5_one_unit.py 148 --archive "$archive" --worker "$worker"
done
python3 -B z5_one_unit.py 148 --archive "$archive" | cmp - unit_148.json
python3 -B direct_fifteen.py | cmp - direct_fifteen.json
~~~
