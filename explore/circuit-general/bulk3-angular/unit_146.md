# The direct current of graph 146

[First tensor](current_146.json) · [Square](unit_146.json) ·
[Chain formula](unit_151.md#chain-compression-before-the-forest-sum)

Take the five formal coefficients in order
$1,\zeta(3),\zeta(5),\zeta(3)^2,\zeta(7)$.
On the sixteen original edges of graph 146 the first integrals have
rank five except for ten projective charges of rank four. Exactly
four exceptions are real. Every ordered list of at least two nonzero
balanced charges has rank five, allowing repeated edges.

Here the three basis charges are unit injections at $8,9,10$
respectively against 11. Write $F_{3j+k}$ for the first integral
on edge $j$ with basis charge $k$, numbered from zero.
The 36 incidence equations have rank 33. The edge $8\to9$
has label 15, so $8(F_{45}-F_{46})=3K$ for bare integral $K$.
The remaining fourteen free readings reduce through the two
stars at 0 and 4. They give 2,624,496 scalar terms and 180,169
plane rows. The resulting 48 entries have 31 positive signs and
17 negative signs by the rational Euler bounds.

## A single square

On label 15 take the square of the current at unit injection
at 9 against 11. Its integral is
$$
\begin{aligned}
 &\frac{23848510759692417441569}{461242066169364480000000}
 -\frac{1817369037768236129}{4044280181760000000}\zeta(3)\\
 &-\frac{7943043750372047}{19772036444160000}\zeta(5)
 -\frac{22573063}{39230231040000}\zeta(3)^2
 +\frac{191621565037}{213497856000}\zeta(7).
\end{aligned}
$$
Applying the linked chain formula gives 2,406 separating forests,
66 groups of omitted labels, and 102 original power blocks.
The 102 proper bridgeless subsets through the marked chain have
minimum surplus two. The level-nine numerator after chain integration
has 1,732,769 terms, and star reduction and angular integration
give 431,066 scalar terms and 15,230 plane rows.

For the [orbit test](one_square.md), labels $0,1,3,7,10$
give the five independent rows modulo the bare direction.
In the charge chart $(x,1,y,-1-x-y)$ the defect polynomial of
degree ten has squarefree factor degrees $(10)$ at 19, $(1,9)$
at 17 and $(1,2,7)$ at 67. The
[cycle criterion](z5_end.md#joint-galois-group) gives $S_{10}$.
In this field $y$ is uniquely determined by $x$.
Take the alternating cofactors of the four rows consisting of
the bare integral and the first readings on $0,1,3$.
Their coordinates have rank four and annihilate all first readings
there. As in [graph 151](unit_151.md#why-this-one-square-suffices)
the unknown mixed and last square terms lie in the span of the
cofactor coordinates multiplied by $2(x+1)y$ and $y^2$.
This span has dimension seven. Adjoining the displayed square
contracted against $(x+1)^2$ times the cofactors gives dimension
eight. Adjoining all coordinates with this last multiplier instead
gives dimension nine. Thus the square repairs the defect on the
entire orbit. The [reduction to the diagonal](z5_quadratic.md#reduction-to-the-diagonal-of-the-defect-locus)
proves the ordered assertion.

~~~sh
archive=$(mktemp -d)
python3 -B z5_more.py 146 --archive "$archive/htf146" | cmp - current_146.json
for worker in scalar angular
do
    python3 -B z5_one_unit.py 146 --archive "$archive" --worker "$worker"
done
python3 -B z5_one_unit.py 146 --archive "$archive" | cmp - unit_146.json
~~~
