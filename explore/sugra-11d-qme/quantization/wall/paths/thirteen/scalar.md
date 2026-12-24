# Degree thirty-one without vector or cyclic spectators

At determinant thirteen, the [no-cycle gauge group](../higher/translation.md#range-of-the-comparison)
in effective degree $Q=31$ contains no generator of weight $(13^5)$
modulo total translations. Here $13^5$ denotes five equal rows.
Use the outgoing equation in degree thirty-two.

## Fixed cost

In the [mark notation](shape.md), use $a$ for the four paired
lengths, $t$ for a mark type and $m$ for the omission degree.
The [rank calculation](rank.py) uses the one-box and longer
[rectangular moves](../twelve/rectangular.md#the-full-transferred-operator).
The following counts partition the 95,964 dimensions at the first
unmarked rectangular calculation.
$$
\begin{array}{l|r}
\text{test}&\text{dimensions}\\\hline
m\ge10&10\\
\text{exterior-power support}&89780\\
\text{three mixed scalars}&3203\\
\text{rectangular ranks in the other groups}&2967\\
\text{remaining upper bound}&4
\end{array}
$$
The [first ten](ten-omissions.md) use the cost-three equation.
For the two groups of dimensions $2858,345$ resolve the type-two
marks first. The [support test](shape.md#the-support-test) with all
marks resolved forces three mixed scalars of type two. There are no
type-two kernel columns. In the dimension-$2858$ group every type-two
mark is thus a scalar. In the other group one full $\Lambda^4W$
is left and all type-three marks are in spatial columns in the test.
The indicated full weight $F$ is therefore fixed already before
resolving the type-three marks. The two possible spatial types from
$\Lambda^3(\Lambda^2 E)$ are $(2,2,2,0,0)$ and $(3,1,1,1,0)$.
Take the actual type-three differential with these spectators.
The dimensions and outgoing one-box ranks agree as follows.
$$
\begin{array}{c|c|c|cc}
 m&F&\#\text{ type-three marks}&(2,2,2,0,0)&(3,1,1,1,0)\\\hline
 5&(9^8)&2&5&9\\
 6&(12,11,10,9,9,9,9,9)&1&1&1
\end{array}
$$
All ranks use the [same modular bounds](../twelve/rectangular.md#ranks)
at $1009$. Every group passed to the projected row calculation has
at most five marks. For the two tests just displayed, the one-box
move on the eight-row $F$ exchanges equal adjacent entries.
The [record](rank.log) lists the other dimensions, then the incoming
and outgoing one-box ranks, the ranks after longer moves where
needed, and the remaining upper bound. The four possible lines
are all at $m=6$.
$$
\begin{array}{c|c|c|rrr}
\ell&a&\text{types}&\text{incoming}&\text{dimension}&\text{outgoing}\\\hline
17&(11,10,9,8)&(2,2,3,3)&4&59&54\\
17&(11,9,9,9)&(2,2,3,3)&38&178&139\\
17&(11,10,9,9)&(3,3,3)&3&8&4\\
18&(11,10,10,10)&(3,3)&2&3&0
\end{array}
$$

## Distinguishing two identical old marks from the new one

First consider the two rows with two type-two marks. Denote the
unmarked Schur module of paired lengths $a$ by $P_a$, and let
$O=\operatorname{Sym}^2 M_3$. Use the
[creation component](../twelve/creation.md#the-component-of-the-differential)
that extracts two unmarked factors and produces a new type-two mark.
With three such marks in the output, before applying the quotient and
inclusion to $M_2$ this is the composite
$$
 P_a\otimes\Lambda^2(\Lambda^4W)\otimes O
 \longrightarrow P_p\otimes\Lambda^4W\otimes\Lambda^2(\Lambda^4W)\otimes O
 \longrightarrow P_p\otimes\Lambda^3(\Lambda^4W)\otimes O .
$$
The first map uses a projection to paired lengths $p$.
Use respectively
$$
\begin{array}{c|c}
 a&p\\\hline
(11,10,9,8)&(10,10,9,7)\\
(11,9,9,9)&(10,9,9,8).
\end{array}
$$
On both sides the natural maps from full exterior powers to the
actual marks are injective on degree-six rectangular cohomology.
Indeed all four [comparison tests](shape.md#comparing-the-creation-map)
are empty at degree five by the enumeration. The map with full
powers followed by the projection to the actual marks equals the
creation map on their images, since the original mark slots are
untouched.

Take $F=(13,11,10,10,10,10,10,10)$. With $S_FW\otimes O$ the
unmarked dimensions at omissions five through seven are $2,3,0$.
Consequently its degree-six cohomology has dimension at least one.
We show that the displayed composite before tensoring by $O$ is
nonzero on a copy of $S_FW$ for each row. The resulting split
injection detects at least one class, hence the whole possible
line in the corresponding source by the upper bounds.

For the first map use the adjoint multiplication by the four-label
Pfaffian in the skew variables. It is enough to test it after
subtracting the least target row $p_4$ from every paired length
in both source and target. Multiplication by the full Pfaffian to
power $p_4$ intertwines the two calculations by a determinant twist.
In the reduced lengths $b$ use the highest vector
$$
    \operatorname{Pf}_2^{b_1-b_2}\operatorname{Pf}_4^{b_2-b_3}
    \operatorname{Pf}_6^{b_3-b_4}\operatorname{Pf}_8^{b_4}.
$$
Pair the source vector with the target vector times the Pfaffian
on directions $1,2,7,8$. In the monomial pairing the squared norm
of each monomial is the product of its exponent factorials.
The [two entries](pfaff.log) are $11200,54$. Thus the first map
is nonzero in both rows, and exterior Pieri makes its multiplicity
one.

To check the last exterior projection use Young's seminormal form
on the multiplicity of $S_FW$ in $P_p\otimes W^{\otimes12}$.
Keep first the paths through paired lengths $a$ after four boxes.
The following triples of sets give successive blocks of four row
numbers, starting at zero and adding the boxes in increasing row
order within each block.
$$
\begin{array}{c|ccc|r}
a&1&2&3&\text{entry modulo }1009\\\hline
(11,10,9,8)&0167&0467&0567&367\\
(11,9,9,9)&0167&0234&0567&832
\end{array}
$$
Each path has the indicated intermediate shape and ends in $F$.
Antisymmetrize within each block and then among the three blocks.
The entries are the coefficients of the original paths. In detail,
if $r$ is the next box content minus the current one, the adjacent
transposition gives $1/r$ on the path and $1+1/r$ on its interchange,
omitting the interchange for $|r|=1$. Content is column minus row.
The [computation](pfaff.py) uses unnormalized alternating sums,
with all denominators invertible at the prime. Alternating among
the last two blocks before the final alternation would multiply
each entry by two. After the internal projections the first block
therefore uses the unique Pieri map already tested, and the last
two give the required old exterior pair. The last alternation is
nonzero on that subspace as claimed.

The second source cannot reach the first target by vertical Pieri.
The two equations thus kill first the line of paired lengths
$(11,10,9,8)$ and then the other. In this component the number of
marks increases by one. The third row of the fixed-cost table has
only three marks and cannot supply five. All other possible leading
terms in the same cost have already been removed by boundaries.

## Creating the first type-two mark

For the remaining rows of types $(3,3,3)$ and $(3,3)$ use
$p=(11,10,8,8)$ and $(11,10,9,9)$ respectively. In each case
extract the last four directions as in the
[two-triple calculation](ten-omissions.md#a-third-mark).
At the block identity the highest derivative gives
$9^2+2\cdot9=99$ and $10^2+2\cdot10=120$.
The first map to $\Lambda^4W$ is therefore split injective.
There are no earlier type-two marks to antisymmetrize against.
With the old marks fixed, the kernel test in degree six with
$\Lambda^4E$ has dimension zero in both rows. The quotient test
in degree five with $\Lambda^2E$ has dimension and outgoing rank
$2,2$ and $1,1$ respectively. The [one-mark sequences](shape.md#the-mark-modules)
therefore give injectivity on cohomology also for the actual new
mark. For $\ell=17$ use this equation after removing the two
four-mark inputs, since they could otherwise contribute at the same
number of output marks.

At each cost use the full differential on
the chosen primitive. The cost filtration is finite at the prescribed
weight and endpoint excess. This proves the assertion by the
[endpoint and translation comparison](../higher/translation.md#removing-one-column).

Use the determinant-twelve replay dependencies and run
~~~sh
python3 -IB ten-omissions.py | cmp - ten-omissions.log
python3 -IB rank.py | cmp - rank.log
python3 -IB pfaff.py | cmp - pfaff.log
~~~
