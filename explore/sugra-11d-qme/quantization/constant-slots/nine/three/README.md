# Nine constant strengths, three strict and three active labelled fields

Use the notation in [one.md](../one.md). Here the two frozen fields have
orders $p,q$ with $p+q=31-s$, where $s$ is the weight of all six
remaining fields. The entire two-wave point row vanishes. This
includes every possible highest first part from nine through
twelve. The proof below separates the strict incoming correction,
the highest-wave transfer and the action on both frozen fields.

## Preceding cohomology

Write $S$ for the weight before the last active field, of
Taylor order $m=s+1-S$. The preceding strict test has $h=3,a=2$.
The [281 rank pairs](low.tsv) for first parts through eight use
the [ordinary highest-weight quotient](../../normal/five.md).
They leave 48 types. The [first-part-nine calculation](../one.md)
adds two copies at $(9,-2,-3)$. The remaining first parts
$10,\ldots,13$ give zero by the [five-slot test](../../normal/five.md).
The Pieri step gives 324 types $\lambda$ with
$9\le\lambda_1\le12$ in weights $3,\ldots,19$.

All 49 multiplicities are exact over the rationals and achieved at
$1009$. The [adjacent rank bounds](adjacent.log) saturate at the
source of the incoming arrow for all 49 types, and at the target
of the outgoing arrow for all but six. In these six cases split
the two labelled arguments by [exchange sign](exchange.log). Compute the trace of the exchange on a pair of equal
orders by doubling each weight of a single argument. For the two
signs take half the sum and half the difference of the ordinary
dimension and this trace. The identity is the character formula for
the symmetric and exterior squares. The split adjacent ranks leave
five outgoing ranks requiring an [integer test](exact3.log).
$$
\begin{array}{c|r|r|r|r}
 \mu&\text{exchange sign}&\text{columns}&\text{rows}&\text{rank}\\ \hline
 (5,3,-5)&+1&7&8&6\\
 (2,2,1)&+1&405&575&291\\
 (2,2,0)&-1&273&243&161\\
 (5,1,-2)&-1&701&621&424\\
 (2,2,1)&-1&392&525&281
\end{array}
$$
Here the signs refer only to exchange of the two labelled arguments.
Choose a basis of highest columns and a dual unisolvent set of wave
tests independently by modular minors, then evaluate the differential
on those columns and rows over the integers. The worker uses checked
signed arithmetic for the integer evaluation and FLINT for rational
rank. The multiplicity sums at $S=1,2,3,4,5$ are $1,21,68,24,4$.

## Transfer through five levels

On each type keep all of $S\le5$. In the discarded tail the
preserving cohomology in degrees zero through three vanishes.
For degree three the preceding list ends at $S=5$. For degree two
the preceding list is `PREVIOUS[2]` of [five.py](../../normal/five.py) and ends at
$S=2$. For degrees one and zero use [normal.log](../../normal/normal.log). These
lists cover preceding first parts through thirteen, sufficient by
Pieri. Hence the quotient and the full complex have the same
cohomology in degrees zero through two, and full degree three
injects into the quotient. The lower three full groups vanish at
$9\le\lambda_1\le12$ by [one.md](../one.md), [five.md](../../normal/five.md) and the
degree-zero argument of [transport.md](../transport.md).

[Transfer](transfer/work.py) proceeds by elimination. At each preceding type take the preserving pivots in degree
three. In each incoming degree-three equation eliminate its pivot
coordinates first. The remaining rows act on the new preceding
cohomology columns and free columns from earlier weights. Their
contributions include every strict field of order $1+S-S'$ acting
on a preceding weight $S'<S$. In the next weight keep the
solutions of the preceding pivot equations as well as the
new cohomology columns. Omitting corrections to the pivot
coordinates changes the answer.

For this elimination [pieri.py](transfer/pieri.py) expresses each highest
tensor in a preceding highest factor and one ordered wave. The
choices of last-wave monomial are independent after imposing the
single divergence relation. Their number is checked against Pieri.
To project the action, couple the new strict wave with the
preceding factor first, solve the transition to that order of
coupling and check full column rank. The multiplicity matrices
in [extra.h](transfer/extra.h) use the highest minors on the transformed
flags. The columns added to the preserving matrix therefore
represent the same ordered-wave bracket as the direct test.
The retained column coordinates in `prepare` reconstruct all
prior states by a checked linear identity over the prime field.

The [number of columns](transfer/test3.log) after adding the new cohomology directions
and the number left after applying the equations are
$$
\begin{array}{c|r|r}
 S&\text{before}&\text{after}\\ \hline
 1&68&68\\
 2&3664&3664\\
 3&12408&11424\\
 4&12736&4576\\
 5&4632&2076
\end{array}
$$
These ranks come from the outgoing differential after including
the preserving incoming ranks. To see the bound, adjoin the
preserving pivots to all residual tests in weight order. A pivot
on an added column is a further independent row after elimination.
Earlier zero rows stay available as equations on the remaining
variables. Selecting columns from the preserving kernel and using
them as trials can only lower this rank, even if the trials do
not span cohomology. Each pivot count is a lower bound over the
rationals by the nonzero minor over $1009$.

### Incoming ranks

Write $C^j$ for the quotient cochains of degree $j$ in one highest
type, $d$ for the full differential and $d_0$ for its preserving part.
For the arrow $d^2$ out of degree two, the three vanishing lower groups give
$$
 \operatorname{rank}d^2
   =\dim C^2-\dim C^1+\dim C^0.
$$
Subtract from the expression its preserving rank, already included in the
table. The additional incoming rank is
$$
 \dim H^2(d_0)-\dim H^1(d_0)+\dim H^0(d_0).
$$
Only preceding weights $-2\le S\le2$ can contribute.
At each preceding type compute this alternating dimension as
the degree-two dimension minus the degree-one dimension plus
the degree-zero dimension minus the rank out of degree two.
At all 57 preceding types in this range the two ranks adjacent
to degree three sum to its dimension minus the known exact
degree-three multiplicity. This certifies the required rank out
of degree two. Multiply by the Pieri multiplicity of the last
wave. The sum over the 324 types is $1984$.

### The top layer

At $S=5$ all preceding degree-three cohomology is
$3(2,2,1)\oplus(3,1,1)$, with multiplicities proved above. Its
map into the quotient cohomology is injective. Indeed the
connecting homomorphism to weight six has injective first action
by the [cup test](../one.md). For $(2,2,1)$ the joint rank
is $7062$ with incoming ranks $222,1908$ on $9192$ columns.
For $(3,1,1)$ it is $7396$ with incoming ranks $390,2027$ on
$9813$ columns. The quadratic action is injective
on the last-wave component since $\lambda_1-\mu_1\ge6$ for
either preceding highest type. The image of a full class lies
in the kernel of this connecting homomorphism. Thus subtract
the top multiplicity, which sums to $56$ by Pieri.

For each type separately [transfer.tsv](transfer.tsv) records the bound. In total
$$
                 2076-1984-56=36.
$$
The nonzero upper bounds occur in only thirteen types, all at
$s\le8$. Four at $s=3,4$ go directly to the frame tests below.
Nine small direct tests in [direct.tsv](direct.tsv) eliminate the remaining
types except for at most one copy of $(10,-2,-3)$ at $s=5$.
All [81 independent comparisons](benchmarks.tsv) with ordinary quotients at
$S=3,4,5$ agree after the incoming correction. As a further
check the transfer through weight six for $\lambda_1=12$,
$6\le s\le8$, gives $37$ directions at $S=5$ and $32$ at
$S=6$, exactly the $32$ incoming directions.

## First action on the frozen fields

The frame is as in [one.md](../one.md), with three ordered labelled fields
in the last three positions. The preserving source has $w_1\ge9$,
so that $s+6\ge9$. There are no sources below $s=3$.
The two rows of the following table use all preserving cohomology
in the enlarged frame at each indicated weight.
$$
\begin{array}{c|c|c|c}
 s & q\text{ on input} & \text{columns} &
            \text{successive projected ranks}\\ \hline
 3 & 13,14,15 & 6,12,6 & 6,18,24\\
 4 & 13,14 & 12,12 & 9,21,21,24
\end{array}
$$
At $s=3$ the outputs have $q=12,13,14$ with first part at least
ten. At $s=4$ take first part eleven at the same three outputs,
then the additional output $(q,i,j)=(12,2,0)$ in zero-based
polarization indices. In both tests the projected action is
injective. Each target preserving rank is exact by adjacent
saturation, except that [frame.py](frame.py) computes the integer rank
$245$ on $248$ source directions at $(10,-3,-3)$ directly from
the ordinary monomial bracket. This suffices for descent to the
rationals. Even if a source rank rises over the rationals, joint
rank of the preserving equations and the first action modulo the
target image already excludes every source class.

The highest tests at $s=5$ leave only $(10,-2,-3)$ with
multiplicity at most $2028-500-1527=1$. If this multiplicity is one,
the corresponding torus weight has preserving ranks $950,4554$
on dimension $5505$, saturated modulo the prime. A representative
lifts over the integers localized at the prime. Lowering by both
simple roots spans all frame weights of that irreducible. They have
dimensions $2,4,2$ at $q=12,13,14$. The nine vectors from lowering
paths need not be independent. With first coordinate eleven, outputs
$q=11,14,12$ give ranks $2,4,8$. The target preserving ranks are
saturated by the adjacent arrows. Thus all eight possible directions
are excluded. At $s\ge6$ the highest tests alone have zero remainder.

## Replay

Use Python 3.11 or later with NumPy and python-flint, and a C++20
compiler. Start in this directory. The first command checks the
49 preceding multiplicities, the second verifies the [Euler
inputs](incoming.log), and the third checks all 324 bounds, the
nine direct rank pairs, the cup tests and the two frame primes.

~~~sh
python3 -Bu check_preceding.py --ranks
python3 -Bu incoming.py | diff - incoming.log
python3 -Bu certify.py --frames
~~~

Append `--low` to the last command to recompute all 281 lower
rank pairs and `--benchmarks` for the 81 additional comparisons.
For the complete transfer and the [six-level check](transfer/long3.log)
run the following commands with a shell that supports `pipefail`.

~~~sh
set -o pipefail
python3 -Bu transfer/work.py 3 5 | diff - transfer/test3.log
python3 -Bu transfer/work.py 3 6 12 6 8 | diff - transfer/long3.log
~~~

The transfer uses temporary files for all intermediate matrices.
