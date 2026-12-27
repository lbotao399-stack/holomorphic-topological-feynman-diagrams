# Nine constants with one nonvertical label

At $h+r=8$, the last tests of [transport.md](transport.md) have point tensor
$\Lambda^2 E^*$ and $i=h$, $a=5-h$ unfrozen labelled adjoints.
All these groups vanish. The proof uses strict ranks at first
part nine followed by the actual actions of both frozen waves.

## A cup projection at the last labelled wave

Use the filtration by weight $s$ before the last adjoint field
from [five.md](../normal/five.md). For a highest weight $\lambda$ the last
wave has order $m=|\lambda|+1-s$. The preserving cohomology is
the tensor product of preceding strict cohomology with $L_m^*$.
The first action is cup by a quadratic field coordinate and the
corresponding quadratic field acting on the last wave, summed
over dual bases.

Take a highest element in this tensor product and its lexicographically
largest nonzero preceding weight $\mu$. Each simple raising operator
on the preceding coefficient has to vanish there. Its raised output
could otherwise only be cancelled from a strictly higher preceding
weight. Thus the coefficient at $\mu$ takes values in the preceding
highest space. The term at preceding weight
$\nu=\mu+(2,0,-1)$ of the first action receives contributions only
from $\mu$. The added coordinate is the highest quadratic field
coordinate, dual to $(x^1)^2\partial_3$.

On the last wave, in the chart and notation of the degree-zero
argument of [transport.md](transport.md), the operation is
$$
             k_3\partial_t^2-2u^1\partial_t\partial_{u^3}.
$$
It is injective if $\lambda_1-\mu_1\ge2$. Indeed in the piece
of smallest $u^1$ degree only the first term contributes and
each coefficient has $t$ degree at least two. Hence the first
action is injective provided cup by this quadratic coordinate
is injective on every preceding highest space in question and
the displayed inequality holds for each.

Let $d_\mu,d_\nu$ be the strict differentials on the two highest
spaces in the same cochain degree. Write $U$ for the quadratic
cup. It induces an injection on cohomology if the joint matrix
$$
              \begin{pmatrix}d_\mu&0\\ U&d_\nu\end{pmatrix}
$$
has rank equal to the sum of the two column dimensions minus the
two incoming ranks. In fact a kernel pair then consists of an
incoming boundary on the first component, with its cup correction
and an arbitrary incoming boundary on the second. These pairs
already supply the full nullity because the quadratic coordinate
is closed. Rank lower bounds suffice for all three matrices.

For $h=4$ or $3$ the largest possible $s$ is $7$ or $5$
respectively. The verified preceding lists show the following
are all types at that level. The column counts are for the joint
matrix. Ranks use characteristic-zero lower bounds via $1009$.
$$
\begin{array}{c|c|r|rr|r}
 h&\mu&\text{columns}&\text{incoming at }\mu&\text{incoming at }\nu&
 \text{joint rank}\\ \hline
 4&(5,2,0)&406&34&60&312\\
 3&(2,2,1)&483&10&75&398\\
 3&(3,1,1)&528&18&86&424
\end{array}
$$
Each preceding cohomology multiplicity is exactly one,
$$
         136-34-101=1,\qquad48-10-37=1,\qquad82-18-63=1 .
$$
For the incoming ranks the preceding arrows have rank $2,0,0$
on targets of dimensions $36,10,18$. For the outgoing ranks
[point-exact.py](point-exact.py) selects highest polynomial columns and independent
wave evaluations on the target by nonzero minors at $1009$.
The selected columns and rows are bases over the rationals by
the independent character dimensions. The script evaluates the
bracket with ordinary integer coefficients and calculates rational
ranks on these rectangular matrices.

In a quotient through $S=7$ or $5$ respectively, the top-level
cohomology injects into the quotient cohomology. Indeed its
connecting map to the next weight is the injective first action
just calculated. A full class has zero connecting image.
Thus one can subtract the entire top multiplicity from an upper
bound in this quotient. On each $\lambda$ the multiplicity is
obtained by the Pieri product with $L_m^*$.
We use this subtraction only where it removes the whole quotient
upper bound. For instance $(9,1,0)$ at $h=4$ has two possible
classes at $S=7$ and only one top copy. The calculation goes to
$S=8$ there and gives $4290-1287-3003=0$.

## Strict ranks at first part nine

The list [first9.tsv](first9.tsv) contains the cutoffs and ranks for every
candidate from the preceding lists, with $a=5-h$. The sums are
$$
\begin{array}{c|r|r|r|r|r|r}
 h&\text{types}&\text{middle}&\text{incoming}&\text{outgoing}
     &\text{top removed}&\text{remaining}\\ \hline
 1&26&46464&7353&39111&0&0\\
 2&42&83930&20308&63622&0&0\\
 3&60&90371&26914&63447&8&2\\
 4&67&78034&25397&52614&22&1
\end{array}
$$
The two copies in degree three have weight $(9,-2,-3)$.
The successive dimensions and ranks there are
$0,0,21,19,25,6$, read as dimension then rank at each step.
Thus both copies are genuine. The degree-four copy has weight
$(9,0,-4)$ and rational pairing $7$ in [witness.log](witness.log).
At degree four and $|\lambda|\ge9$ all quotient cutoffs are at
most $|\lambda|-1$. Whenever the top test is used, it maps
a last order at least three to an order at least two. The
vanishing therefore applies to Euler marking as well.

## Two frozen adjoint fields

Use the two-wave frame of [two-waves.md](../ten/two-waves.md) with determinant
exponent ten and a linear first row, since
$\Lambda^2 E^*=E\otimes\det(E)^{-1}$. For Taylor orders
$p,q$ of the frozen fields, the weight $s$ now includes **all**
unfrozen fields. The frame weight at polarization choices
$i,j$ is given by
$$
       p+q=31-s,\qquad
       w=(10,10,10)-(1,p,q)+e_i+e_j .
$$
The $e_i$ here are unit triples as in the original frame
calculation. We only use the enlargement to arbitrary frame
values for outgoing tests.

For $h=3$ the two active labelled fields remain in their last
two positions, with merges of a strict vector in zero-based
position $l$ into either labelled field using sign $(-1)^{l+1}$.
Only strict positions act on frozen waves. The only frame
columns occur at $s=4$, with two each at $q=13,14$.
Projecting the quadratic action to first coordinate at least ten
gives $18,24,18$ rows at output $q=12,13,14$ respectively.
The cumulative ranks are $2,4,4$. This excludes the whole row.

At $h=4$, include the earlier strict types
$(10,-2,-3),(11,-2,-3),(12,-2,-3)$ from [five.md](../normal/five.md).
The frame multiplicities are
$$
 \begin{array}{c|rrrrrr|r}
 &q=10&11&12&13&14&15&\text{total}\\ \hline
 s=5&0&1&3&5&3&1&13\\
 s=6&0&2&6&6&2&0&16\\
 s=7&2&6&8&6&2&0&24
 \end{array}
$$
The first action on $s=5$ has rank five. On each of its eight
kernel columns solve the preserving equation with right side the
quadratic action. Multiple input Taylor pairs can contribute to
the same output pair and are combined before solving. Project
the cubic action minus the quadratic action on this correction,
including all sixteen changes of correction from $s=6$.
Keeping first coordinates at least ten gives
$$
\begin{array}{c|rrrrr}
\text{output }q&9&10&11&12&13\\
\text{rows}&13&30&44&49&44\\
\text{rank on changes}&0&2&8&14&16\\
\text{joint rank}&0&4&14&22&24
\end{array}
$$
For the direct action on $s=7$, use the orbit of the highest
class $(12,-2,-3)$ under both simple lowering operators. These
classes span all weight spaces of the irreducible type.
Keeping output first coordinate eleven at $q=9,10,11$ gives
$8,17,22$ rows and cumulative ranks $2,8,16$. Only inputs at
$q=10,11,12$ contribute, together of dimension sixteen.
Exchanging the frozen fields gives the same injection on
$q=12,13,14$ since $p+q=24$. Hence all twenty-four columns
are excluded.

Both frame primes give the stated ranks. The rational witnesses
and adjacent ranks above and in [five.md](../normal/five.md) give the exact
preserving cohomology dimensions on each used input weight.
On the used output weights in the same cochain degree the same
comparison applies. No strict first part above thirteen can occur
because total unfrozen weight plus slot count is at most thirteen.
The verification in [two-waves.md](../ten/two-waves.md) therefore gives free
preserving kernels and images over the integers localized at the
prime. For the corrected test use the matrix of both equations
including arbitrary first corrections. The rank from corrections
alone is the preserving rank plus sixteen, already saturated
modulo the prime. Thus the full-rank test excludes a lift in
characteristic zero without requiring the modular correction to
lift on its own.

## Replay

From this directory use Python with python-flint and a C++20 compiler.

~~~sh
python3 -Bu one.py --frame
python3 -Bu one.py --rank
~~~

The second command recomputes all quotient ranks at $1009$.
Append `--degree 3`, for example, to replay only one degree.
The smaller default check verifies the complete candidate and
cutoff list and the cup, rational and adjacent-rank certificates.
The computation uses the bracket and character code of
[five.py](../normal/five.py) and [five.cpp](../normal/five.cpp). The compact worker
transposes the profile basis selection and stores only the
nonzero echelon suffix with sixteen-bit residues.
