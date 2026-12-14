# First currents on the four- and five-spoke wheels

The [53 level-two five-spoke graphs](wheel_r25.json) give 2,544
additional responses. Every entry has three nonzero coefficients
and zero in the fourth column. The [dual evaluation](../../../../notes/reviews/2026-12-13-twistor-r25.md)
recovers all entries on the original edges.

The [eight initial tensors](wheels.json) use all sixteen oriented
edges and all three components of the historical input. Use the sign
and index conventions of the [prefix formula](README.md#prefix-moments).
The weights in each record specify the innermost axis, with zero for
the rational channel and positive weight for the corresponding odd
zeta value. Here are the numbers of nonzero rational coefficients
in each column. A dash means that the angular calculation has no
such column.

| Graph | Core | Sourced stars | 1 | $\zeta(3)$ | $\zeta(5)$ | $\zeta(7)$ |
|---:|:---:|---:|---:|---:|---:|---:|
|244|W4|2|48|48|48|–|
|250|W4|1|48|48|0|–|
|259|W4|1|48|48|0|–|
|263|W4|1|48|48|0|–|
|435|W5|3|48|48|48|48|
|536|W5|1|48|48|0|0|
|547|W5|1|48|48|0|0|
|551|W5|1|48|48|0|0|

For example, on graph 435 all 48 coefficients at weight seven
survive. On graph 536 all 96 entries of weights five and seven
cancel. This tests the actual coordinates of the direct angular
expansion, in addition to the [period-space bound](../transfer.md).
It requires no independence assumption on odd zeta values.

The [directional calculation](wheel_rank.md) also determines
sufficient original edges for every prescribed rational direction
and for arbitrary word length. See the [exceptional algebraic directions](../../../../notes/reviews/2026-12-13-wheel-rank.md).
A separate question asks for one set of labels across all 424
nonzero graphs of positive class. The [cut test](../../../../notes/reviews/2026-12-13-twistor-uniform.md)
gives necessary conditions over the two fields. The
[first fourteen cases](../../../../notes/reviews/2026-12-13-uniform-pencils.md)
distinguish the two conditions at graph 435.

Three [further tensors](prior.json) on 442, 454 and 484 have
[separate dual checks](../../../../notes/reviews/2026-12-13-twistor-r35.md).
Together with 435 they [rule out 25 of 27 candidates over the reals](../../../../notes/reviews/2026-12-13-nine-fields.md).
Only sets 24 and 26 survive these exclusions. Regenerate the
three records with the runner below using cases 442, 454 and 484.

## A smaller exact rule for the seven polynomials

The nonzero historical wheels here have six independent fractions.
A chain of three edges contributes two of them on a triangle.
The other nontrivial chains use intervals. In the prefix coordinates
the seven integrands have degree at most five per block and ten in
total. At a prime with a square root $h$ of 15 take the centroid
of the triangle with weight $9/80$ and the permutations of
$(a,a,1-2a)$ with $a=(6\pm h)/21$, weight $(155\pm h)/2400$
per point. The two prefix values here are $x,x+y$ at $(x,y,z)$.
[Direct substitution](split_rule.py) checks every monomial through
degree five. Use the three-point Gauss rule on each interval.

With one triangle there is a further saving. On the three triangle
orbits in the order centroid, plus, minus, let $e_i$ be the value of
$xy+yz+zx$. Give orbit $i$ total signed mass $e_{i+1}-e_{i+2}$
with cyclic indices, distributed uniformly, and call the mass per
node $\delta_i$. This signed rule kills $1,xy+yz+zx$ and hence
every quadratic by symmetry. On each interval give the midpoint
mass one and each outer node mass $-1/2$. The tensor of these five
signed rules can only contribute starting at degree
$3+4\cdot2=11$. Adding a multiple of it therefore preserves all
seven integrals. At the plus orbit with three noncentral interval
entries the signed weight is $-\delta_1/8$. Add the multiple
$$
 \frac{8}{\delta_1}\frac{155+h}{2400}
                   \left(\frac5{18}\right)^3\frac49 .
$$
This removes exactly $3\binom43 2^3=96$ nodes. The new sizes for
one, two and three triangles are respectively $471,441,343$,
down from $714,756,784$. With no triangle retain the 489-node
rule. The [independent interpolation proof](../../../../notes/reviews/2026-12-13-split-rule.md)
establishes minimality on the three triangle grids and checks all
303 wheel inputs on their original directed edges. Six initial
control graphs keep the earlier quadrature.

## Simultaneous contraction

For each nonzero prefix row and each cotree add one to each of
the five indicated powers as in the [tetrahedral calculation](README.md).
At denominator power nine merge a series pair $a,b$ to $a+b$ with
factor $\Gamma(a)\Gamma(b)/\Gamma(a+b)$. For a parallel pair
apply this rule to $9-a,9-b$ and complement the resulting power
again. In these reduced coordinates the two positive arguments
always sum to at most eight. On clearing $7!$ the factor is an
integer between one and $7!$ since the beta integral is at most one.

For $n$ remaining spokes use cyclic powers $s_i,r_i$ on spoke $i$
and the following rim edge. Start with $c_0=0$ and add
$2s_i+r_{i-1}+r_i-18$ at each step to get $c_i$, ending at zero.
Form the lists
$$
 c_i-r_i+1,\ c_i-r_i+3,\ \ldots,\ c_i+r_i-1 .
$$
Subtract the global minimum and halve. The
[angular formula](../../../nonSP/verify/full_ward/README.md#exact-reduction-to-one-univariate-rational-function)
leaves a factor $\prod_i (8-s_i)!(r_i-1)!$ and a period depending
only on the histogram of the resulting integers up to reflection.
The [integer implementation](histogram.cpp) checks that the sum of
rim powers exceeds nine and the occupied indices lie in $0,\ldots,7$.
Each list contributes at most one at each position, so base six
encodes all multiplicities without carries. Take the smaller code
of the two orientations. The complete integer factor is bounded
by $5040^{10}<2^{128}$ since there are $10-2n$ joins.

The [contraction](wheels.py) clears a common denominator over all
[histogram periods](../../twistor-wheel-periods/wheel_terms.py) in
one graph. Multiply the largest absolute integer entry of that table
by the largest absolute integer prefix coefficient, the number of
nonzero rows, and $5040^{10}$. The result bounds every integer
channel for every cotree. Encode the period columns in powers of
two with base strictly greater than twice this bound. Centered
remainders therefore recover the exact signed sums before applying
the cotree matrices. Restore the common denominators including one
$7!$ per join. The unweighted slot summed over the cotrees must give
the historical bare answer and the full current tensor must satisfy
conservation at each vertex in every channel.

These eight cases use 269,884 nonzero rows and 31,779,284
row and cotree pairs. The [second calculation](../../../../notes/reviews/2026-12-13-twistor-wheels.md)
uses 22,260 original determinant evaluations, changes the routing
and passes to the planar dual before a separate exact contraction.

## Replay

Run from this directory with the Python dependencies of the
[bare calculation](../README.md), a C++17 compiler and GMP.
Use an empty directory for a fresh reconstruction. The runner
preserves the prefix coefficients and intermediate prime checks
for resumption. The last command uses these same coefficients
with the independent integration.

~~~sh
set -eo pipefail
export OPENBLAS_NUM_THREADS=1
folder=$(mktemp -d)
cases="244 250 259 263 435 536 547 551"
python3 -B split_rule.py | cmp - split_rule.json
python3 -B wheel_run.py "$folder" $cases | cmp - wheels.json
python3 -B wheels.py "$folder" $cases | cmp - wheels.json
cd ../../../../notes/reviews
python3 -B 2026-12-13-split-rule.py | cmp - 2026-12-13-split-rule.json
python3 -B 2026-12-13-twistor-wheels.py "$folder" $cases | cmp - 2026-12-13-twistor-wheels.jsonl
~~~
