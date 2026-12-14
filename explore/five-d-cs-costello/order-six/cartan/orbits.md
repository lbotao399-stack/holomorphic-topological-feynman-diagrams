# Integrand ranks after all changes of length labels

Take the six rank tests of [the trivalent formula](shift.md#formula)
in order $0,3,5,2,4,6$. Restore the known rows before choosing
any shifts. Use the [triangle reduction](star.md) to set aside
the 694 terms with a triangle. The other 599 placements include
one which dropped out for the specific shifts in that calculation.
For each unmarked cubic core perform the [three mark integrals](core.md)
and **average the result over its full automorphism group**, acting
on the 15 positive lengths.

**Theorem.** As functions of these lengths, the averaged densities
obey exactly the following constant linear relations over the reals.
A subscript is a rank power. Each $F_i$ is the *whole* sum on that
core, including the signed weights of every surviving placement.

| Core | All relations, given by generators | Rank | Rank of $0,3,5$ |
|---|---|---:|---:|
| 51, 53, 56, 59, 64 (planar) | none | 6 | 3 |
| 49, 50, 52, 54, 57, 58, 61, 62 | $F_5=F_6=0$ | 4 | 2 |
| 65 (Petersen) | $F_5=F_6=5F_0+6F_3=0$ | 3 | 1 |

Consequently the cost on these cores is **exactly 33** even allowing
all length relabellings by graph automorphisms and arbitrary constant
shifts by known tests. This counts independent functions on separate
domains. It does not assert linear independence of their integrals.
It applies before further length integrations.

## Which operations this rules out

On each core use the positive projective length measure of
[the position formula](core.md#the-scalar-densities). Its absolute
Jacobian under any coordinate permutation is one, for example on
the affine simplex with sum of lengths one. The sign of the oriented
form has already been included in the scalar density. There is no
alternating sign in the averaging. Thus the integrals of the averaged
densities equal the original integrals.

Allow each placement its own linear combination of length
permutations by graph automorphisms with coefficients adding to one.
One may even use different such combinations for different tests.
A final common group average sends each rearranged term back to its
uniform average. It follows by linearity that **no such rearrangement
can have smaller rank** than uniform averaging. This argument needs
no assertion about which placements have identical stabilizers.

For a core of full rank $u$ and known rank $v$, adding the three
unknown rows to the known ones must increase rank by $u-v$. Shifting
any unknown row by known rows cannot change this increase. By the
table the increase is three on each planar core and two on each
nonplanar core. On a nonplanar core $F_6$ vanishes, and $F_2,F_4$
are independent even modulo the known rows. Hence the original
choice of [shifts](star.md) attains the lower bound
$$
 5\cdot3+9\cdot2=33 .
$$
This remains true if shifts are formally allowed to depend on the
core in the minimization. To use them in an actual equation one
would additionally need the corresponding integrated identities.

There is a consequence for one scalar output. A nonzero combination
of $c_2,c_4,c_6$ requires all fourteen cores if either of its
coefficients of $c_2,c_4$ is nonzero. A multiple of $c_6$ alone
requires exactly the five planar cores. This statement has the same
scope of allowed operations. One can take all shifts zero to see
attainability.

## Upper bounds from the velocities

For each of the 599 placements take the matrix of the six input
velocities after the [cut and parallel-column identities](soft.md).
Stack these matrices over the placements on a core, keeping the six
test columns. These operations discard only directions whose density
vanishes identically. Each remaining entry of each test acts
linearly on a common list of forms. Thus each dependency on the
stacked columns is a dependency on the corresponding six densities,
before as well as after the fraction integrals. The integer tests
give zero in columns five and six (by **power**, in positions three
and six of the displayed ordering) on all nine nonplanar cores.
On the Petersen core they also give the rowwise relation
$5W_0+6W_3=0$, where $W_i$ is the surviving velocity of power $i$.
These are exact integer equalities.

## Lower bounds on the group averages

Use the prime $1000000007$ and the [four-node rule](../../../../notes/reviews/2026-12-13-cartan-core.md)
in each of the three marks. Each of the six velocities has the
same degree bound as the original shifted velocities. The resulting
values are reductions of exact rational integrals over the fractions.
The modular quadrature nodes need not lie in the real integration
interval. Only their seven moment identities per direction are used.

For each setting the determinant of the six-cycle metric is invariant
under relabelling because the automorphism changes the integral cycle
basis by a unimodular matrix. Duplicating a column along a subdivided
chain does not change the metric when its two lengths sum to the
original length. One may therefore remove the common inverse square
root of this determinant on the entire orbit. Multiply also by the
number of distinct settings in the orbit to replace the average by a
sum. These two nonzero row factors preserve rank.

For each core take the seeds $s=1,\ldots,u$, using the claimed rank
in the table. In the [edge order](../census/receipt_10.json) numbered
from zero, start with the fifteen positive integers
$$
 T_k=1+\big((37s+521k+41k^2)(13s+1283k+1)\bmod 10007\big).
$$
If the automorphism order is greater than sixteen, first make this
setting constant on edge orbits under the stabilizer of edge $s$,
using the value at the smallest edge index of each orbit. This
reduces the evaluation cost. Then sum over **all distinct images**
of the setting under the full group.

[The replay](orbits.py) uses the original six velocity rows, the
unshifted divisor and the 15-length evaluator from the four-node
calculation. It checks every modular division. The resulting
[matrices](orbits.json) take all six columns on the planar cores,
columns $0,3,2,4$ on the next eight, and $0,2,4$ on the Petersen
core. Every one of these square minors is nonzero. There are
13,388 placement and length evaluations before the 64 fraction nodes.
A nonzero reduction proves nonvanishing of the corresponding rational
minor, which gives the real lower bound after restoring the row
factors.

Run here to reproduce the full receipt. Positional arguments may
restrict the output to specified core numbers.

~~~sh
OPENBLAS_NUM_THREADS=1 python3 -B orbits.py | cmp - orbits.json
~~~
