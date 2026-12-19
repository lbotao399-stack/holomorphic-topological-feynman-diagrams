# Classifying the local obstruction

Let the classical interaction satisfy the classical master equation.
Use the [reduced integrated densities](README.md). The following
gives coefficient tests for a fixed interaction and a separate
test for the existence of a correction. No vanishing assumption
on the gauge algebra is required.

## Fixed action

At order $j$ sum the Wick contractions with loop order $n$ and
inserted interaction orders adding to $j-n$. For each surviving
species and jet profile take the ordinary polynomial coefficient
after applying one Euler derivative to the summed density. These
coefficients classify the reduced curvature without redundancy
from integration by parts in the following sense. Two densities
have identical arrays exactly when their difference is scalar or
a sum of total derivatives. The proof is the homogeneous Euler
identity in [the converse](README.md). In particular an array
is zero exactly when that coefficient of the reduced curvature
is zero. Equivalently for positive field degree, polarize the
letters with independent plane waves of momenta $p_i$ and impose
zero total momentum. A total derivative has a factor of the total
momentum. Conversely, polynomial division eliminating the last
momentum expresses every polynomial vanishing on that linear
subspace in the ideal of the total momentum components. Projecting
back with the graded permutations preserves the ideal.

For each graph term with $k_n+1=(D-1)n+2$ vertices denote the
field degree of vertex $v$ by $p_v$ and its derivative counts by
$d_v^i$ in the $H$ holomorphic directions. The following selection
rules hold before summing different graphs.

* At $T\ge2$ only $n=0$ survives. At $T=1$ only even $n$ survive.
  These statements constrain loops, including for quantum vertices.
* The output field degree and the derivative counts are respectively

$$
\sum_{\substack{v\in V\\\mathrm{vertices}}}p_v-2(Dn+1),
\qquad
n+\sum_{\substack{v\in V\\\mathrm{vertices}}}d_v^i .
$$

Each line removes two letters. A derivative on a removed letter
returns as one power of its current, and the holomorphic wedge
supplies another $n$ powers in each direction. The real Pfaffian
has no holomorphic degree.

* For $n>0$ and $H>0$ at least $H+1$ distinct vertices must retain
  a field. Indeed every edge current belongs to the span of
  the surviving vertex momenta, whose sum is zero. If that span
  has dimension below $H$, the $H$ current one-forms of any one
  cycle are linearly dependent, even in the presence of a current
  word.
* If each contracted pair of letters has total additive weight one,
  and every letter has nonnegative weight, a term can survive only
  if the total weight of the vertices is at least $Dn+1$.
  In particular when every vertex has weight at most one, the
  output weight is at most $1-n$. A rooted operator of weight
  $w$ instead has output weight at most $w-n$. A marked product
  of inputs of weights $w_1,w_2$ has physical output weight at
  most $w_1+w_2-n$, since it has $(D-1)n$ interaction entries
  and $Dn$ physical contractions.

Thus the tests run on a finite set at each fixed order for finitely
many species and polynomial vertices. Their entries are periods.
Identities of the periods themselves can require further analysis.

## Existence of a correction

Suppose the lower orders have been solved and let $F$ be the
current coefficient before adding an order-$j$ vertex. By the
[integrated curvature identity](README.md), $Q_0 F=0$ and the
space of corrections is exactly

$$
\{\mathcal I_j: Q_0\mathcal I_j=-F\}
$$

in the integrated quotient. If nonempty it is a translate of
$\ker Q_0$ and the freedom modulo infinitesimal changes of variables
is the corresponding cohomology. In particular different choices
at one order may change the next obstruction.

For a classical interaction homogeneous of field degree $p$ and
derivative counts $d^i$, this test is a finite linear system at
each step, **even allowing inhomogeneous local corrections**.
Indeed $Q_0$ shifts the field degree by $p-2$ and each derivative
count by $d^i$. Distinct input blocks therefore go to distinct
output blocks. Only the translates of the finitely many occupied
blocks of $F$ need be used for solvability. Construct each matrix
by applying the tree bracket to the monomials in that block and
polarizing at zero total momentum. The augmented rank equals
the ordinary rank exactly when the obstruction vanishes.

For a homogeneous classical vertex alone the $n$-loop output has
field degree $2p-2+n((D-1)p-2D)$ and derivative counts
$2d^i+n(1+(D-1)d^i)$. Hence a correction in the matching block has

$$
p+n((D-1)p-2D)\quad\text{fields},\qquad
d^i+n(1+(D-1)d^i)\quad\text{derivatives in direction }i .
$$

Inserting corrections of these degrees preserves the formulas at
each later total order, by addition of the shifts. No restriction
to this branch is needed for the fixed-step matrix test. Other
branches can use closed additions of different degrees. For an
inhomogeneous classical interaction the Euler test and the
cohomological criterion still apply. The finite block argument
for arbitrary corrections requires the stated homogeneity.
