# Separate all-input four-loop and six-loop contact tables

At order six the [combined tensor](../tensor/README.md) is the sum
of two kinds of original graph integrals. We separate them in
[the coefficient table](resolve.json), retaining external alternation,
the defining trace and all original symmetry factors. Use the units
$\mu^3=(\epsilon\pi\nu)^3$ of that tensor.

* `signed_four_loop` gives the **entire** sum on the fifty four-loop
  graphs, with all one-second-order and two-first-order placements
  included at their physical weights.
* `bare_six_loop` gives the sum of the 4,420 bare six-loop graphs
  after subtracting $c_d$ from the differential column at
  $d=2,4,6$. The $d=0$ row includes the known $c_0=-1/720$.
  Thus all twenty previously fixed coordinates hold **separately**
  for the bare six-loop sum, with the stated new values.
  In particular this determines its complete paired-trace tensor.
  The three unknown scalar values are still required for the full
  single-trace answer.

Each of the two arrays uses power $d$ of $N$ as its row index and
the four columns $D,B,C,S$ of the
[matching convention](../tensor/README.md#1-how-to-read-the-answer).
Read each pair as rational part and multiplier of $\pi^2$.
Add the three unknowns to the indicated bare entries before using
the four columns. Both answers apply to arbitrary balanced
holomorphic momenta and arbitrary traceless matrices by trace
multilinearity. This is a result on the sums of integrals. In the
four-loop case the replay also constructs each of the 50 answers
separately, including the signed sum over all placements on that
graph.

## A square system with integer determinant

Write the four unknown coefficients for each rank as
$(\alpha_d,\beta_d,\gamma_d,\sigma_d)$. The
[graphwise color identities](../tensor/README.md#2-why-23-is-the-sharp-dimension-before-integration)
apply separately to both loop numbers, and to each of the fifty
graphs after summing its placements. They give
$$
 \sigma_0=0,\qquad \sigma_1=6\sigma_2,\qquad
 (\alpha_1,\beta_1,\gamma_1)=-(\alpha_0,\beta_0,\gamma_0).
$$
In detail, the sum of the three matching color coefficients on each
placement has zero constant term and first power six times its
second power. The sum of its first and zeroth powers is the same
for all three matchings. Multiplication by a common scalar
geometric kernel and signed relabelling preserve these assertions.
The three columns $D,B,C$ have zero matching sum, while $S$ has
the same value on all matchings. The color statements thus give
the displayed constraints because the four momentum columns at
one matching are independent. This leaves $6\cdot3+5=23$
coordinates.

The following rows apply to the four-loop contribution including
its physical vertex weights throughout. Their entries are the
values of the four basis columns at the test.

| Input | Matching | $D$ | $B$ | $C$ | $S$ |
|---|---:|---:|---:|---:|---:|
| Original cyclic | 2 | $64$ | $-88$ | $-152$ | $0$ |
| Antipodal | 2 | $2$ | $0$ | $0$ | $0$ |
| Minus Cartan derivative | 2 cyclic or 1 paired | $6$ | $-12$ | $-12$ | $0$ |
| New symmetric | 1 | $126$ | $0$ | $-768$ | $768$ |
| New symmetric | Sum | $0$ | $0$ | $0$ | $2304$ |

The first row uses [the original cyclic input](../quadratic/README.md).
The second uses the same momentum list with opposite pairs as in
[the paired test](../paired/README.md), with the
[paired trace test](../paired-extra/double.md) for odd powers.
In both cases use the `combined` values **before** the determining
divisor 64 or 2. For the third row use the actual
[four-loop derivative](four.md). With $x=[01],y=[02],z=[12]$
the cyclic test has $(x,y,z)=(0,\delta,1)$, the paired test
$(\delta,0,1)$. In either matching the cycled squared coordinates
have second minus third coordinate $4\delta$ and all three
equal one at zero. The negative derivatives of $(X,Y,Z,T)$ of
the basis definition are $(-12,-8,-4,-4)$, yielding the third
row above.

For the final two tests the new ordered source is
$$
        ((1,0),(0,1),(1,-2),(-2,1)).
$$
It has $(x,y,z)=(1,-2,-1)$, hence $(U,V,W)=(0,4,16)$ and
$S=768$. For each of $d=2,3,4,5,6$ the sum row first gives
$2304\sigma_d$. For even $d$ use the first three tests to find
the three remaining coefficients. For $d=3,5$ use the antipodal
test, the derivative, and matching one on the new source after
subtracting $768\sigma_d$. Powers zero and one obey the stated
relations and the replay checks the redundant tests at power
one. In these independent coordinates the absolute determinant is
$$
        1536^4\,18432^2\,2304^5.
$$
Consequently the determination is exact even before combining
the rational and $\pi^2$ channels.

## Color and scalar replay of the new source

For an original placement the sum row uses each of the three
matching coefficients once. At even powers two opposite trace
words share a coefficient. Take the representative
$\operatorname{tr}(X_0 X_i X_m X_j)$ with $i<j$. Its reverse
is already part of the basis tensor, so there is no factor two.
At odd powers take the three distinct paired traces. For matching
one let $s=(01)(23)$. After a permutation $w$ the original partner
of slot zero is $w^{-1}s w(0)$, selecting the image partition
$01\mid23$.

The simultaneous swaps $(01)(23)$ of this source come from
exchanging the two coordinate axes. The permutation is even,
the matching of the second test is preserved, and the geometry
transforms by the sixth power of the determinant. Hence the
[calculation](resolve.py) takes the twelve assignments with
$w(0)$ even and doubles them. This halving is independent of any
automorphism of the graph. For each signed placement the integer
weights are $-(10+3N^2)$ or $-5N^2$ for the square or distinct
pair, respectively. A common denominator 20 restores the physical
couplings. In particular a power $N^{-1}$ from the scalar in the
inverse pairing is shifted to $N$ before collecting coordinates.
The program divides each integer weight vector by its positive
greatest common divisor, reinstating it after the checked
integer contractions.

For the scalar integrals the replay uses the [same degree and
convergence argument](../quadratic/README.md) at pole $15/2$.
All nonzero channels are checked against direct integration of
the simplex polynomial at the fixed nine resistances. The 2,996 checks of this kind leave
3,889,420 weighted scalar orbits summed over graphs and channels.
The `graphs` field stores rows of the form
$[\text{test},d,\text{number of scalar orbits},u,v]$ with value
$u+v\pi^2$ after including the automorphism and all vertex
factors. A missing row is zero. As a check, the [separate
matrix-label calculation](../../../../notes/reviews/2026-12-13-cartan-resolve.py)
uses the unreduced twenty-four assignments.

Subtract the four-loop coefficients once from the
combined coefficients. The local equation for the combined tensor
already includes all lower terms, so the subtraction introduces
no further theta, tree or six-loop terms. Run after obtaining
[four.json](four.json).

~~~sh
OPENBLAS_NUM_THREADS=1 python3 -B resolve.py | cmp - resolve.json
~~~

The optional `--scratch DIRECTORY` gives resumable per-graph files.
Use a separate fresh directory for each of the two programs.

## Rank after integration

There is also a lower bound from the actual integrated graphs.
Order the coordinates by increasing power $0,2,3,4,5,6$ and then
by $D,B,C,S$, omitting the forced zero for $S$ at power zero.
For each of graphs 0 through 22 take its row of 23 coefficients
after integration and summing all its weighted placements. Each entry
is a rational polynomial of degree at most one in $\pi^2$. The
constant coefficient of the determinant is nonzero. The replay
computes it modulo $1,000,000,007$, obtaining $764570552$ with
every denominator invertible. Since $\pi$ is transcendental,
the actual determinant is nonzero. Thus these physical graphs after
integration already attain the 23-dimensional bound in the formal
rank and trace space.

Over the rationals the rank of the same fifty integrated tensors
is **44**. To see the upper bound, separate the rational parts from
the multipliers of $\pi^2$. There are $2(23-4)=38$ coordinates
below power six. At power six only graphs
$0,3,12,16,23,35$ have any nonzero entries in the exact tables.
Those rows can add at most six dimensions. For the lower bound,
use the 23 rational parts, then the first 21 multipliers of $\pi^2$
in the same order. The submatrix of the first 44 rows and these
44 columns has determinant $827103215$ modulo the same prime.
Here linear independence of $1,\pi^2$ over the rationals suffices.

In particular, the rational span contains **every** choice below
power six with zero top row. Indeed the image in the eight top
coordinates has dimension exactly six, so its kernel saturates
the bound of 38. This allows separate arbitrary rational and
$\pi^2$ entries in all four columns at powers four and five.

### Fixed matrix sizes

At a fixed integer matrix size $N$, the dimensions of the span of
these integrated graph tensors over the real numbers are exactly
$$
 \begin{array}{c|cccc}
 N&1&2&3&\ge4\\ \hline
 \dim&0&4&7&8 .
 \end{array}
$$
All statements concern functions of arbitrary balanced momenta
and traceless matrices, with the physical placement weights at the
specified rank. Indeed the 23-dimensional span allows arbitrary
independent choices in all four columns at powers four and five.
They supply an arbitrary copy of the four momentum columns at each
of the two trace types upon specialization to any nonzero $N$.

Write $R_i$ for the sum of a cyclic word and its reverse with
label $i$ opposite zero, and $L_i$ for the paired trace with $i$
paired to zero. For $N\ge4$ the cyclic units $12,23,34,41$ and
the paired units $12,21,34,43$ (where $ij$ means $E_{ij}$)
and their permutations isolate each of the six traces. Each copy
has four independent momentum columns. At size three one has
$$
      \sum_i R_i=\sum_i L_i
$$
by polarizing $\operatorname{tr}(X^4)=(\operatorname{tr}X^2)^2/2$
for traceless three by three matrices. This identity follows by
multiplying the Cayley–Hamilton identity by $X$ and taking its trace.
The units $12,23,32,21$ give $R_2=L_3=1$ and zero elsewhere.
Permutations generate all six choices with unequal indices, of
rank five. Thus a linear dependence of the tensor columns must
have the same momentum polynomial on all three single-trace
matchings and its negative on the paired ones. Only the $S$
column does this since the other three have zero matching sum.
There is exactly one dependence at size three.

At size two, $AB+BA=\operatorname{tr}(AB)I$ for traceless $A,B$
by the polarized Cayley–Hamilton identity. Applied twice, this
gives $R_i=\sum_j L_j-2L_i$. The matrices
$E_{12},E_{21},H,H$ with $H=\operatorname{diag}(1,-1)$ isolate
$L_1$ with value two. Thus the three paired traces are independent
and the four paired momentum columns suffice. These matrix tests
are included in the replay. At size one the traceless input space
is zero.

The ranks in the table double when the physical coefficients of the
linear combinations are required to be rational. The lower bound
follows from free choice at powers four and five in the two periods.
For the upper bound the trace reductions and the four momentum
columns are rational, and every coefficient lies in
$\mathbb Q+\pi^2\mathbb Q$.

## The smallest simultaneous reconstruction

A set of integer matrix sizes determines the full formal tensor
by scalar evaluations precisely when it contains at least three
different sizes at least three. Here we allow arbitrary real linear
combinations of integrated graphs, with size-independent coefficients.
With at most two such sizes, even adjoining sizes one and two gives
at most $8+8+4=20$ dimensions by the preceding result.

For sufficiency consider a tensor vanishing at any three distinct
sizes at least three. Each of the three matching-sum-zero columns
has even part $a_0+a_2N^2+a_4N^4+a_6N^6$ and odd part
$N(-a_0+a_3N^2+a_5N^4)$. Both vanish separately there, including
at size three by its sole trace relation. Dividing the odd part
by $N$ gives a quadratic in $N^2$ with three roots. In particular
$a_0=0$ and the even part divided by $N^2$ vanishes identically
by the same argument. For the common column let $m,l$ be two
of the tested sizes at least four. The even and odd parts vanish
at both. Thus they are
$$
 \sigma_2N^2(1-N^2/m^2)(1-N^2/l^2),\qquad
 6\sigma_2N(1-N^2/m^2)(1-N^2/l^2)
$$
respectively. Their sum vanishes at the third size, even if it
is three. Hence $\sigma_2=0$.

In fact sizes $3,4,5$ suffice with **23 scalar evaluations**, the
minimum number for this space. Use each matrix list in the order
given, with the three ordered momentum inputs
$$
 ((1,0),(0,1),(a,a),(-1-a,-1-a)),\qquad a=1,2,3.
$$
Follow them by the new symmetric input above, except for the
second list at size three. Read $ij$ as the matrix unit $E_{ij}$.
The nonzero traces in the table are all one.

| Size | Matrix list | Traces | Evaluations |
|---|---|---|---:|
| 3 | $12,21,32,23$ | $R_2,L_1$ | 4 |
| 3 | $12,32,21,23$ | $R_1,L_2$ | 3 |
| 4 then 5 | $12,23,34,41$ | $R_2$ | 4 per size |
| 4 then 5 | $12,34,21,43$ | $L_2$ | 4 per size |

Indeed the three inputs depending on $a$ give zero on matching
one. On matching two they have $S=0$ and give
$$
 \begin{pmatrix}
 64&-88&-152\\
 792&-648&-1224\\
 4824&-2448&-4752
 \end{pmatrix}
$$
in columns $D,B,C$, with determinant $13271040$. Thus the first
three tests in each list determine the zero-sum columns. The new
input has $S=768$ and determines either the sum of common columns
at size three or each common column separately at four and five.
In order of increasing size, then matrix list, then input, the
integer matrix of the 23 evaluations on the independent coordinates
has determinant $-2^{186}3^{57}5^{20}7^7$. The replay verifies it
by direct substitution. This test also applies to the bare
six-loop tensor. It does not supply the three missing numerical
values for that tensor.
