# Explicit polarization tests for the fourth Ward equation

Take $Z=R_4-QC$ with $C$ in the [strict relative complex](../STRONG.md)
at unit coupling. It has twelve inputs, weight 35, odd vector count
and the ten Ward identities. Closedness is needed for the [soft
reduction](../soft/). The linear algebra below uses only the Ward
identities.

* At a fixed generic balanced list of $m$ hard momenta we exhibit
  $2^{3m-11}$ independent tests in either parity. This realizes the
  [sharp abstract dimension](../../third-order/constant-forms/endpoint.md#operators)
  by evaluations on decomposable tensors.
* After four soft insertions including a first jet of a form, the
  [six-position calculation](#six-prescribed-polarizations) reduces
  the full test to 68 polynomial identities with the soft arguments
  left multilinear. They use one choice of the first six hard
  polarizations per soft type, at generic rank five.

These are criteria for equality of strict symbols. Existence of an
eleven-input candidate satisfying the identities remains open.

## Test actions

At nonzero momentum $p_i$ use odd vectors $u\in\ker p_i$ and even
potentials $\alpha$ modulo $p_i$, the latter standing for
$p_i\wedge\alpha$. Number coordinates and positions from zero. On tests
the action of a constant two-form $f$ is
$$
 u\longmapsto -\iota_u f\pmod {p_i},
 \qquad \alpha\longmapsto(f\wedge p_i\wedge\alpha)^\sharp .
$$
The sign in the sum over positions is $(-1)$ to the number of preceding
vectors. The single-position anticommutator for $f,h$ is multiplication
by $[p_i\wedge f\wedge h]$. This follows by transposing the
[coefficient calculation](../../third-order/constant-forms/endpoint.md#operators).
The total actions on a balanced list therefore anticommute and square
to zero. A Ward functional kills their images.

Take independent $p_0,\ldots,p_3$ as $e^0,\ldots,e^3$ and complete to a
covector basis with dual vectors $e_j$. In the six-position test take
$e^4=p_4$. For the matrix calculations the volume is
$e^0\wedge\cdots\wedge e^4$. If the top product has coefficient
$c\ne0$ against the physical volume, only the potential-to-vector
block is multiplied by $c$. Conjugate the original action by
multiplication by $\sqrt{c}$ on vectors and 1 on potentials, then
multiply the whole action by $\sqrt{c}$. This gives the new action
and preserves all generation claims on homogeneous tests.

## A minimal frame at fixed hard momenta

Use these tests in order on the first four positions,
$$
 e_1+e_2,\qquad e_0+e_4,\qquad e^4,\qquad
 \alpha_3\in\{e^0,e^1,e^2,e^4\}.
$$
Allow arbitrary tests on the remaining $m-4$ hard positions. For
$m\ge5$ this gives $4\cdot8^{m-4}/2=2^{3m-11}$ components in each
parity. This is $33\,554\,432$ at twelve inputs, $4\,194\,304$ after
a single soft form and $8\,192$ at eight hard positions. These counts
hold **before** any use of permutations.

Here are the local certificates from [frame.py](frame.py). The form
$$
 f_0=-e^0\wedge e^2+e^1\wedge e^4-e^2\wedge e^4
$$
kills the first three prescribed tests. On the fourth position it
takes the four potentials to a basis of vectors with determinant 1.
For the other nine forms take the lexicographic wedges except
$e^2\wedge e^4$. Apply each to the first three tests separately,
retaining potential coordinates $(1,3,4)$ and $(0,2,3)$ at positions
0 and 1, then vector coordinates $(0,1,3)$ at position 2.
The resulting $9\times9$ matrix has determinant 1. Its inverse gives
three triples of forms. Each triple kills the two tests outside
its own position among the first three. At its designated position
the eight ordered subset words acting on the prescribed test have
determinant 1 in local basis order, vectors first, skipping the
momentum coordinate in both blocks. All of these are integer checks.

Filter the first three tensor factors by the sum of their local word
lengths. An operator assigned to one factor lowers length by one
on either of the other two. Indeed it anticommutes to the right up to
scalar contractions and kills the initial test there. At its own factor
it raises length by at most one. Now apply an optional $f_0$ first and
then any ordered subset of the nine total operators. At the top
filtration degree every operator of the subset must act at its
designated position. The first three factors thus give exactly the
three local word bases up to signs. Without $f_0$ the fourth factor
runs over the potential basis. With $f_0$ it gives the vector basis
modulo terms with a fourth potential, since $f_0$ can also act on the
trailing positions. This proves by triangularity that the full
$2^{10}$ words times the prescribed inputs give a basis.

All nonempty words lie in the sum of the ten images. Conversely that
sum lies in their span by total anticommutation and square zero. Thus
the empty words give independent coordinates for the Ward functional.
This proof applies with extra fixed spectators whenever the remaining
hard functional satisfies the Ward identities.

## Six prescribed polarizations

Use the [soft test](../soft/) with $a$ quadratic vectors $X_2$ and
$4-a$ linear forms $F_1$, $0\le a\le3$. Work in increasing $a$.
On a soft $F_1$ the test action gives a linear vector, killed by
strictness. On $X_2$ it gives a linear form and hence a test at the
preceding value of $a$. Once all preceding identities hold, the
remaining eight hard arguments obey the homogeneous Ward identities
with soft jets fixed. For only soft forms the same statement holds
directly, including the single insertion at eleven hard inputs.

On the first six hard positions take these rows in order,
$$
 \begin{pmatrix}
 0&2&3&5&7\\
 6&0&4&3&1\\
 3&-2&0&4&5\\
 1&2&3&0&4\\
 2&5&7&8&0\\
 0&3&5&1&6
 \end{pmatrix}.
$$
Read the initial rows as vectors in the dual basis, the final rows
as potentials in the covector basis. Use all ordered independent
first five momenta and let $p_5,p_6$ vary with $p_7$ fixed by balance.
Use the following numbers of vector and potential rows and allow
arbitrary polarizations of the indicated types on the last pair.

| $a$ | Vector rows | Potential rows | Last pair | Total forms $w$ | Identities |
|---:|---:|---:|:---:|---:|---:|
| 0 | 5 | 1 | $X,X$ | 5 | 10 |
| 0 | 5 | 1 | $F,F$ | 7 | 10 |
| 1 | 5 | 1 | $X,F$ | 5 | 16 |
| 2 | 4 | 2 | $X,F$ | 5 | 16 |
| 3 | 3 | 3 | $X,F$ | 5 | 16 |

The parity forces exactly these choices up to permutation. At a
fixed generic list include the first 256 permutations from the
calculation below of the six positions, always rebuilding the basis
from the first five in their new order. An overall Koszul sign does
not affect vanishing. Also include the reversed order of the trailing
pair when changing its type assignment. Each is furnished by the
same polynomial identity on a reordered list.

The claim is that these 256 six-position tensors generate the full
$8^6$-dimensional space under sums of actions on those six slots alone.
The total Ward identities then move one action at a time from these
positions to the last two. Vanishing on the chosen tensors, with all
trailing tests of the required parity, implies vanishing on the entire
list. Consequently all four soft types vanish, and the [insertion
theorem](../soft/) gives $Z=0$.

## The six-position rank certificate

The entries of the generators and the prescribed tensors are rational
functions on the chart of independent first five momenta, including
its reordered versions. It suffices to prove generation at one regular
point. Indeed full rank of a family of words is open by nonvanishing
of a minor. Use $p_i=e^i$ for $0\le i\le4$ and
$p_5=e^0+\cdots+e^4$. Every five are independent. The two remaining
hard momenta can always balance these six. No value of the physical
residual is inferred from this specialization.

Write $M$ for the sixfold tensor space, $P=\sum_{i=0}^5p_i=2p_5$.
The anticommutator pairing on the six-position sums is
$[P\wedge f\wedge h]$. Its radical is spanned by
$p_5\wedge e^j$, $1\le j\le4$, because the wedge pairing modulo $P$
is perfect. These four operators are independent in the direct sum
of the six local Clifford spaces. A two-form restricting to zero on
all six kernels would be divisible by five independent covectors.

Let $L$ be the product of the four radical actions applied in order
of increasing $j$. It has rank $8^6/2^4=16\,384$ and kernel equal to
the sum of their images. Indeed the nondegenerate direct sum of local
pairings gives dual operators with anticommutators $\delta_{ij}$
against the four operators. For one operator $r$ and its dual $s$,
$r^2=0$ and $rs+sr=1$ give the splitting
$M=\ker r\oplus s\ker r$. Each later operator preserves this
splitting, since it anticommutes with both. Repeat on $\ker r$,
preserved also by the later duals. The product acts injectively on
just the summand involving all four duals and kills every other
summand, each in an individual image.

Use the three actions $A_j$ of $e^1\wedge e^j$, $j=2,3,4$, and
the actions $B_j$ of the cyclic complements
$e^3\wedge e^4,e^4\wedge e^2,e^2\wedge e^3$ respectively. They
commute with $L$, and
$$
 A_i A_j+A_j A_i=B_i B_j+B_j B_i=0,\qquad
 A_i B_j+B_j A_i=2\delta_{ij}.
$$
Apply the splitting again to $L M$ with these three pairs. The
joint kernel of the $A_j$ there has dimension $16\,384/8=2\,048$,
and applying the eight subset words in the $B_j$ to that kernel
spans all of $L M$.

[The C++ replay](six.cpp) takes the lexicographically ordered
permutations numbered from zero and selects indices
$173k\bmod720$, $0\le k<256$. On each of the 256 tensors apply $L$
and then choose independently for each $j=2,3,4$ one of
$$
 A_j,\qquad B_j A_j-2=-A_j B_j.
$$
The resulting $256\cdot8$ vectors all belong to the indicated
joint kernel. Read just the coordinates indexed by
$$
 \{2,4\}\times\{0,5\}\times\{3\}\times\{0,\ldots,7\}^3 .
$$
Here each coordinate runs over four vectors then four potentials,
skipping the momentum index for positions 0 through 4. At position 5
the bases are $e_j-e_0$ and $e^j$ for $1\le j\le4$. Exact elimination
modulo 251 gives [the ranks](six.log)

| Potential rows | 64 permutations | 128 | 192 | 256 |
|---:|---:|---:|---:|---:|
| 1 | 512 | 1024 | 1536 | 2048 |
| 2 | 512 | 1024 | 1536 | 2048 |
| 3 | 512 | 1024 | 1536 | 2048 |

The matrices before reduction are integral in these bases. The
nonzero determinants modulo 251 imply full rank over the rationals.
The selected coordinate projection need only witness independence.

For the generated submodule $N\subset M$ the rank gives $LN=LM$,
by applying the $B_j$ words. Thus $N+\ker L=M$. On $M/N$ the
radical images span the quotient, since their sum is the image
of $\ker L$. Iterating five times gives zero because every word in
five radical actions is zero. This proves $N=M$. It also shows why
256 permutations are optimal for this generation statement. Any
six-position generator has at most $2^{10}$ ordered subset words
by the anticommutator rules, and $8^6/2^{10}=256$.

## Polynomial counts and degree bounds

At a fixed generic balanced list of eight hard momenta, each of the
256 initial choices requires 32 trailing tests of prescribed total
parity, giving $8\,192$ per fixed soft tuple. At a **variable** list
take the trailing bases of potentials $e^j$ and vectors
$p_i(e_0)e_j-p_i(e_j)e_0$, $1\le j\le4$, for $i=6,7$ on
$p_i(e_0)\ne0$. A pair of like types needs $\binom{5}{2}=10$
polynomial identities. A mixed pair needs $4\cdot4=16$. Sorting
the basis indices of like types or exchanging two positions changes
the **whole momentum arguments**, even if one momentum was eliminated
by balance. This saves no tests at a fixed list.

With derivatives counted on potentials the weight equation is
$2d-24-w=35$. Each lowest soft jet consumes two derivatives, as does
each of the first five hard positions at minimum. Keeping the first
five fixed, imposing balance on $p_7$ and including the $v$ vector
polarizations of the trailing pair, the degree in $p_5,p_6$ is at most
$$
 (59+w)/2-8-10+v .
$$
This gives 16 for the vector pair, 15 for the potential pair and
15 for mixed pairs. The polarizations in the six initial rows use
only the fixed first five momenta. As in the [soft test](../soft/),
one soft form can be fixed to $z_1\,dz_1\wedge dz_2$ when testing
all hard frames. The identities are still multilinear in the
remaining soft arguments. The [cutoff comparison](../soft/#insertion-and-simultaneous-cutoffs)
supplies detection of the balanced symbol from generic lists.

For the minimal frame with $12-m$ soft forms, use the same trailing
bases after the first four positions. If $v$ of the $m-4$ trailing
positions are vectors and $b=m-4-v$ potentials, there are
$4\binom{v+3}{3}\binom{b+3}{3}$ identities with degree at most
$(59+w)/2-2(12-m)-8+v$ in the remaining momenta. Here $v$ is odd and
$w=10-v$. See [frame.log](frame.log) for the individual counts.

## Replay

Run here with Python 3.10 or later, SymPy and GCC or Clang with C++17.
OpenMP is optional. The matrix actions accumulate at most
$4\cdot6\cdot4$ signed terms of magnitude at most 250 per coordinate,
within signed 16 bits. Elimination multiplies promoted integers
before reducing modulo 251.

~~~sh
python3 -IB frame.py | cmp - frame.log
c++ -std=c++17 -O3 six.cpp -o /tmp/ward-six
/tmp/ward-six | cmp - six.log
~~~
