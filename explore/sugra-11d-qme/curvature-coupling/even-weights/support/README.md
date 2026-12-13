# Relative calculation at the vertex of the decomposable cone

At principal weight fifteen, the entire relative row
$T^{\bullet,\mathrm{rel}}_{15}$ of
[the cone argument](../cone.md) is acyclic. In particular the calculation
allows linear-vector slots in the **absolute** problem. The first two
differentials in the filtration there are the linear Lie algebra
differential and this relative differential. Vanishing on the second
cohomology page leaves no classes on which the curvature term could act.

The ranks below are for the incoming maps in ordinary relative degree
$q$, including negative degrees of the coefficients.

| $q$ | Dimension | Incoming | Outgoing |
|---:|---:|---:|---:|
| $-7$ | 2 | 0 | 2 |
| $-6$ | 9 | 2 | 7 |
| $-5$ | 23 | 7 | 16 |
| $-4$ | 56 | 16 | 40 |
| $-3$ | 123 | 40 | 83 |
| $-2$ | 198 | 83 | 115 |
| $-1$ | 259 | 115 | 144 |
| $0$ | 293 | 144 | 149 |
| $1$ | 250 | 149 | 101 |
| $2$ | 148 | 101 | 47 |
| $3$ | 64 | 47 | 17 |
| $4$ | 20 | 17 | 3 |
| $5$ | 3 | 3 | 0 |

## Exhausting the cochains

In coefficient degree $-5-b$ the multiplicity module is $R_b^\vee$.
There are $m=q+5+b$ positive letters, each costing at least two
in degree $q+15$. Thus $-15\le q\le5$. Enumerate every partition of
$q+15$ with parts at least two and $b=m-q-5\ge0$. A part $2j-1$
means an odd vector $X_j$, a part $2j$ an even two-form $F_j$.

Reverse all torus weights so that each lower index contributes the
standard representation $V$. Then
$$
 X_j=\operatorname{Sym}^j V\otimes V^\vee-\operatorname{Sym}^{j-1}V,
 \qquad
 F_j=\operatorname{Sym}^{j+1}V\otimes V-\operatorname{Sym}^{j+2}V
$$
in the character ring. The first subtraction uses divergence. The
second uses the exterior derivative of homogeneous one-forms with
the exact one-forms as kernel. Take exterior powers of each vector
type and symmetric powers of each form type. Also $R_b$ has highest
weight $(b,b,0,0,0)$ and is irreducible. Indeed $F_{0,12}^b$ generates
this irreducible summand and the dimension from the Pfaffian
resolution is already its dimension
$\binom{b+4}{4}^2-\binom{b+5}{4}\binom{b+3}{4}$.

If $x$ is the number of odd vectors and $s$ the total lower minus
upper indices among the positive letters, take the multiplicity of
$$
 (b+h,b+h,h,h,h),\qquad h=(s-2b)/5=(7+q-x)/2 .
$$
This incorporates the dual coefficient on passing to $SL_5$ invariants.
[check.py](check.py) uses Newton's identities to multiply these
characters. In a power of order $n$, summing over $1\le j\le n$ removes
$j$ copies of that type and inserts its weights multiplied by $j$,
with sign $(-1)^{j-1}$ for an exterior power. Divide by $n$. For
the multiplicity, alternate the coefficient at the desired weight plus
$(4,3,2,1,0)$ minus its permuted shift, using the Weyl denominator.
This counts every type before restricting to the six jet types of
positive multiplicity. In particular all degrees below $-7$ vanish.

## Matrices on genuine invariants

[rank.cpp](rank.cpp) works over the prime field of order 104729, checking
primality by trial division. Every entry is an integral evaluation before
reduction. The following construction avoids any need to assume a randomly
sampled tensor spans all cochains.

Represent a coefficient in $R_b^\vee$ by a degree-$b$ polynomial in a
skew array $C$ of upper indices. Pair with a polynomial in $F_0$ by
substituting the corresponding partial derivatives for its entries and
evaluating at zero. Thus multiplying by $F_{0,ij}$ on the coefficient
row is exactly differentiation in $C^{ij}$ for $i<j$. Use two lists of
lower indices $a_1,\dots,a_b$ and $c_1,\dots,c_b$ to build the polynomial
$$
 \sum_{\pi\in S_b}\prod_{i=1}^b C^{a_i c_{\pi(i)}} .
$$
It annihilates the Pfaffian ideal. In the test against any four-index
alternation, the two indices in the first list are symmetric, giving
zero. This holds after all remaining derivatives as well. Complete the
contraction with $h$ five-index volume tensors and pair each upper
vector index with one of the remaining lower indices. The character
calculation gives $h\ge0$ on every surviving type. Fully alternate
the vector inputs and symmetrize the forms, with no factorials
divided out. Equivalently evaluate by substituting sums of independent
polarized jets and taking the coefficient of every polarization once.
The slot permutations within a Taylor type are the only ones compatible
with the assigned orders.

The tests use $C=e_1\wedge e_2$. If each occurrence of $1$ in one
list can be matched with $2$ in the other and conversely, the value
is $(-1)^u u!(b-u)!$, where $u$ counts $2$ in the first list.
All other configurations vanish. For differentiation in $C^{ij}$ choose
one $i$ in the first list and one $j$ in the second, use the same rule
on what remains, and subtract the exchanged choice. The program counts
these choices including their multiplicities. Positive jets are sparse
polynomial test fields. A vector monomial with nonzero divergence is
combined with another monomial having the same divergence up to a
known integer factor. Each two-form is the exterior derivative of a
polynomial one-form. The code restores Taylor derivative factorials
before contracting.

For the differential, take the vector test inputs first in positions
numbered from zero, followed by the forms. Insert each bracket at the
front of its type. For two vectors $i<j$ insert their ordinary commutator
with sign $(-1)^{i+j}$. For vector $i$ and a form insert its Lie
derivative with sign $(-1)^{i+1}$. For two forms insert the vector dual
to their wedge, with positive sign. These signs follow by moving the
chosen odd variables to the front in
$QX=-X\cdot\partial X+*(F\wedge F)/2$ and $QF=-\mathcal L_X F$.
The same rules with one constant two-form use the indicated derivative
in $C$. No pair of constant forms occurs in the relative differential.
Reordering the output vector slots back by Taylor type includes the
permutation sign. A contribution whose resulting positive type has
zero invariant dimension can be omitted.

The program chooses independent rows and columns on each type by
successive nonzero pivots. It computes the rank of the differential by
elimination on the matrix of **evaluations**. Solving with the point
evaluation matrices also checks that consecutive differentials compose
to zero. The modular ranks alone give lower bounds in characteristic
zero. Since successive bounds sum to the entire integer dimension at
each degree, and the relative maps square to zero by the linear-field
filtration, all bounds are sharp. Sampling chooses witnesses only.

For arithmetic sizes, each initial jet has at most four polynomial
monomials with coefficients of magnitude at most five. A bracket
uses at most sixteen pairs, each contributing at most eleven
differentiated terms of magnitude at most $4\cdot5^2$. A retained
Taylor factorial is at most $4!$. Even allowing both skew orders and
all derivative permutations gives fewer than $16\cdot11\cdot2\cdot4!$
entries per bracket. The recursive polarization sums over at most ten
slots and reduces each returned value modulo the prime. With each
factor bounded by $16\cdot11\cdot4\cdot5^2\cdot4!$, those sums fit in
signed 64 bits. The two lists of length at most five use three bits
per multiplicity.

## Replay

~~~sh
g++ -std=c++17 -O3 rank.cpp -o /tmp/relative-support
python -B check.py /tmp/relative-support | cmp - result.json
~~~

Without the executable argument, the Python program prints the full
nonempty profile table for standard input to the rank program.
[Receipt](result.json)
