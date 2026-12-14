# Lower bounds on the negative magnitudes of merged graphs

Consider one of the [merged graphs](mesh_total.md). Write $e$ for
its number of interior edges. Order the $m=e+6$ edges by listing
the interior edges in lexicographic order, then the six ground
edges in increasing vertex order. A packed exponent $j_i$ already
includes the two extra powers of each ground variable. The powers
of the positive monomial integral in [the Riesz formula](riesz_mesh.md)
are $a_i=j_i+1$. Thus $1\le a_i\le7$, $\sum_i a_i=45$.
Write $q=15/2$ and $U$ for the grounded determinant.

We bound the sum of magnitudes over **negative** coefficients
from below. Subtract it from an upper bound over positive
coefficients to obtain an upper bound on the signed sum.
Both signs carry the common normalization $1/(512\pi^3)$.

## Negative part

Use the [product beta lower bound](beta_mesh.md) with a sequence
of integer proposals $c$. Put $D=U(c)$ and $D_i=\partial_i U(c)$.
For each edge $D>D_i c_i>0$ because the edge belongs to some
trees and is absent from others. Fixing the other variables, the
value maximizing $t^{a_i}/(D-D_i c_i+tD_i)^q$ is
$$
            t_i^*=\frac{2a_i(D-D_i c_i)}{(15-2a_i)D_i}.
$$
Start at $c_i=\lfloor 1024a_i/(15-2a_i)\rfloor$. Propose each
successive vector by forming
$$
 b_i=3\lfloor256t_i^*\rfloor+256c_i,\qquad
 c'_i=\max\left(1,\left\lfloor
       \frac{8192 b_i+\lfloor\max_j b_j/2\rfloor}{\max_j b_j}
                  \right\rfloor\right).
$$
Keep the best of the initial vector and eight updates. Every
positive proposal is valid separately.

The [integer code](beta_merge.cpp) evaluates the determinant
by column subsets. On a subset $S$ store the minor of its first
$|S|$ rows and those columns, with empty minor one. For each new
column $j$ multiply by the entry of the next row and the sign
$(-1)^{|\{k\in S:k>j\}|}$ and add to the enlarged subset.
Run the same recurrence in reverse, starting at the full set
with value one. Multiplying the signed reverse value of
$S\cup\{j\}$ by the forward value of $S$ gives the contribution
to the derivative in that entry. Derivatives in conductances use
two diagonal entries and minus twice the off-diagonal entry,
or just a single diagonal for a ground edge. The program checks
the reverse determinant and $\sum c_i D_i=6D$ at every update.

Each matrix entry has modulus at most $6\cdot8192<2^{16}$.
Forward and reverse partial sums are bounded by
$6!\cdot2^{96}$. Each derivative entry is bounded by
$6!\cdot2^{80}$, by expanding into permutation terms with
one entry deleted. Thus the derivative combinations, degree
test and the numerators and denominators above fit signed
128-bit integers. Also $D/D_i$ is the reciprocal of the
effective resistance of the edge, bounded by the conductance
sum at one endpoint by the unit voltage principle. Therefore
$256 t_i^*<256\cdot14\cdot6\cdot8192<10^9$.

The [tables](beta_merge.py) use base-two logarithms in units
$2^{-16}$. In (1) of the product beta estimate round each
logarithm of a beta factor including the powers of $d_i,1-d_i$
down, likewise the logarithm of $1/\sqrt{2\pi\exp(1)}$.
Round $1/V_i$ down in units $2^{-30}$ by 160-bit Arb.
The sum in integer units is at least $2^{30}$. Apply a lower
logarithm, subtract 30 and halve, rounding down. Take the lower
logarithms of the integer conductances and an upper logarithm of
the determinant using the [directed tables](holder.py).
Multiply by $a_i$ and $-q$ respectively, rounding down.
These operations give a lower logarithm of each integral.

## From log bounds to the integral

Let $N=2^{16}$ and let the integer $v$ returned by the
calculation be $kN+j$ with $0\le j<N$. The
initial comparison value $-1000N$ is strictly smaller than
the first trial. Indeed the seven beta logarithms are all positive
in the directed table, the common density logarithm is greater
than $-3N$, all $c_i\ge 1$, and the determinant is below
$6!\cdot 2^{96}<2^{106}$. Its logarithm rounded up by the table
is at most $106N$.

The directed power table in [holder.py](holder.py) supplies
$P_j\ge 2^{48+j/N}$. Define
$$
 p_0=2^{48},\qquad p_j=\left\lfloor\frac{2^{97}}{P_{N-j}}\right\rfloor
 \quad (0<j<N).
$$
These are lower bounds for the same powers. Multiply $p_j$
by $2^{k+64}$ and round down to an integer. This gives a
lower bound on $2^{112}$ times the positive integral. The
code checks that left shifts are below 78 bits and returns
zero for right shifts of at least 64 bits. Each term is
multiplied by the absolute integer coefficient and checked
against the remaining space in an unsigned 128-bit accumulator.
Summation over blocks of input rows gives the same integer
as summing over the whole stream. Finally multiply the integer
by $10^{20}/(2^{112}\cdot512\pi^3)$ with 160-bit Arb and
round down.

The [program](beta_merge.py) uses the six compressed merged
polynomials. It checks the hashes of the uncompressed bytes
and the counts against [the merger](mesh_total.json). Append
`--only 5` to run just that graph. All operations after
preparing the initial tables and before rounding the final
sums are integral.

~~~sh
python3 -B beta_merge.py /tmp/merged | cmp - beta_merge.json
~~~

## Certified magnitudes

The last column is a lower bound on the absolute contribution
of just the negative terms of each merged polynomial. It includes
the common factor $1/(512\pi^3)$.

| Network | Negative coefficients | Lower bound in units of $10^{-20}$ |
|---:|---:|---:|
| 0 | 5,488,954 | 2700902086513 |
| 1 | 2,039,461 | 570065085995 |
| 2 | 9,032,963 | 3182113425951 |
| 3 | 6,599,132 | 693753104298 |
| 4 | 18,486,735 | 1955796629022 |
| 5 | 6,338,929 | 167234015704 |

No term rounded to zero in the [receipt](beta_merge.json).
Summing all 47,986,174 estimates before the final conversion
gives a lower bound on the negative magnitude of
$$
       \frac{7641039984207564042326387597328}{2^{112}\cdot512\pi^3}.
$$
This can be subtracted directly from the
[positive contribution bound](mesh_sign.md) on the same 52 disks.
