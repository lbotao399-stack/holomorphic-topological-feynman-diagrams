# Exact factorial numerators for the remaining 32 elementary disks

Start with the [52 supported irreducible disks](signs.md). Fourteen
are positive before integration and 23 change sign. Five of the
changing periods have strictly negative integral by the
[three paired spokes](signed64.md), [two repeated rows](signed1095.md)
and [pentagon](signed1196.md) calculations. This leaves 32 possible
positive contributions. We compute **every coefficient** of the
[factorial transform](factorial.md) on all 32 disks. In particular,
no sign tests at a finite set of lengths are used to discard terms.

Use the normalization
$$
 T=\frac1{512\pi^3}\int
       \frac{\prod_i r_i^2\ \mathcal F(D)}{(\det D)^{15/2}}
       \, d\Omega(r,H),\qquad
 D_{ii}=r_i+\sum_j H_{ij},\quad D_{ij}=-H_{ij}\quad(i\ne j).
$$
The six vertices have labels 3 through 8. The number $e$ of
interior edges is 9, 10 or 11. In $\mathcal F$ the $e$ variables
$H_{ij}$ and six diagonals are still independent. The terms after
substituting the row sums and collecting are individually integrable
by the [dilation argument](factorial.md#integrating-the-spoke-columns).
This permits the [monomial estimates](riesz_mesh.md).

Across the [32 entries](atlas.json), the support bounds give
82,745,111 candidates. The nine prime calculations check
878,542,848 values against the constructed coefficient vectors.
There are 17,372,094 nonzero lift coefficients, with minimum
$-566$ and maximum $748$. The factorial substitution leaves
12,794,142 terms before replacing the diagonal entries. At
$r_i=H_{ij}=1$ the sum of the 32 polynomial values is
$-24382894639578$, agreeing disk by disk with the independent
simplex calculation.

## Reconstruction

Write the independent diagonal entries as $d_i$. The lift
$\widehat P$ of (2) in the factorial calculation has 24 variables,
one per disk edge and one per diagonal. The edge variables are
the exterior spokes $B_{ij}$ with exterior endpoint $j$, and the
interior conductances $H_{ik}$. The independent matrix $M$ has
diagonal $d$ and off-diagonal $-H$. Write $v=M^{-1}B\mathbf1$.
For each candidate exponent vector, the sum of the edge exponents
at an interior vertex $i$ plus twice its diagonal exponent must be
$p_i=12-\deg(i)$. At the three exterior vertices, the incident
sums are respectively $5,7,6$ minus the corresponding numbers
of spokes. These are precisely the weight requirements from the
factorial calculation. The [enumerator](atlas.cpp) exhausts all
solutions in nonnegative integers by consuming both endpoint
weights for each edge, checking parity and assigning diagonal
exponents at the end. The degrees in $B$ and in $(d,H)$ are
$e$ and $27-e$, respectively.

Only 15 exponents need to be stored. Omit one spoke at each
exterior vertex and all six diagonals. The exterior sums recover
the three spokes and the interior sums recover the diagonals.
In evaluating the lift set the omitted variables to one.
This is injective on the candidate monomials.

For each prime $p$ take a generator $g$ of its multiplicative
group and a primitive root $w=g^{(p-1)/m}$ of order $m$.
The [replay](atlas.py) uses powers of two $m$ dividing $16384$.
For two integer vectors $a,b$ of length 15, evaluate the retained
variables at
$$
                X_j=w^{s a_j}g^{t b_j},
  \qquad 0\le s<m,\qquad 1\le t\le n .
$$
Group candidate exponents $u$ by $a^tu$ modulo $m$. The upper
limit $n$ is the largest group size rounded up to a multiple of
16. Choose $b$ by deterministic trials and check that $b^tu$
modulo $p-1$ takes distinct values within every group.
A trial with an undefined inverse or differing pivot requirements
in a batch can be discarded. All values used in the proof are
computed where the rational formula is defined.

At a grid point, form the 18 lengths $v_i B_{ij}$ and
$v_i v_k H_{ik}$. Use the same [oriented determinant](pentagon.py)
as in the earlier interpolation, including its division by the
section length and the disk orientation. Divide this integer
numerator modulo $p$ by $\prod_i v_i^{p_i}$. Inverse finite
Fourier transformation in $s$ gives, for each group separately,
$$
               y_t=\sum_u c_u z_u^t,\qquad z_u=g^{b^t u}.
$$
For a group of size $l$ the first $l$ rows have determinant
$\prod z_u$ times an ordinary Vandermonde determinant, nonzero
by the tests above. With $Q(X)=\prod_u(X-z_u)$, compute
$$
 c_u=\frac{1}{z_u Q'(z_u)}
  \sum_{k=0}^{l-1}y_{k+1}[X^k]\frac{Q(X)}{X-z_u}.
$$
Indeed evaluation of the quotient kills all other nodes.
At the first prime use the centered representatives as integer
candidates. Check the geometric sums for **all** rows including
the extra rows at every prime. The next argument makes this a
certificate over the integers.

## One coefficient bound for all 32 disks

In this argument restore all 24 independent variables. Give
the diagonals modulus one. At each vertex carrying spokes give
one spoke modulus one and every other spoke modulus $1/8$.
There are at most two spokes per vertex. Match the vertices
without spokes to distinct adjacent vertices with spokes.
The replay checks this by exhausting the possible injections.
On the matching edges give $H$ modulus $1/3$, on the others
$1/64$.

The maximum off-diagonal absolute row sum is at most
$1/3+4/64$. Hence $\|M^{-1}\|_\infty<2$ and the row norm bound
gives $|\det M|\le(1+1/9+4/64^2)^3<2$.
Every component of $v$, and also of each column of $M^{-1}B$,
is bounded by $3/2$ on the vertices with spokes and by $5/8$
on the others. Indeed iteration from zero using the diagonal
part is a contraction. The component bounds are preserved since
$$
 9/8+(5/8)/3+4(3/2)/64<3/2,\qquad
 (3/2)/3+4(3/2)/64<5/8.
$$
For $v$ alone the reverse triangle inequality bounds its modulus
below on the first set by
$7/8-(5/8)/3-4(3/2)/64>9/16$ and on the second set by
$(9/16)/3-4(3/2)/64=3/32>1/11$.
Thus each harmonic coordinate after division by $v_i$ has
modulus below 7.

In the [integer numerator](lift64.md#bounding-the-interpolation-space)
use a spoke of modulus one before normalization for the section.
Its length is then $v_i B_{ij}$. This section is allowed by the
radial determinant identity. Each of the eleven ordinary force
columns has Euclidean norm at most 28 by the two coordinate
differences and the two incidence entries. The motion column
has norm at most 6 by the spoke bounds. The normalized inverse
matrix is $\operatorname{diag}(v)^{-1}M^{-1}
\operatorname{diag}(v)^{-1}$, so each incidence pairing has
modulus at most $2\cdot2\cdot 11^2=484$ by the one-norm of the
first incidence and the infinity norm of the second. A curvature
term chooses six of the remaining 17 differentials and a pairing
of the six. The incidence minor has absolute value at most one.

The determinant power gives $(\det M)^5\prod_i v_i^{10}$.
After the lifting and section divisions the powers of the $v_i$
are nonnegative and sum to $5+e\le16$, since $p_i\le8$
and $\sum p_i=54-e$. The cost of the inverse Cauchy radii is
at most $64^{27-e}8^e\le64^{18}8^9$. Thus every coefficient has
absolute value bounded by
$$
 \binom{17}{6}\,15\,484^3\,28^{11}\,6\,2^5
             (3/2)^{16}\,64^{18}8^9 .
$$
The bound plus $32768$ is below the product of the nine primes.
Every proposed coefficient lies strictly between $-32768$ and
$32768$. Divisibility by all nine primes therefore implies equality.

## Arithmetic and replay

For the first evaluation in a frequency use the product of the
corresponding node and the coefficient. The evaluation index
starts at one. The inverse transform uses powers of $w^{-1}$
and division by $m$. At each prime the recorded trial is the
zero-based index of the accepted vector from the integer generator
`mt19937` seeded with that prime. The labels for the frequencies
use seed 329. The choice of generator for trials only selects
evaluation points. Distinctness and the inverse tests are performed
anew at every prime.

The [field operations](fastfield.hpp) have two versions acting
on 16 consecutive values of $t$. The portable version multiplies
unsigned 64-bit integers modulo $p$. The vector version represents
$x$ by $2^{32}x$ modulo $p$. For a product $u$ of two residues take
$k=-p^{-1}u\bmod 2^{32}$, represented in $[0,2^{32})$.
Then $u+kp<2^{60}+2^{62}<2^{63}$, its low word vanishes, and
its high word is below $2p$. This gives the desired product by
at most one subtraction. The inverse of $p$ modulo $2^{32}$ is
checked by multiplication. The quotient is formed separately
for even and odd positions before interleaving their high words.
A nonzero pivot test asks if any entry is nonzero. An inverse
is used only if **every** entry is nonzero. The remaining
possibility triggers a discarded trial.

After reconstruction, multiply each integer coefficient by
the factorials of the seven to nine spoke exponents and collect
on the remaining variables. There are fewer than seven million
candidates and each factorial weight is at most $(5!)^3$ by
the column sums. Thus the total absolute weight before collection
is below $7000000\cdot32768\cdot(5!)^3<2^{59}$.
For the unit control each diagonal is at most six, raised to
a total degree at most 18, within signed 128-bit arithmetic
including the preceding bound. The replay checks the unit value
again by integer summation against the
[separate simplex calculation](factorial.json).

The [receipt](atlas.json) includes the hash of every collected
polynomial. The hashed bytes are the uncompressed sequence
of rows in decreasing lexicographic order, each containing
the $e$ interior edge exponents in lexicographic edge order,
the six diagonal exponents and the signed coefficient. Each
entry is a little-endian signed 32-bit integer. At disk 1532
the 1572616 possible monomials give 253291 nonzero lift
coefficients, ranging from $-188$ to $162$, and 160884
terms after factorial evaluation. At unit $r,H$ the resulting
polynomial has value $-1636178688680$.

Use a C++17 compiler, the `zstd` command and the
[previous dependencies](pentagon.md#reconstruction-results).
The first command rebuilds the coefficients and saves compressed
polynomials for further uses. The second checks these previously
generated files, logs and unit values. Add `--only 2033` to
compute one disk. The option `--scalar` forces the portable
field operations even on machines with AVX-512.

~~~sh
OPENBLAS_NUM_THREADS=1 python3 -B atlas.py /tmp/atlas | cmp - atlas.json
OPENBLAS_NUM_THREADS=1 python3 -B atlas.py /tmp/atlas --cached | cmp - atlas.json
~~~
