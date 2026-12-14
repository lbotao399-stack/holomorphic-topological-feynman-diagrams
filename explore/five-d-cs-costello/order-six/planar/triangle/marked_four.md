# Signs of all 55 fourth-order marked integrands

For the [single marked face](marked.md) at four interior vertices,
the following counts are exact. They use the original disk sign
and orientation. The first piece in each row is outermost.

| Piece sizes | Strictly positive | Strictly negative | Both signs |
|---|---:|---:|---:|
| 1111 | 27 | 0 | 0 |
| 13 | 0 | 0 | 7 |
| 31 | 0 | 0 | 9 |
| 4 | 9 | 3 | 0 |
| Total | 36 | 3 | 16 |

The same table holds after multiplying by the sum of squared face
areas $S_2$ in the sixth-order recursion. On the 39 disks with one
strict sign this gives the strict sign of each period separately
and continues to hold with arbitrary nonnegative integer powers
of the individual areas. The other 16 entries concern the density
before integration only.

The [one-vertex product](marked_blocks.md#a-signed-physical-contribution-in-every-even-size)
gives the first row. The [receipt](marked_four.json) gives two
rational witnesses for each of the next two rows. The final row uses
a diagonal extension and integer interpolation. Throughout we use
[the same order](tri.py) of disks and chords as in the earlier support
calculation. The indices of vertices in a disk start at zero, with
exterior labels $0,1,2$.

## A polynomial for each mark

Let $M$ be the interior grounded Laplacian, $U=\det M$,
$D_j$ the principal minor deleting the marked vertex $j$, and
$\sigma=D_j/U$. Write $c_e$ for the interior incidence column
of chord $e$, positive at its smaller endpoint. Let $H$ have two
blocks of four rows. In block $i$ its column at $e$ is $c_e$
times the signed difference of the $i$th position coordinate
between the same endpoints, smaller endpoint first.
Use
$$
 y_e=c_e^{\mathsf T}M^{-1}e_j,\qquad
 R_{ef}=c_e^{\mathsf T}M^{-1}c_f
$$
with $e_j$ the unit vector at the mark.

Use the section omitting the last length $t_s$.
For $I=(e,f,g)$ an increasing triple among the first eleven
columns, write $J$ for the increasing complementary eight and
$C_{j,I}$ for the three incidence columns with the marked row
deleted. With $\epsilon$ the disk orientation and $r=j-3$, put
$$
 \begin{aligned}
 P_j={-\,\epsilon(-1)^r U^5\over t_s}\sum_{I}
 &\operatorname{sgn}(I,J)\det C_{j,I}\det H_J\\
 {}\cdot&\left(2y_e y_f y_g-\sigma
       (y_e R_{fg}+y_f R_{eg}+y_g R_{ef})\right).
 \end{aligned}                                                   \tag{1}
$$
The signed density against radial volume is
$$
               \frac{P_j}{2\pi^2 U^{11/2} D_j^2}.               \tag{2}
$$
Indeed in [the marked determinant](marked_blocks.md#the-marked-determinant)
the $j=0,1$ pairing counts there have factors $4/\sigma^2$
and $2/\sigma$. The single columns are $c_e y_e$ and the
pair covariance contributes the negative of $R_{ef}$ times
the ordered incidence pair. Alternation therefore gives (1).
The two position blocks both contribute $-M^{-1}$ acting on
the force rows, giving $U^{-2}$ in total. Removing the last
length from the radial volume contributes $-1/t_s$.
This proves (2), including its sign. The witnesses in the two
mixed rows of the table are the values of (1) at all ones and
at the second length list shown in each case. Both are interior
points. Continuity gives open sets of both signs.

Use disk **25** for the elementary case. Its interior edges are
$34,35,45,46,56$. Each of vertices $3,4,6$ has two exterior
neighbours and vertex $5$ has one. All three elementary disks
are rotations or reflections with interior relabelling, as checked
in the replay. Relabelling preserves the signed scalar. For example,
at fixed positions the height orientation of the
[block decomposition](marked_blocks.md#separating-all-scales)
is unchanged by reflection. A permutation of the interior vertices
acts equally on the ordered height columns and the determinant rows.

On disk 25, $P_j$ is an integer homogeneous polynomial of degree
16. Here are the two degree estimates needed below.

* Apart from the removable section factor, only $U$ can occur
  in denominators. The determinant is a primitive irreducible
  polynomial. Indeed the four diagonals can be used as independent
  variables by replacing one spoke per vertex. A factorization
  must partition those diagonals, by multiaffinity and the unit
  leading monomial. The coefficient missing one diagonal is zero
  and the one missing a pair is minus the square of their connecting
  weight. Thus connectedness forbids a nontrivial partition.
  At a generic zero of $U$ the inverse has a simple pole with
  rank-one residue. More precisely, by a Schur complement write
  it as a regular matrix plus $q\,vv^{\mathsf T}/U$ with regular
  $q,v$. Work with the wedge of the full force and marked rows
  before minor expansion. Any singular force or single marked
  row then uses one of the four entries of $dM\,v$.
  A singular covariance uses two entries. At most four such
  entries survive alternation. The separate $\sigma$ can add
  at most one pole, so $U^5$ suffices. The apparent $t_s$ pole
  drops by changing section, since $U$ is coprime to $t_s$.
  Gauss's lemma now gives integer coefficients. Homogeneity
  follows from (1), with $20-1-3=16$.
* The five interior edges together have degree at most eleven.
  Scale them by $L$ tending to infinity. Their incidence has
  rank three, giving degree three for $U$. A force column on
  an interior edge costs $O(1/L)$, since the potential differences
  have this bound. Likewise an interior single column costs
  $O(1/L)$ and a pair using any interior edge costs $O(1/L)$.
  These estimates follow by inverting in the constant direction
  and its complement. The inverse stays bounded and an interior
  incidence kills its constant leading part. Of the four interior
  columns after section, at most two can use the same pair.
  Thus $U^5/t_s$ grows at most as $L^{14}$ and at least three
  powers are lost.


## Lifting the independent diagonals

Let $B$ be the four-by-three matrix of exterior spoke lengths and
$h_{ik}$ the five interior lengths. As in the
[six-vertex extension](../../cartan/lift64.md#independent-diagonal-variables),
temporarily let $M$ have independent diagonals and unchanged
off-diagonals $-h_{ik}$. Put $v=M^{-1}B\mathbf1$,
$V=\operatorname{diag}(v)$ and
$$
 w=(8,7,8,8)-4e_j,\qquad \beta=(2,1,2),\qquad
 \widehat P_j=\frac{P_j(VB,(v_iv_k h_{ik})_{ik})}
                         {\prod_i v_i^{w_i}} .                 \tag{3}
$$
The normalized metric $VMV$ is precisely the grounded matrix
of the transformed lengths. Under $M\mapsto RMR$,
$B\mapsto RBL$ for independent positive diagonal $R,L$,
the weights of (3) are $w,\beta$ respectively. The first
follows by cancellation at $L=I$. For the second, extend $L$
harmonically to the interior of the normalized graph. These
multipliers are the entries of $M^{-1}BL\mathbf1$ divided by
$v_i$, so (3) changes by harmonic rescaling. The
[marked covariance](disk_law.md#covariance-with-insertions)
gives scalar weights $-3-\deg(i)$ at the interiors and four
minus the number of incident chords at each exterior. The
factor $U^{11/2}D_j^2$ in (2) contributes fifteen interior
powers except at the marked vertex, where it contributes eleven.
This gives exactly $w,\beta$.

The lift (3) is polynomial. The possible power of $\det M$ in
the denominator is at most $16+11-\sum w_i=0$. The other
possible factors are entries of $\operatorname{adj}(M)B\mathbf1$.
Each is irreducible by linearity in $B$ and coprimality of the
row cofactors. Indeed the principal cofactor is irreducible by
the same connectedness proof on deleting one interior vertex.
Any other cofactor in that row is nonzero and omits a further
diagonal on which the principal cofactor depends. The resulting
linear factor uses more than one exterior column and is therefore
not homogeneous under independent column scalings. Every factor
of a reduced denominator must be homogeneous, by uniqueness of
reduced fractions and the largest and smallest column degrees.
This excludes all remaining factors. The principal cofactor is
primitive, so Gauss's lemma again gives integrality. At the
physical diagonals $v=\mathbf1$, recovering $P_j$.

## Reconstruction

Use the slice
$$
 B=\begin{pmatrix}
       a&u&0\\ 1&0&b\\ 0&v&0\\ 0&1&1
     \end{pmatrix},\qquad
 (h_{34},h_{35},h_{45},h_{46},h_{56})=(1,1,1,\ell,1),
$$
where here $v$ is just a scalar sample entry. The exterior
weights determine the missing exponents of $B$. For the interior
edges subtract the known weights of $B$, the diagonals and
$h_{46}$ from $w$. The remainder at vertex 6 fixes $h_{56}$,
then the three remaining exponents are uniquely determined on
the triangle $345$. Thus interpolation on this slice reconstructs
the full polynomial.

The degree bounds in the four independent diagonals are
$4,3,4,4$ from the weights. In $\ell$ use degree seven,
in $a,b$ degree two each, and in $(u,v)$ total degree one.
Take consecutive integers starting at eleven for each diagonal,
starting at one for $\ell,a,b$, and take $(1,1),(2,1),(1,2)$ for
$(u,v)$. These are $108000$ settings. The
[modular kernel](marked_four.cpp) evaluates (1) and (3).
It computes complementary minors of $H$ with one elimination
on the pivot columns $0,1,2,3,4,5,6,8$, using indices starting
at zero. The signed complementary minors are the pivot determinant
times the three-row minors of the null basis with identity in
columns $7,9,10$ after transposition, times the ordering sign
$-1$. This follows by row reduction to an identity block.
The [replay](marked_four.py) also checks (1) directly over the
rationals with all eight-row minors at four controls.

| Mark | Lift terms | Physical terms | Physical coefficient range |
|---:|---:|---:|---:|
| 3 | 1188 | 96346 | 1 to 758 |
| 4 | 346 | 33293 | −984 to −1 |
| 5 | 871 | 140390 | 1 to 662 |
| 6 | 1188 | 96346 | 1 to 758 |

For exact certification, $M$ is strictly diagonally dominant
on the grid with margin at least one. Its inverse is nonnegative
with row sums at most one. Thus $1/15\le v_i\le5$ and
$0<\det M\le15^4$. The normalized inverse
$V^{-1}M^{-1}V^{-1}$ has entries at most $15^2$,
so every $R_{ef},y_e,\sigma$ has magnitude at most 900.
Every column of $H$ has norm at most two by convexity.
Incidence minors are zero or signed units. Combining the factor
$U^5$ with (3) leaves $(\det M)^5$ and thirteen powers of the
$v_i$ in total. The section length $v_5v_6$ cancels two of
these. A uniform upper bound for every absolute grid value is
therefore
$$
  \binom{11}{3}2^8\cdot5\cdot900^3\cdot15^{20}\cdot5^{13}.
$$
The six primes in the replay all yield the same centred integer
coefficients. A candidate grid value is bounded by the sum of
absolute lift coefficients times $15^{16}$. This plus the preceding
bound is strictly below the product of the six distinct primes.
The proposed and actual values are integers congruent modulo this
product and so are equal on the whole grid. The degree bounds
and slice recovery prove the coefficient table. Substitution of
the physical diagonals is done by exact polynomial composition.

Run with NumPy, python-flint and a C++17 compiler. An optional
directory argument caches the six modular grids.

~~~sh
OPENBLAS_NUM_THREADS=1 python3 -B marked_four.py | cmp - marked_four.json
~~~
