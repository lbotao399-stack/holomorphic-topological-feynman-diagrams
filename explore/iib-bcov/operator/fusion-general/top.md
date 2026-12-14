# The maximal simultaneous quadratic symbol on the fivefold

Here is an explicit part of [global exactness](global.md).
For genus $g\ge3$ put $m=2g$. In a doubly soft primary trace
take $m-2$ quadratic slots and five remaining conserved hard
momenta $p_1,\ldots,p_5$. In its potential take $m-1$ quadratic
slots and again five hard momenta. Use only the hard rows in
that potential, modulo the hard gauge, as in the proof. These
are the largest possibly nonzero such extractions.

**Theorem.** Both spaces, the trace extractions and the closed
potential extractions, have dimension the number of unlabelled
loopless multigraphs on five vertices with $g-2$ edges, allowing
isolated vertices. Variation is an isomorphism on these spaces.
The basis and inverse procedure below use no period assumptions.
In particular there are three independent leading symbols at
genus four. Their labels are a double edge, two adjacent edges
and two disjoint edges.

## Gram formula

Use the quadratic polarization convention of
[the leaf equation](global.md#soft-extraction-and-the-leaf-equation).
Write $H$ for the symmetric matrix on the diagonal of the
polarization. At $H=I$ write $L$ for the matrix with columns
$p_1,\ldots,p_4$, $G=L^{\mathsf T}L$ and $B=G^{-1}$.
Use $u_1,\ldots,u_4$ the coordinate columns of length four and
$u_5=0$, and let
$$
        b_{ij}=(u_i-u_j)^{\mathsf T}B(u_i-u_j).
$$
For each orbit $\mathcal O$ of multisets of edges of the
five labels take the function
$$
       \Psi_{\mathcal O}=(\det G)^g
                    \sum_{w\in\mathcal O}\prod_{ij\in w} b_{ij}.
                                                                         \tag{1}
$$
Each multiset appears once and each occurrence of an edge
is a separate factor.

Indeed every trace extraction at $I$ is an orthogonal
invariant, hence a polynomial in the Gram entries. To see this
directly at an invertible Gram matrix, realize it by triangular
elimination, with a zero fifth row of $L$. The pivot square
roots disappear by orthogonal sign changes, and every other
realization is related by an orthogonal map. This gives a
rational Gram function. A denominator would force its numerator
to vanish on the corresponding divisor, since the polynomial
identity after clearing denominators holds on all $L$ and
every symmetric four-by-four matrix over $\mathbb C$ is such
a Gram matrix. The degree in $G$ is $(5m-2(m-2))/2=3g+2$.

The degree in any one coordinate row of $L$ is at most $2g$:
scale that coordinate by $t$ and move its inverse scaling to
$H$ by covariance, leaving the common factor $t^{2g}$.
Consequently $(\det B)^g\Psi(B^{-1})$ is polynomial in $B$.
The sole possible denominator is the determinant. At the
diagonal rank-three degeneration $B=\operatorname{diag}(t,1,1,1)$
use a first row of size $t^{-1/2}$ in $L$, with all others
constant. The same row bound works after arbitrary constant
congruence of $B$, so no pole is possible. Its homogeneous
degree is $4g-(3g+2)=g-2$.

The ten $b_{ij}$ are independent coordinates on symmetric
matrices, since $b_{i5}=B_{ii}$ and
$2B_{ij}=b_{i5}+b_{j5}-b_{ij}$. They transform by the
permutation of the unordered pairs. More explicitly, let
$G_{ij}$ denote the Gram matrix of the three momenta outside
$i,j$. Then
$$
                           (\det G)b_{ij}=\det G_{ij}.
$$
For $j=5$ this is a cofactor. Otherwise the three remaining
columns include the negative sum of the four. Expanding their
exterior product gives the signed difference of the two
cofactor vectors, hence the stated squared length.
Also $\det G$ is unchanged by the omitted label because
the four-column changes have determinant $\pm1$. Thus
(1) gives independent functions spanning every possible
extraction at $I$, which determines the extraction at
all $H$ by covariance.

## Attainment and inversion

For a matrix $Y$ of $s$ momentum columns put
$$
       M(H,Y)=\det\begin{pmatrix}H&Y\\-Y^{\mathsf T}&0\end{pmatrix}
          =(\det H)\det(Y^{\mathsf T}H^{-1}Y).
$$
The polynomial on the left applies also at singular $H$.
Its $H$-degree is $5-s$. In each term of (1) replace the two
remaining copies of $\det G$ by this bordered determinant on
four columns, and each $\det G_{ij}$ by the one on the
complementary three columns. This is a polynomial $F(H;p)$
of degree $2+2(g-2)=m-2$ in $H$ and determinant weight
$2g$, with the prescribed value at $I$.

Here is an explicit lift before conservation. Omit a different
label in each four-column determinant, taking both omissions
from the labels appearing at least once among the three-column
factors of that term. There are always at least three such
labels. Average over these choices. All five hard momenta
now have degree at least four, since each occurs in at least
two factors. The value on conservation is unchanged. Polarize
on $m-2$ soft dyads and sum over choices of these slots among
the trace arguments. The resulting symmetric trace is doubly
soft and has precisely the prescribed symbol. Extra terms
with a designated quadratic slot in a hard position vanish
in the extraction.

Divide each such trace by $m-1$. Its variation has hard
symbol $H\partial_i F$ modulo common and longitudinal
terms by [(8) of global exactness](global.md#lifting-subtracting-and-descending).
These symbols remain independent by the length-kernel proof
there. Conversely every closed potential in the stated class
arises by variation, and on this extraction only the
$m-2$-quadratic symbol of its primitive enters. Indeed the
next extraction of the trace, with $m-1$ quadratic slots,
vanishes by determinant weight. This proves the dimension
and isomorphism. One can therefore invert the leading term
by evaluating the derivatives of (1) on motions and solving
a system with one column per multigraph.

The generating function for these dimensions, using exponent
$g-2$ and including the empty word, is
$$
\begin{aligned}
 \frac1{120}\bigg(&\frac1{(1-t)^{10}}+
 \frac{10}{(1-t)^4(1-t^2)^3}+
 \frac{15}{(1-t)^2(1-t^2)^4}+
 \frac{20}{(1-t)(1-t^3)^3}\\
 &+\frac{20}{(1-t)(1-t^3)(1-t^6)}+
 \frac{30}{(1-t^2)(1-t^4)^2}+
 \frac{24}{(1-t^5)^2}\bigg).
\end{aligned}
$$
This averages the seven cycle types on five labels, using an
independent nonnegative multiplicity on each cycle of edges.

## Arithmetic checks

The [calculation](top.py) counts by permutation cycles and
also constructs every orbit. At a given full-rank quadruple
of momenta, vary the Gram matrix by a symmetric $T$ with
zero diagonal and zero sum of entries. The motion
$LBT/2$ on the four columns realizes this variation and
preserves all five lengths to first order. The five test
directions put one in a symmetric off-diagonal pair and
minus one in the last pair. For each word differentiate by
$d B=-BTB$ and $d\det G=(\det G)\operatorname{tr}(BT)$.
The following square minors of the variation use the first
rows from the fixtures in order.

| Genus | Dimension | Configurations | Minor modulo 1009 |
|---:|---:|---:|---:|
| 3 | 1 | 1 | 146 |
| 4 | 3 | 1 | 268 |
| 5 | 7 | 2 | 63 |
| 6 | 17 | 4 | 767 |
| 7 | 35 | 7 | 566 |
| 8 | 76 | 16 | 461 |
| 9 | 149 | 30 | 459 |

There is also a characteristic-zero check at genus four
with seven different soft directions $q_s$, hard momenta and
a motion $v$, given in the [receipt](top.json). For one
soft-hard fusion with soft label $s$ the weighted sum over
its hard partners differentiates the six-slot trace symbol
along the simultaneous increments $q_s q_s^{\mathsf T}v_i$.
They sum to zero and have rank at most one as a matrix.
Each determinant of five columns therefore has derivative
given by its forward difference at one. For the remaining
six soft labels, contract the first two into the four-column
factors separately and the last four in pairs into the
three-column factors. For one dyad the bordered determinant
is the square of the completed five-row determinant, and
for two different dyads its polarization is half that square,
by determinant expansion. The product thus has factor $1/4$.
Sum over the seven choices and all $6!$ assignments, dividing
by $7!$ to include the normalization above. The script groups
three interchangeable pairs. Either omitted label works
on the conserved derivative path.

Independently use the $127$ nonempty subset sums $H$ of
the seven dyads. Evaluate the bordered determinants at
$p_i+tHv_i$ at all integers from zero through $28$, the
hard degree. Extract the first derivative by interpolation,
then take the subset difference divided by $7!$. In the
order double edge, adjacent pair, disjoint pair both methods
give
$$
       \frac{678150988871257426466448}{35},\qquad
       \frac{1210710254636930802562296}{35},\qquad
       \frac{84897567696077453703600}{7}.
$$
These are evaluations of a basis of the allowed variation
space, without assigning the physical graph sum to any one
basis vector.

~~~sh
python3 -B top.py | cmp - top.json
~~~
