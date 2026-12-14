# From random Dirichlet rows to two deterministic determinants

This gives a deterministic form of the [row moment estimate](holder_rows.md).
It applies before taking any signs to the [absolute
variation bound](laplace_tail.md#absolute-variation-without-counting-nonlinear-roots).
The matrix size and the numbers of outgoing edges are unrestricted.

## Inverse determinant moments

At vertex $i$ take a Dirichlet row with positive parameters
$x_{ij}$ on a specified set of other vertices $j$ and a slack
parameter $r_i$. Write $P$ for the matrix of shares omitting
slack, with zeros on absent edges and on the diagonal. The rows
are independent. Let $x_i=\sum_j x_{ij}$ and $L$ be the directed
Laplacian with diagonal $x_i$ and off-diagonal entries $-x_{ij}$.
For an integer $s\ge1$ with $r_i>s$ for every $i$,
$$
 \boxed{\displaystyle
 \mathbb E\det(I-P)^{-s}
 \le \prod_{k=1}^s
 \frac{\prod_i(r_i+x_i-k)}
      {\det(L+\operatorname{diag}(r_i-k))}.}                   \tag{1}
$$
Equality holds precisely on directed acyclic graphs.

Use independent gamma variables $G_{ij}$ and $G_{i0}$ of shapes
$x_{ij}$ and $r_i$ with unit rate. Set
$D_i=G_{i0}+\sum_j G_{ij}$ and
$H=\operatorname{diag}(D_i)-(G_{ij})_{ij}$ on the original vertices.
By the row change of variables to total and shares, the shares are
as stated and independent of the gamma totals of shapes $x_i+r_i$.
Hence
$$
 \mathbb E(\det H)^{-s}=\mathbb E\det(I-P)^{-s}
                    \prod_{i,k}(r_i+x_i-k)^{-1},              \tag{2}
$$
where the inverse powers on determinants mean inverse powers of
their positive values.

Fix all rows but $i$. The determinant is
$a_0 G_{i0}+\sum_j a_j G_{ij}$ with $0<a_j\le a_0$.
Indeed expand each row as a combination of $e_i$ and $e_i-e_j$,
where $e_i$ is the corresponding coordinate row. Selecting one
outgoing edge per row, any directed cycle gives zero by row
dependence. Otherwise all vertices reach the sink $0$ and the
selected matrix has determinant one by ordering vertices by
distance to the sink. Replacing $i\to j$ by $i\to0$ in every
surviving choice gives an injection preserving the other factors.
Sending all other vertices directly to $0$ proves strict positivity
of $a_j$. A cycle containing $i\to j$ gives $a_j<a_0$ by using
its remaining edges and sending all other vertices to the sink.

Put $\beta=\sum_j x_{ij}a_j/a_0$. By concavity in $z\in[0,1]$,
$\log(1+uz)\ge z\log(1+u)$ for $u\ge0$. Thus the conditional
expectation satisfies
$$
\begin{aligned}
 \mathbb E_i(\det H)^{-s}
 &=\frac{a_0^{-s}}{\Gamma(s)}\int_0^\infty
   t^{s-1}(1+t)^{-r_i}\prod_j(1+t a_j/a_0)^{-x_{ij}}\,dt\\
 &\le\frac{a_0^{-s}}{\Gamma(s)}\int_0^\infty
      t^{s-1}(1+t)^{-r_i-\beta}\,dt
 =\prod_{k=1}^s\frac1{a_0(r_i-k)+\sum_j a_j x_{ij}}.         \tag{3}
\end{aligned}
$$
The first identity follows by integrating the positive Laplace
representation of the inverse power, the last by the beta integral.
Each denominator on the right is the same determinant with row $i$
replaced by its deterministic outgoing weights $x_{ij}$ and slack
$r_i-k$. If there is a cycle, start with any vertex on it to make
(3) strict.

Apply Hölder with $s$ equal powers on the remaining rows. This
bounds the expectation by the geometric mean of the $s$ expectations
of inverse $s$th powers with this row replaced. Iteration over all
$h$ vertices gives the geometric mean over $s^h$ matrices with all
outgoing weights deterministic and slack choices independent.
Every intermediate determinant is positive and integrable in
inverse power $s$ by the all-sink term.

To compare this geometric mean to (1), put
$A(z)=L+\operatorname{diag}(z)$ for a strictly positive vector $z$.
Its inverse is nonnegative by the geometric series after row
normalization. For $i\ne j$,
$$
 \partial_{z_i}\partial_{z_j}\log\det A(z)
                     =-A(z)^{-1}_{ij} A(z)^{-1}_{ji}\le0 .
$$
It follows that replacing any two slack vectors by their coordinatewise
minimum and maximum can only lower the sum of log determinants.
Indeed integrate the mixed derivative over the rectangle whose
sides are the two disjoint nonnegative increments from the minimum.
Apply a fixed sorting algorithm made of pairwise comparisons to
the list of $s^h$ vectors, using these minimum and maximum operations
at each comparison. This sorts every coordinate separately. In
the sorted list all vertices have the same $k$ in $r_i-k$, each
$k$ occurring $s^{h-1}$ times. Taking inverse $s$th powers and
using (2) proves (1). With no directed cycle both sides equal one
by triangularity.

## Barycentric weights

Use the [row integrals and simplex constants](holder_rows.md)
$\Lambda_i(q_i)$ and $L(q_i)$ with positive incidence exponents
$q_{ij}$ and independent uniform positions in the triangle.
For $p\ge1$ write $L_{pq}$ for the directed Laplacian with
weights $p q_{ij}$. Insert (1) with $r_i=3$ and $s=2$ into the
many-row power bound. All the row totals cancel, giving
$$
 \mathbb E\prod_i\Lambda_i(q_i)^p
 \le\frac{\prod_i L(q_i)^p}
          {\det(I+L_{pq})\det(I+L_{pq}/2)}.                  \tag{4}
$$
For the maxima $M_i$ of the monomials with those exponents on their
admissible regions, replace the numerator by $\prod_i L(p q_i)$.
Indeed a box from the origin to a maximizing point lies in its
region, so $M_i^p\le\Lambda_i(p q_i)$. This also works for every
real $p>0$ in the maxima statement.

For the absolute wedge in (1) of [the tail estimate](laplace_tail.md)
let $n_{ij}$ be its undirected multiplicities, $q_{ij}=n_{ij}/2$,
and $s_i$ the number of incident support edges. At $p=1$ the
bound for a single disk after averaging positions, including the
Hermite coefficient, is therefore
$$
 \frac{(2/\pi)^{h-o}\prod_{ij}(n_{ij}!!)^2/n_{ij}!}
      {\det(I+L_n/2)\det(I+L_n/4)}
 \prod_i \left[\frac{1}{\sum_j n_{ij}}
 \begin{cases}1&s_i=1,\\2s_i&s_i>1.\end{cases}\right]               \tag{5}
$$
Here $o$ counts odd edges, the product upstairs uses each edge
once and the row cost is inside the vertex product. For the factorial simplification use
$\Gamma(1+n/2)=2^{-n/2}n!!$ times $\sqrt{\pi/2}$ for odd $n$
and times one for even $n$, recalling that every row degree is odd.
One may take the lesser of this and the Laplace convolution bound
at each fixed multiplicity. This estimate alone does not replace
the summability argument for dense supports.

## Checks at orders two, four and six

At two vertices with odd multiplicity $n$, (4) at $p=1$ gives
$$
 \mathbb E(k_u k_v)^{n/2}\le\frac1{(1+n)(1+n/2)}
$$
for the [two-position box](hermite.md#all-integrated-coefficients-at-two-positions).
This yields a bound for the full pair after the two-label orientation sum,
$$
 \frac2\pi\sum_{n=2j+1,\ j\ge0}
 \frac{2\binom{2j}j}{4^j n(n+1)(n+2)}
 =\frac2\pi\int_0^1\frac{(1-z)^2}{\sqrt{1-z^2}}\,dz
 =\frac32-\frac4\pi .
$$
The exact magnitude is $1/5$. For a single disk, the position
envelope in (4) is also strictly smaller here than the Laplace
convolution bound $5/n^2$.

The [checker](gamma_rows.py) instead uses (5) without orientation
cancellation, for all terms with multiplicities at most two.
For each distinct nonempty interior support on the [disk list](tri.py)
assign one to a subset of edges with odd degree at every vertex
and two to the remaining edges. Each included assignment contributes
$2^{m-o}$ from the edge factors with $m$ support edges, and its
determinant factor is
$$
 \frac{8^h}{\det(2I+L_n)\det(4I+L_n)} .
$$
The [receipt](gamma_rows.json) counts distinct assignments in
the original disk numbering and then counts with disk repetition
before relabelling. The ceilings for each coefficient include the
$h!$ label assignments, with $(2/\pi)^{h-o}$ removed. The final
ceiling restores these powers using $314159/100000<\pi<355/113$.
At six vertices there are 157,746 distinct assignments and the
diskwise bound on this finite part is below $12{,}376{,}165$.
It does not decide the sign of the physical sum.

~~~sh
python3 -B gamma_rows.py | cmp - gamma_rows.json
~~~
