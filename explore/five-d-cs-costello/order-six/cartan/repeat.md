# Three simultaneous stars with a repeated diagonal

This is the full numerator of the two [sign-changing disks](signs.md)
in class 1095. The other four have [constant pointwise signs](terminal.md).
The three nonadjacent centres can be eliminated even though two
of them produce the same diagonal. Keeping both copies until
after interpolation gives only twelve independent effective
weights. We use the simultaneous change of variables from
[the symmetric disk](lift64.md).

## Geometry

Use disk 1333 as labelled by the [chord enumeration](../planar/triangle/tri.py).
Move corner $m$ away from 0. Here $m=1$ gives disk 1333 and
$m=2$ gives disk 1783. The latter identification maps its
vertices $0,\ldots,8$ to $0,2,1,4,3,6,8,5,7$. The disk sign
times the interior and chord order signs is preserved, checked
by the replay. Swapping the two coordinate rows of each
position contributes $(-1)^6=1$.

The core vertices are $(u_0,u_1,u_2)=(3,7,6)$ with direct
lengths $u_0u_2,u_1u_2$ and spokes from $u_0$ to $0,1$,
$u_1$ to 1 and $u_2$ to 2. Use [rectangular coordinates](rectangle.md)
at centres 4, 5, 8, with $x=r_1,y=r_2$ and
$r_3=a/x,r_4=b/y$. Each star contributes a length $a$
between neighbours 1 and 3 and $b$ between neighbours 2 and 4.

| Centre | Neighbours | $a$ | $b$ |
|---:|---|---|---|
| 4 | $2,0,3,6$ | $B_{02}$ | $B_{20}$ |
| 5 | $1,7,6,3$ | $B_{21}^{(5)}$ | $h_{01}$ |
| 8, $m=1$ | $1,2,6,7$ | $B_{21}^{(8)}$ | $B_{12}$ |
| 8, $m=2$ | $2,1,7,6$ | $B_{12}$ | $B_{21}^{(8)}$ |

Write $B_{ij}$ for effective spoke lengths from $u_i$ to $j$,
$h_{ij}$ for effective triangle lengths, and
$$
 B=\begin{pmatrix}
 B_{00}&B_{01}&B_{02}\\0&B_{11}&B_{12}\\
 B_{20}&B_{21}^{(8)}+B_{21}^{(5)}&B_{22}
 \end{pmatrix}.
$$
The nine independent spoke variables follow the table above,
reading this matrix in row order and keeping the two summands
separately. The grounded $3\times3$ matrix $M$ has off-diagonal
entries $-h_{ij}$ and diagonal $d$ fixed by $M\mathbf1=B\mathbf1$.
Put $\delta=\det M$. On the original graph $U=\delta\prod S^2$
where $S=\sum r_i$ at each star. The domain is given by
positivity after subtracting all star side increments $r_i r_{i+1}$
from the six effective lengths on direct edges.

Use $P$ equal to the signed density times $8\pi^3 U^{15/2}$
as [before](lift64.md#three-centres). Write
$Z_s=(x^2,xy,xb/y)$ at centre $s$ and $w_4$ for the last entry
of $Z_4$. Then
$$
 \frac{P}{\prod S^8}=\sum_j H_{m,j}(B,h)\,L_{m,j},\qquad
 L_1=(1,Z_5,Z_8),\qquad L_2=(1,w_4,Z_8).                       \tag{1}
$$
Indeed the same independent triangular frames apply. The two
copies of the diagonal are now independent coordinates. Their
differentials both enter $dM$ through their sum. This does not
change the star calculation, which extracts the two log directions
of each star separately. At centre 4 the motion for $m=2$ is
parallel to the line joining the first two neighbours, removing
the first two terms of $Z_4$. A product from two different stars
would need two motion columns. The Jacobian and the remaining
factor $1/(8\pi^3\delta^{15/2}\prod S^3)$ are unchanged in the
six log variables. Integer polynomiality follows by the same
primitive Laurent denominator argument, now with the two
independent copies.

## A degree bound with one missing triangle edge

The degree in all three $h$ together is at most eight,
although $h_{01}$ is itself a diagonal and has no direct length.
Hold $B$ and the two outer stars fixed. Multiply $h$ by
$R\ge1$ and put $y=\sqrt R\,y_0$ at star 5, keeping $x$
there fixed. Its four $r$'s therefore have orders
$1,\sqrt R,1,\sqrt R$. Use $t_s$ on a spoke from centre 5 to
one of $u_0,u_1$ as section. It grows linearly. We may take
limits at signed direct lengths because the original and effective
determinants stay positive.

In the [curvature expansion](lift64.md#bounding-the-interpolation-space),
$U^5/(t_s\prod S^8)$ has growth at most $R^{10}$.
Among the five edges on the four vertices $u_0,u_1,u_2,5$,
four remain after the section. Each such ordinary column costs
at least $R^{-1/2}$. Indeed the core potential differences
have order at most $1/R$ by the inverse block estimate on the
effective triangle. The potential at centre 5 is a convex
combination of its neighbours with weight $O(R^{-1/2})$ on
the exterior vertex.

A pairing using two such incidences costs at least $R^{-1}$
and one using just one costs at least $R^{-1/2}$. For this
estimate use the same triangular frame. The centre-5 residual
variance is $1/S_5^2=O(1/R)$. After substitution each of
the five incidences is bounded with component sum $O(R^{-1/2})$
on the core, while $M^{-1}$ has bounded constant part and
remainder $O(1/R)$. The exterior motion column costs at most
$O(\sqrt R)$ since any affected direct spoke has at most that
growth too. Hence (1) grows at most as $R^{17/2}$.
Only the second and third monomials of $Z_5$ can acquire
a further factor $R^{1/2}$ from the displayed basis. All basis
monomials remain independent as Laurent monomials in the free
$x,y_0$ and other star parameters. Thus the integer degree
in $h$ of each coefficient is at most eight.

## Lift and replay

For the constant term the weights of the
[diagonal extension](lift64.md#independent-diagonal-variables)
on core and exterior vertices are
$$
          p=(7,8,6),\qquad \beta=(3,4-m,2+m).
$$
For other entries subtract the two neighbour weights of the
relevant $r$ product. The coefficient degree is 15 in the
constant slot and 14 elsewhere, and the possible denominator
power $n+8-\sum p_i$ is at most two. Thus (5) there again
gives integer polynomials after multiplication by $\delta^2$.
The irreducibility argument for the remaining possible denominator
factors still applies since every core vertex has a spoke.

Set all $h$ and the entries $B_{20},B_{21}^{(8)},B_{22}$
to one. The degree bounds on $d$ are now $(5,6,5)$.
Sample consecutive integers starting at three on each. On the
three columns of $B$, sample all free entries at one plus a
nonnegative integer, with the sum of these integers bounded
by the corresponding $\beta$. The two copies in column 1
use the same column weight. Recover the missing exponents
by the six weight equations. This gives 201600 settings for
$m=1$ and 151200 for $m=2$. For each moving triple $Z_s$
use the same three independent differences from unit $x,y$
as in [the previous interpolation](lift64.md#exact-reconstruction-and-height-check).
For $w_4$ vary $y$ to two. When recovering centre 5 on the
normalized graph the $xy$ term has neighbour $u_1$ and
must be multiplied by $v_1$ in the common lift. For $xb/y$
there, $b=v_0v_1$ and the neighbour is $u_0$, so the
corresponding multiplier is $1/v_1$.

For the sample height, each nonnegative inverse row sums to
at most one by diagonal dominance. The row totals of the
unnormalized $B$ lie between 2 and 13, hence
$2/9\le v_i\le13$ and $0<\delta\le729$. Each normalized
spoke entry is at most 65 and each normalized core edge at
most 169. At centres 4 and 8 this gives $S\le135$. At centre
5 the first diagonal is at most $4\cdot13=52$, so $S\le226$.
All actual lengths have magnitude at most 40000, including
the direct edges after subtracting at most two products.
The section at $(7,8)$ has length at least $4/27>1/7$
by $S_8\ge2$ and the normalized $B_{12}\ge2/9$.

Use the [Hadamard estimate](lift64.md#exact-reconstruction-and-height-check)
on these same signed lengths. The positions stay barycentric
and all inverse pairings are bounded by $1+4(9/2)^2=82$.
At most four lengths occur in the motion column. The recovery
of each triple from unit-bounded samples costs at most
$11,11,18$ in its three entries before the indicated multipliers,
so the baseline subtraction costs at most $1+2(11+11+18)=81$.
After the multipliers, each entry is bounded by 200. This gives
the following uniform bound on each sampled lifted coefficient,
including the common normalization. The power nine is
$\sum_i(10-p_i)$ for the constant term.
$$
 7\binom{17}{6}\cdot15\cdot82^3\cdot2^{11}\cdot160000
   \cdot729^7\cdot226^6\cdot13^9\cdot200 .
$$

The [grid evaluation](repeat.cpp) uses the Pfaffian kernel
with the motion column and the same row signs as
[the earlier check](lift64.cpp). The [reconstruction](repeat.py)
uses the eight primes there. It inverts each interpolation
matrix exactly after multiplying by the degree factorial.
Entries are then integers smaller than $10^7$ in absolute value,
and all dot products of length at most 20 fit signed 64 bits.
All eight centred coefficient tables coincide for each motion.
Their polynomial lifts divide exactly by $\delta^2$. Each
resulting quotient of degree $n$ gives a candidate grid value
before division bounded by $729^2\cdot9^n$ times its absolute
coefficient sum. This and the original bound add to less than
the prime product, proving equality at every grid point over
the integers. The degree and weight bounds prove equality
identically. Two coefficients agree across the motions,
$H_{1,4}=H_{2,3}$ and $H_{1,5}=H_{2,2}$, counting from zero.

The [receipt](repeat.json) records the hashes, heights, cross
identities and six direct controls. Run from this directory
using the dependencies of [the lift](lift64.md). Pass an
existing directory for reusable prime streams.

~~~sh
OPENBLAS_NUM_THREADS=1 python3 repeat.py | diff -u repeat.json -
~~~
