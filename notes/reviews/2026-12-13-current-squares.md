# Exact dimension 46 for the four shares of a source square

For graphs 289 and 334 in the [five-loop list](../../explore/circuit-general/fiveloop/enum_d3.json)
the bare current density, as a polynomial in the four bivalent
resistance shares, spans **exactly 46 dimensions** as the remaining
resistances vary. The effective source determinant alone gives 47.
The additional identity pairs the two orientations of the square
using reciprocity of a grounded Laplacian.

This rank concerns the four variables before integrating any of them.
For graph 289 the [two-share marginal](2026-12-13-current289.md)
has a different rank, 17.

## Share polynomial

Suppress the four source vertices 8 through 11, using the sum of each
pair of resistances as its new edge length. Label the square cyclically
$a,b,d,c$. In source order the four paths, with their orientations for
defining shares, are
$$
 a\to8\to b,\quad a\to9\to c,\quad b\to10\to d,\quad c\to11\to d.
$$
Take $(a,b,c,d)=(3,5,6,7)$ on graph 289 and $(3,5,7,6)$ on graph
334. Write $m,n,p,q$ for the respective first resistance divided by
the path's total length. In particular the last share on graph 334
uses segment 15 first. Work in ordinary share measure and log measure
in the eleven remaining projective coordinates.

Write $e_0,e_1,e_2$ for the three unit columns and put
$e_3=-e_0-e_1-e_2$. These are the original source vectors in order.
Let $c_f$ be the column of an oriented cycle matrix at edge $f$.
The [current determinant convention](../../explore/circuit-general/bulk3-angular/README.md#current-and-orientation-conventions)
gives one column $c_f\otimes y_f$ per original edge except the fixed
length, with $y_f$ its vector of three currents. For example this
follows by differentiating the loop equations, multiplying each
direction block by its loop metric, then changing log derivatives
to ordinary length derivatives. The metric is constant in the shares.
For a split edge with segment currents $v,w$ in path orientation,
the cycle columns coincide and $w-v$ is the source at the subdivision.
Replace the pair of columns by those with current vectors
$s v+(1-s)w,w-v$, for share $s$. The determinant multiplier is one.
The first is the compressed flow and the second is fixed. The
coordinate Jacobian for the chain contributes its total length,
also independent of $s$. Any changes of segment orientation cost
only fixed signs.

Use reference injections $e_0,e_1,e_2,e_3$ on $a,b,d,c$ respectively
for the compressed graph. The physical effective injections are
their images under
$$
 F=\begin{pmatrix}
 1-m&m&-q\\
 1-n&0&-q\\
 0&1-p&p-q
 \end{pmatrix},\qquad
 \det F=n(1-m)(1-p)q-m(1-n)(1-q)p.
$$
Indeed $a$ receives $(1-m)e_0+(1-n)e_1$, and the other columns
follow from the corresponding two incident segments. By linearity
every compressed flow is the image under $F$ of its reference flow.

Let $N(x_0,x_1,x_2,x_3)$ denote the determinant with eleven
reference length columns and four extra columns $c_f\otimes x_j$
on the square edges, in source order $j=0,1,2,3$. Fix the omitted
edge on the inner cycle. Signs and factors independent of all shares
can be retained outside $N$. Acting by $F^{-1}$ on the five cycle
triples gives share dependence
$$
 \det F\ N(G_0,G_1,G_2,G_3),\qquad
 G_j=\operatorname{adj}(F)e_j.                              \tag{1}
$$
Five copies of $\det F$ occur, and four adjugate denominators cancel.
This holds across $\det F=0$ by polynomial identity. The external
source frame may also be changed by any constant invertible matrix.
Its fifth determinant power multiplies the whole density, with the
same extension to singular frames.

## Pairing the cyclic assignments

The needed relation is
$$
 N(e_0,e_3,e_1,e_2)+N(e_1,e_0,e_2,e_3)=0 .                   \tag{2}
$$
These assign to each share column the reference injection at one
endpoint of its square edge. They consistently choose the tails or
consistently choose the heads around the cycle. For the proof orient
all four edges cyclically and order the vertices $a,b,d,c$, with
indices modulo four. Both terms incur the same permutations and
orientation changes. Let $s_i$ be the reference source at vertex
$i$, $y_i$ the cyclic current from $i$ to $i+1$, and $r_i$ the outgoing
current on the spoke from $i$ to the inner cycle. Thus
$r_i=s_i-y_i+y_{i-1}$. Brackets of three vectors below mean their
ordinary determinant.

Use the four spokes and three edges of the inner cycle as the tree.
The four outer chords and the remaining inner chord give cycle
coordinates. In each outer triple the paired columns are $y_i,x_i$
with either $x_i=s_i$ or $x_i=s_{i+1}$ in cyclic order. The inner
triple can only receive columns on the inner cycle. Since we omitted
one of these four lengths, it uses the three remaining ones. This
gives a common factor. In outer triple $i$, the two incident spokes
have cycle entries $-1,+1$ since the fundamental cycle returns via
spoke $i+1$ and then traverses spoke $i$ backwards. The remaining
determinant is therefore a common signed factor times
$$
 \prod_i [y_i,x_i,r_i]-\prod_i [y_i,x_i,r_{i+1}].
$$
The first product for the tail choice equals the second for the
head choice by conservation, since
$[y_i,s_i,r_i]=[y_i,s_i,y_{i-1}]=[y_{i-1},s_i,r_i]$.

For the cross products, eliminate the inner vertices keeping the
four outer potentials $\phi_i$ (vectors of three potentials).
The matrix relating them to spoke currents is the Schur complement
of the interior grounded conductance matrix. It is symmetric and
annihilates constants. Thus for some $c_{ij}=c_{ji}$,
$$
 r_i=\sum_{j\ne i} c_{ij}(\phi_i-\phi_j),\qquad
 y_i=g_i(\phi_i-\phi_{i+1})
$$
where $g_i$ is the outer edge conductance. Put
$j=i+1,k=i+2,l=i+3$ cyclically and
$V_i=[\phi_i-\phi_j,\phi_i-\phi_k,\phi_i-\phi_l]$.
In determinants beginning with $y_i$, the other two columns may
use $\phi_j=\phi_i$ since the difference is a multiple of $y_i$.
The two resulting coefficients of $s_i$ in the remaining differences
are $(c_{ik},c_{il}+g_l)$, and those of $r_j$ are $(c_{jk},c_{jl})$.
Consequently
$$
\begin{aligned}
 [y_i,s_i,r_j]&=g_i V_i
 \big(c_{ik}c_{jl}-(c_{il}+g_l)c_{jk}\big),\\
 [y_k,s_l,r_k]&=g_k V_k
 \big((c_{li}+g_l)c_{kj}-c_{lj}c_{ki}\big).
\end{aligned}
$$
The parentheses are opposite by symmetry, and $V_k=V_i$ by an even
permutation. Multiplying over $i$ gives four signs and the same
conductance product. The cross products are equal. This proves
(2) without dividing by any potential volume or inner determinant.

## Exact dimensions and witnesses

Expand (1) in the 81 entries of $N$ in the three-coordinate basis.
The [check](2026-12-13-current-squares.py) constructs each polynomial
by two-by-two cofactors. There are 326 distinct monomials and
the integer coefficient matrix has rank 47. Substituting (2)
eliminates one tensor entry. The resulting polynomial matrix
has rank 46 over the rationals.

For the reverse inequality I sampled 46 sets of positive compressed
resistances and 46 interior share tuples per graph. I used the original
grounded incidence matrix $B$, with one row per original edge,
the diagonal conductance matrix $W$ and
$T=WB(B^{\mathsf T}WB)^{-1}$. If $y$ is the current array then the
derivative in log resistance $j$ has row $i$ equal to
$$
 ((TB^{\mathsf T})_{ij}-\delta_{ij})\,y_j.
$$
The calculation takes the determinant on five chord currents in
three directions and the first fifteen log resistance variables,
and divides by the product of $s(1-s)$ over all four shares.
A constant orientation sign is immaterial. This is a direct test
on the original graph, independent of (1).

The [receipt](2026-12-13-current-squares.json) records the resulting
$46\times46$ determinants modulo $1000081$, which are $138264$
for 289 and $483288$ for 334. The prime and all required inverses
are checked. The rational determinants are consequently nonzero.
On all 92 compressed resistance samples I also checked that the two
terms of (2) are separately nonzero and sum to zero in this field.
The proof gives an exact 46-dimensional span of the original
share polynomials. No independence of integrated periods is needed.

From the repository root use Python with python-flint and NetworkX.

~~~sh
python3 -B notes/reviews/2026-12-13-current-squares.py | cmp - notes/reviews/2026-12-13-current-squares.json
~~~
