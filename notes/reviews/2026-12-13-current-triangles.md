# Exact four-share ranks at the three sourced triangles

[Integer coefficient replay](2026-12-13-current-triangles.py) ·
[Receipt](2026-12-13-current-triangles.json) ·
[Independent lower bounds](2026-12-13-share-ranks.md)

The [local face bounds](2026-12-13-share-faces.md) leave one or two
dimensions in question on the three graphs containing a triangle of
singly marked chains. A symmetric reference potential resolves all
three. The following ranks describe the four shares of the original
current density.

| Index | Triangle | Interior spoke ends | Fourth chain | Face bound | Exact rank |
|---:|---|---|---|---:|---:|
| 72 | 5,6,7 | 2,3,4 | 1,2 | 57 | 56 |
| 181 | 5,6,7 | 2,3,4 | 0,1 | 75 | 73 |
| 278 | 0,1,2 | 3,4,5 | 5,7 | 57 | 56 |

## Reference currents and determinant factorization

Suppress the four marks. Order the triangle vertices cyclically
with indices $i$ modulo three. Let $x,y,z$ be the shares from the
tail on its three directed edges, and $t$ the remaining share.
If the fourth chain meets a spoke endpoint, orient it from that
endpoint. A permutation of the four sources can only change a
constant overall sign.

Use unit vectors $e_i$ at the three marked triangle chains and
$-\mathbf 1=-e_0-e_1-e_2$ at the fourth mark.
In the reference problem inject $e_i$ at triangle vertex $i$
instead, leaving the fourth mark at $t$. The physical mean
currents on every compressed edge are the images of the reference
currents under
$$
 F=\begin{pmatrix}
 1-x&x&0\\
 0&1-y&y\\
 z&0&1-z
 \end{pmatrix},
 \qquad D=\det F=(1-x)(1-y)(1-z)+xyz .
$$
In particular $F\mathbf 1=\mathbf 1$. Apply $F^{-1}$ to each of
the five cycle triples in the
[compressed determinant](2026-12-13-share-ranks.md#direct-differentiation).
There are five factors of $D$ on returning to physical currents
and three inverse denominators on the triangle share columns.
The fourth share column is unchanged. We can therefore extract
$D^2$, leaving triangle share vectors $G_i=\operatorname{adj}(F)e_i$.
The formula extends over $D=0$ by polynomial identity.

Use a spanning tree on the remaining five vertices together with
the three spokes. The chords are the three triangle edges and
two interior edges. Omit one interior length from the projective
coordinates. In the six rows of the two interior cycles, only five
interior length columns and the fourth share column can be nonzero.
Their determinant $M(t)$ is affine in $t$. Indeed the derivative
of the fourth injection travels in the $\mathbf 1$ direction,
so only two rows in a basis adapted to that direction can vary
with $t$. The fourth share column already uses one of them.

Let $Y_i$ be the reference triangle current from $i$ to $i+1$ and
$R_i=e_i-Y_i+Y_{i-1}$ the outgoing spoke current. In outer cycle
triple $i$ the length and share columns of the triangle edge
contribute $Y_i,G_i$. The third slot must take one of the two
incident spokes, with opposite signs. The only assignments of
all three spokes are the identity and a three-cycle, an even
permutation. Their relative coefficient is $-1$ from the three
reversed spoke signs. The resulting share density, up to a
nonzero factor independent of the shares, is
$$
 D^2 M(t) A,\qquad
 A=\prod_{i=0}^2\det(Y_i,G_i,R_i)
     -\prod_{i=0}^2\det(Y_i,G_i,R_{i+1}).                           \tag{1}
$$

For 72 and 278 the sink at $t=0$ is an interior spoke endpoint.
All other interior vertices away from the three spoke ends are
harmonic. Consequently the interior currents then lie in the span
of differences of three potential vectors, of dimension at most
two. The five interior length columns in the two interior cycles
have rank at most four. Thus $M(0)=0$ and $M(t)$ is a scalar
multiple of $t$. For 181 both affine coefficients are retained.

## Exact coefficient bound

Ground the first endpoint of the fourth chain, so at $t=0$ the
three reference triangle potentials form a symmetric matrix $H$.
It is the three-vertex principal block of the inverse grounded
conductance matrix. Subtracting a common constant from every
entry does not change row differences. We can take
$$
 H=\begin{pmatrix}a&b&c\\b&d&e\\c&e&0\end{pmatrix}.
$$
Moving the sink changes all three potential components equally.
Thus the three triangle currents have the form
$$
 Y_i=g_i(H_i-H_{i+1}+t\,u_i\mathbf 1),\qquad
 u_0+u_1+u_2=0 ,
$$
where $H_i$ denotes row $i$ viewed as a column and $g_i$ denotes
the edge conductance. The last equality follows by summing
potential differences around the triangle.

Allow the five entries of $H$, the first two $u_i$ and all three
conductances to vary independently. This can only increase the
span. Expand $A$ in these ten parameters and the four shares.
There are 24,049 monomials. Take a row of share coefficients for
each parameter monomial, using $tA$ for 72 and 278 and both $A,tA$
for 181. Multiplication by the common nonzero polynomial $D^2$
preserves rank. The program computes these rational ranks by
integer matrices.

| Polynomial rows | Matrix size | Rank |
|---|---:|---:|
| $tA$ | $1535\times92$ | 56 |
| $A,tA$ | $3070\times118$ | 73 |

The independent grounded minors at prime 65,521 already attain these
dimensions on the three original graphs. With the other
[face and cut results](2026-12-13-share-faces.md), this gives
302 exact dimensions and an upper sum of 49,645. Any further
improvements to the other rows can be applied separately.
Run from this directory.

~~~sh
python3 -B 2026-12-13-current-triangles.py | cmp - 2026-12-13-current-triangles.json
~~~
