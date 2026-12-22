# The two highest Clifford grades at order nine

The [two-spinor kernel bound](README.md) extends to the full range of $f=m-l$. At derivative weight $45+h$ the evaluation kernel has no total cohomology in degree twenty-three. Here $h$ is the number of positive vector arguments, $2m$ the Clifford degree and $l$ the second spinor momentum degree. This assertion concerns the evaluation kernel. The bracket substitution of a reflection-odd pure cochain must be treated separately.

## The remaining symbol

Only $(f,m,l)=(7,7,0),(7,8,1)$ still need attention. The quotient $m>8$ was treated without restriction on $l$. The second family is absent since $17+m>21$. At $m=8,l=1$ apply the [positive-order calculation](README.md#first-family-symbols). There is no separate cohomology, since $t=15-2m$ would be negative. The degree-one quotient has head difference $2m-1+t>10$ before removing the fixed first labels. This leaves only $m=7,l=0$ on the insertion page.

In the reflected order $1,\tau,2$ at resolution index $t$, the weights are
$$
                         (17+t,t+1,2).
$$
Multiplication by $X_{22}$ represents insertion in the lowering quotient by the [same two-position extraction](README.md#the-joining-calculation). There are now two second labels to extract. The total number of first labels minus the number of paths is seven. In the notation of that calculation there are at most five $x$ singletons. The [enumeration](high.py) gives two or three odd paths of length at least three, so the deficit from maximal first count is zero or one. Thus the [two commuting lowerings](README.md#eliminating-two-lowerings) can again be eliminated using a distinguished longer $11$ path. The last lowering $\tau\to2$ has cohomology supported on $x,c$ and longer $11$ words, with at most $10+6<17$ first labels. Hence the same image resolution applies, at weights
$$
                       (17+t,t-j,3+j),\qquad j\ge0 .
$$
The singletons-to-doubleton joining and its six-row Kostant calculation are unchanged. With $s,r$ currents of degrees two and four, and $W$ the list of nonsingletons besides ordinary $12$ doubletons, the formulas become
$$
 \begin{aligned}
 d&=11-h-2s-4r-j-\sum_{p\ \mathrm{in}\ W}(p-1),\\
 a&=7+v+|W|-i_1,\qquad k=3+j-v-i_2-d .
 \end{aligned}
$$
Here $i_1,i_2$ count labels in $W$, $a,k$ are the two exterior singleton exponents, $v$ is the degree in $c$, and $d$ counts ordinary doubletons.

## Point coefficients and transport

Use the same cycle filtration and gauge calculation as in the [first-family test](README.md#transport). At the transport step take the associated graded by derivative degree of the open-path coefficient. Thus the tensor coefficient carries only the linear action, and the currents carry their full Lie derivative. There are no four-form currents in the [list](high.log). Write $w$ for the spatial type before currents and before the additional symmetric strip specified below. The entries are upper bounds from Pieri.

| $h$ | $s$ | Additional strip | Profiles | Types bounded | Maximum $w_1$ | Maximum $w_2$ |
|---:|---:|---|---:|---:|---:|---:|
| 3 | 1 | none | 14 | 140 | 14 | 5 |
| 3 | 2 | none | 1 | 6 | 4 | 4 |
| 4 | 0 | none | 55 | 469 | 17 | 6 |
| 4 | 1 | none | 4 | 22 | 5 | 5 |
| 5 | 0 | none | 14 | 56 | 6 | 6 |
| 5 | 0 | $u+1$ | 23 | 11 | 5 | 5 |
| 5 | 1 | none | 1 | 6 | 4 | 4 |
| 6 | 0 | none | 4 | 22 | 5 | 5 |
| 7 | 0 | none | 1 | 6 | 4 | 4 |

For the first five rows, inserting a quadratic or linear vector leaves $h-1+s$ unrestricted horizontal strips. The insertion supplies at most two boxes and each current contributes one exterior column. Every term satisfies
$$
                         w_{6-h-s}+2+s<9 .
$$
The polynomial insertion argument therefore gives zero on closed cochains.

In the sixth row $u$ is the degree in $b$. The [six-dimensional skew matrix](README.md#a-six-dimensional-skew-matrix) gives only
$$
                (u+1,2,2,0,0),\qquad (u+1,1,1,1,1) .
$$
These are horizontal extensions of $(2,2,0,0,0)$ and $(1,1,1,1,0)$ respectively by $u+1$ boxes. The remaining factors are the determinant from $x^5$ and two exterior triples. Thus the tensor is a summand of a width-at-most-five coefficient times $\operatorname{Sym}^{u+1} E$. The [five-vector theorem with a passive momentum](../seven-transport/five.md) applies. Its current version applies to the seventh row since the width before the current is at most four. At six vectors $w_5\ge1$, so the [six-vector theorem](../eleven-six/) applies. The last row satisfies $5\le9-w_1\le9-w_5\le9$ and is excluded by the [two-row calculation for seven vectors](../seven-transport/two.md). This exhausts the required diagonal at $f=7$. The finite filtration in $f$ now gives the stated kernel result.

Run the profile test in this directory with
~~~sh
python3 -IB high.py | cmp - high.log
~~~
