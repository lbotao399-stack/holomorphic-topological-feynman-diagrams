# The exact dimension of a radial path before angular summation

[Contraction](matrix_product.py) · [Rank checks](matrix_product.json) ·
[Three-link spectral convention](../zigzag-angular/spectrum.md)

The Mellin calculation for a path uses one reciprocal polynomial
at each of two arguments. Its value depends on integer powers
along the path and at the interior vertices. We determine the
dimension spanned by those products for **every path length**
and use it to contract two paths in the original five-loop
first-current calculation.

## Path convention and count

Let the level $q$ be an integer at least three, $n=q-2$ and
$\ell\ge1$ the number of links. The link powers $a_i$ and the
interior radial powers $d_i$ are integers in $[1,q-1]$.
Starting at $h_0=0$ and taking $d_0=0$, use the intervals
$$
 I_i=[h_{i-1}-d_{i-1}+1,h_i],\qquad
 h_i=h_{i-1}-d_{i-1}+q-a_i,\qquad 1\le i\le\ell.
$$
Intervals contain their integer endpoints. Shift all by
$-h_\ell$ and let $H$ be their multiset union after the shift.
Require $\max H-\min H\le n$ for the open Mellin strip.
For three links this is exactly the
[implemented multiset](../zigzag-angular/spectral.py).
Equivalently the shifted intervals have positive lengths at
most $n+1$, the last right endpoint is zero, and each right
endpoint minus the following left endpoint is between zero and
$n$. To reconstruct powers, translate the first left endpoint
to one, subtract each length from $q$, and add one to each
interior endpoint difference.

Put $D_H(x)=\prod_{r\in H}(x-r)$ with multiplicities.
For two independent indeterminates $u,v$, the rational span of
$$
             \frac{1}{D_H(u)D_H(v)}
$$
has dimension, with $L=(\ell-1)n$,
$$
 \boxed{\displaystyle
 \binom{L+2}{2}+n\left[\binom{L+2}{2}-\binom{L-\ell+2}{2}\right].} \tag{1}
$$
A binomial coefficient with top less than two is zero.
In particular three links give $8n^2+3n+1$.
The statement concerns the input to angular summation.
Further relations may hold after the angular integral.

## The space at one minimum

Write $\min H=-k$, so $0\le k\le n$.
Moving through the intervals from a minimum to the last
endpoint, no step right can skip an integer. A step between
intervals is always weakly leftward. Thus every integer of
$[-k,0]$ occurs and at least $k$ steps inside intervals go
right, giving $|H|\ge k+\ell$. No positive integer occurs in
the last interval. Consequently $D_H$ divides
$$
 B_k(x)=D_{[-k,0]}(x)\,D_{[-k,n-k]}(x)^{\ell-1}.
$$
The quotient has degree at most $L$. The products at this
minimum therefore lie in the space with denominator
$B_k(u)B_k(v)$ and symmetric numerator of degree at most $L$
in each variable.

All that space occurs. Use $[-k,0]$ as the last interval and
any $\ell-1$ nonempty subintervals of $[-k,n-k]$ for the others,
ordered by weakly decreasing left endpoints as we go toward
the last. Each right endpoint is at least the following left
endpoint, and their difference is at most $n$. These are
admissible paths with the prescribed minimum.

To see the span of one subinterval $J$, write $D=D_{[-k,n-k]}$.
The polynomials
$$
           \frac{D(u)}{D_J(u)}\frac{D(v)}{D_J(v)}
$$
form a basis of all symmetric numerators of degree at most
$n$ in each variable. Indeed, evaluate at all unordered pairs
of integers $r\le s$ in the interval. Only $J$ containing
$[r,s]$ contribute, and $J=[r,s]$ gives a nonzero value.
This triangular matrix has size $\binom{n+2}{2}$, the required
dimension.

The symmetric polynomials of degree at most $b$ in each variable
have basis $(u+v)^i(uv)^j$ for $i+j\le b$. Their leading
monomials in lexicographic order are distinct and their count is
$\binom{b+2}{2}$. For $b=L$ split each basis element into
$\ell-1$ such products of degrees at most $n$ in the two generators.
This proves the fixed-minimum assertion, including the empty
product when $\ell=1$.

## Successive overlaps

Add the spaces in order of increasing $k$. For $k>0$ all
earlier denominators are regular at $u=-k$ and $v=-k$.
An element in the intersection must have a numerator divisible
by $(u+k)^\ell(v+k)^\ell$. Conversely every such numerator
already gives an element of the preceding space, since
$$
 \frac{B_{k-1}(u)}{B_k(u)}
 =\frac{(u-(n-k+1))^{\ell-1}}{(u+k)^\ell}.
$$
The change of denominator leaves degree at most $L-1$ in each
variable after cancellation. The dimension of the overlap is
$\binom{L-\ell+2}{2}$. Summing gives (1).

## Exact contraction before the two-path integral

For three links write $c_H(r,j)$ for the coefficient of
$(x-r)^{-j}$ in $1/D_H(x)$. The coordinates used in the
calculation are
$$
        (-1)^{|H|}c_H(r,i)c_H(s,j),\qquad (r,i)\le(s,j).
$$
Uniqueness of partial fractions in each variable gives the
same dimension as in (1). The sign includes the dependence
on $|H|$ of the
[Mellin residues](../zigzag-angular/spectral.py).
After translation to final endpoint zero, every other factor
of an ordered pair of residues depends only on $q,r,s,i,j$ and
the logarithmic order. Both ordered terms of an off-diagonal
pair are retained. Hence every linear dependence of the signed
vectors holds for the complete path numerators, including the
reflection exchanging 0 and 1 when required.

For each side the script forms the integer matrix of these
vectors as columns, using one common denominator. It computes
pivot columns and verifies the matrix equality with the pivot
matrix times its rational coordinate array, clearing denominators
before multiplication. In an unreflected product, symmetry
allows a pair to be returned to its original sides before
selecting pivots. For each power of the remaining distance
factor write $W$ for the matrix of signed scalar weights from
the [two-path reduction](../zigzag-angular/paired.py).
If $T_1,T_2$ give the two coordinate arrays, the new weights are
exactly $T_1 W T_2^{\mathsf t}$. Only pivot numerators require
angular summation.

The replay compares a weighted sum of **all** entries in each
of the four level-three and level-four tables on $V7_0,V7_2$
against direct expansion, 5,564 input entries in total.
It independently checks the lower bounds in (1) for three
links through level ten by reducing signed columns modulo 1009.
At level nine there are 3,872 distinct shifted multisets and
rank 414. The optional archived test on graph 185, slot 17,
replaces path families of sizes 530 and 73 by 91 and 25
respectively. It matches every one of 17,743 plane rows with
the original calculation.

~~~sh
python3 -B matrix_product.py | cmp - matrix_product.json
python3 -B matrix_product.py --archive /tmp/htf185
~~~
