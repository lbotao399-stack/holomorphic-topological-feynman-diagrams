# Distance coordinates for the product of two radial paths

[Exact contraction](paired_basis.py) · [Small tests](paired_basis.json) ·
[First currents](paired_basis_large.json)

After [Mellin compression](matrix_product.md), a separate reduction
is available in the two squared distances of the angular problem.
It preserves the numerator as a polynomial before any integration.

## Polynomial coordinates and sharp degree

Write $z,b$ for the conjugate arguments in the
[three-link formula](../zigzag-angular/spectrum.md). Treat them as
independent polynomial variables, with
$$
 A=zb,\qquad E=(1-z)(1-b),\qquad W=z-b .
$$
For every integer $n\ge0$, polynomials of degree at most $n$ in each
of $z,b$ have the following unique expression
$$
 P(A,E)+W Q(A,E),\qquad \deg P\le n,\quad \deg Q\le n-1
$$
with total degrees on the right. A negative bound forces zero.
These bounds are sharp, even for products of any prescribed number
of factors whose separate degree bounds sum to $n$.

To prove this split the polynomial into the even and odd parts
under $z\leftrightarrow b$. Logarithms and other angular symbols are
held fixed as coefficients. For $j\ge0$ and $m>0$ the paired monomials
$z^{j+m}b^j\pm z^jb^{j+m}$ become $A^j R_m$ and $A^j W S_m$,
respectively. Both sequences satisfy
$$
 H_m=(1+A-E)H_{m-1}-AH_{m-2}\quad(m\ge2),\qquad
 (R_0,R_1)=(2,1+A-E),\quad(S_0,S_1)=(0,1).
$$
Indeed the roots of $t^2-(1+A-E)t+A$ are $z,b$. The diagonal
$z^jb^j$ gives $A^j R_0/2$. Since $j+m\le n$, the recurrence gives
both degree bounds. Conversely every displayed term lies within
the original separate bounds, and the two dimensions are
$\binom{n+2}{2}$ and $\binom{n+1}{2}$, adding to $(n+1)^2$.
Surjectivity proves uniqueness. Multiplication uses
$W^2=(1+A-E)^2-4A$. A product of powers of $A$ attains the even
bound. For $n\ge1$ replace one factor $A^d$ with $d>0$ by $WA^{d-1}$
to attain the odd bound.

## Paired paths

For integer $q\ge3$ keep the power and convergence restrictions of
the three-link calculation and the proper face tests of the full
graph. The first path denominator is
$A^{q-2}E^{q-1}W^{2q-3}$. Use $U=\log A$, $V=\log E$, and
$F,G,K$ for the three angular functions of
[the original path routine](../zigzag-angular/multiply.py). Let
$g,k$ denote the reflected functions for $G,K$. The implementation
converts the coefficients of $1,V,F,G,K$ separately, checking their
exchange signs $-, -, +, -, +$ exactly. Powers of $U$ are retained
and the common multiplier $E^{q-1}$ on the last four terms is a
single monomial. Reflecting the second path sends
$$
 (A,E,W,U,V,F,G,K)\longmapsto(E,A,-W,V,U,-F,g,k).
$$
The odd exponent $2q-3$ gives one further minus sign.

Take the maximum extra distance power $m$ across the original
summands before cancellation. For power $d$ multiply the numerator
by $E^{m-d}$ in the ordinary product and $A^{m-d}$ in the reflected
product. For common integer denominator $D$ of the compressed
weights the factor is $(-1)^{q-1}/(D(2q-2)!)$.
As in [the plane reduction](../zigzag-angular/paired.py), the final
denominator exponents in order $A,E,W$ are
$$
 (2q-4,2q-2+m,2q-4)\quad\text{or}\quad
 (2q-3+m,2q-3,2q-4)
$$
respectively. One can leave $W^2$ unreduced during the sum, then
compose with $zb,(1-z)(1-b),z-b$ once. The polynomial identities
show that the final numerator agrees term by term, including
coincident powers and signs. The angular prescription and the
choice of integration contour are unchanged.

## Reproduction

For both layouts at $q=3,4$ the test uses every entry in its power
table with weight $(-1)^j(j+7)^3/91$, starting at $j=0$. It compares
each participating basis numerator and the full product with the
original expansion. For $q=9$ it rebuilds the scalar and plane hashes
from two earlier first-current calculations. The compressed counts
include a zero placeholder to retain the maximum distance power.

| Graph | Slot | Grouped weights | Compressed entries | Expanded terms | Plane rows |
|---|---:|---:|---:|---:|---:|
| 182 | 17 | 15,890 | 7,228 | 75,220 | 19,386 |
| 171 | 22 | 276,071 | 64,612 | 78,863 | 20,305 |

Run in this directory. The second test uses scalar archives generated
by [path_few.py](path_few.py) under `$archive/htf182` and
`$archive/htf171`. Either plain JSON or its gzip copy works.

~~~sh
python3 -B paired_basis.py | cmp - paired_basis.json
python3 -B paired_basis.py --archive "$archive" | cmp - paired_basis_large.json
~~~
