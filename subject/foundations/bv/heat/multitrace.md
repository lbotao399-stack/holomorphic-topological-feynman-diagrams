# The dimension obstruction with arbitrary products of traces

**[P+C]** Consider the ordinary cubic Chern–Simons theory on
$\mathbb C^H\times\mathbb R$ with $H=2m>0$, gauge algebra
$\mathfrak{gl}_N$ and the defining trace form. Use the
[ordered heat normalization](README.md) and the invariant
transgression of a homogeneous polynomial $\mathscr P$ in one
matrix variable $X$. As in the [two-trace calculation](unitary.md),
the coefficient multiplying the symmetric polarization is
$1/(2^{H+1}\pi^H(H+1)!)$. Allow any number of traces, complex
coefficients and all local second-order corrections.

* For $N\ge 3H/2$, the local quantum master equation through
  $\hbar^2$ is solvable in this family exactly for $H=2,4$.
* At $H=6$ it is solvable exactly for $N\le4$. There are two
  explicit real solutions at four, up to signs, below.
* For complex semisimple gauge algebras at $H=6$, even with
  **arbitrary translation-invariant local counterterms** in the
  perturbative BV complex, solvability through $\hbar^2$ is
  equivalent to every simple factor being $\mathfrak{sl}_2$ or
  $\mathfrak{sl}_3$.
* The $\mathfrak{sl}_3$ solution extends to every even $H$.

The dimension here counts holomorphic directions. In particular
$H=6$ defines a thirteen-real-dimensional gauge theory. The D8
worldvolume has $H=4$.

## Plane equation

Write $x,y$ for diagonal colours and use the $H$ coordinate momenta
followed by their negatives. The label $i$ denotes an eigenvalue.
Put $u_i=(x_i,y_i)$ and $[u_i,u_j]=x_i y_j-y_i x_j$. For a triple
$i,j,k$ use $\xi=[u_j,u_k]$, $\eta=[u_k,u_i]$, $\zeta=[u_i,u_j]$.
For binary forms $P,Q$ of degree $H$, with coefficients $P_j,Q_j$
of $s^{H-j}t^j$, use the pairing

$$
\langle P,Q\rangle_H=
\sum_{\substack{0\le j\le H\\\mathrm{binary\ coefficients}}}
\frac{(-1)^j}{\binom Hj}P_j Q_{H-j}.
$$

It pairs the $H$th powers of $s x_i+t y_i$ and $s x_j+t y_j$ to
$[u_i,u_j]^H$. In the [theta sum](../../../physics/d8/roots/cartan.md)
each unordered triple supplies twelve ordered root pairs, cancelling
the factor $1/12$. The two polarizations of the tree cancel the
factorials in the chosen coefficient. After the common heat factor
is removed the equation is

$$
\begin{aligned}
0={}&\sum_{\substack{i<j<k\\\mathrm{eigenvalue\ triples}}}
(\xi+\eta+\zeta)^H\\
&+\frac{1}{2(H+1)^2}
\sum_{\substack{1\le i\le N\\\mathrm{trace\ metric}}}
\left\langle(\nabla\mathscr P)_i(sx+ty),(\nabla\mathscr P)_i(sx+ty)\right\rangle_H .
\end{aligned}
$$

This test is necessary since a classical boundary vanishes on
commuting waves. It is sufficient in the transgression family.
Indeed the bare theta and tree representatives have $2H$ first
jets. A graded commutator between two first jets inside an invariant
trace product is exact by the differential of a second jet.
Modulo these commutators each word is an exterior monomial.
Antisymmetrizing the defining colour indices of a product of $k$
words gives its trace product plus terms with fewer traces.
On diagonal matrices the resulting expressions have disjoint
supports for distinct multisets of words, after eliminating
repeated odd words and $k>N$. The former cancel and the latter
are zero by antisymmetrization. This is the
[first-jet injection](../../../physics/d8/roots/stacks.md).
On Cartan first jets, the $SL_H$-invariant part in exterior degree
$2H$ has Young diagram $(H,H)$ on the colour slots, transposed
from the two determinant columns. The plane evaluations span its
dual since they form a nonzero invariant span for the general
linear group of the Cartan. For the traceless theory restrict the
primitive of a centre-independent solution to traceless fields.

## Three factors detect every stable-rank obstruction

Use formal moments
$\sum_{\substack{i\\\mathrm{eigenvalues}}} x_i^a y_i^b$
of degree $a+b>0$. Their products are graded by the multiset of
degrees of the factors. The plane equation is a polynomial in these
moments: each unrestricted independent index sum gives one factor,
and a factor of degree zero is $N$. For the bare sum use $1/6$ times
all ordered triples since the repeated-label terms vanish.

Here is why we can compare the moment coefficients at the stated
finite $N$. The plane polynomial is formally $SL_2$-invariant in
each multiset of degrees. Any component of length $L$ and total
degree $2H$ has at least $2L-2H$ factors of degree one. If there
are more than $H$ such factors, rotate their common degree-one
moment vector to the first axis. Invariance under
$\operatorname{diag}(z,z^{-1})$ is impossible: the remaining
degree cannot compensate the first weight. Hence $L\le 3H/2$.
At $N\ge L$ the terms of a moment product supported on $L$ distinct
labels recover its exponent multiset with a positive multiplicity.
Descending from maximal length proves independence on the entire
space in question.

Retain length three with **each degree strictly below $H$**.
The degrees are $H-r,H-s,H-t$ for $r+s+t=H$ and $r,s,t>0$.
In particular all are at least two. A monomial in three binary
vectors of these degrees which is $SL_2$-invariant is a multiple
of $\xi^r\eta^s\zeta^t$. Indeed the first two vectors with nonzero
minor form a basis, and the three minors are independent on this
chart. Permuting the labels has sign $(-1)^H=1$ for a transposition
together with its permutation of exponents.

Consider two trace monomials of lengths $L_1,L_2$ in the two
gradients. Differentiating a trace of degree $q$ gives the
distinguished eigenvalue to power $q-1$. There are two cases.

* When both differentiated degrees are one, the contracted index
  supplies $N$. Length three requires $L_1+L_2=5$. One side then
  has a single undifferentiated trace of degree $H$.
* Otherwise the contracted index supplies a positive degree, so
  $L_1+L_2=4$. A single trace differentiated on one side already
  supplies degree $H$ to this index. With two traces on each side,
  differentiating a degree-one trace would leave a degree-$H$ factor.

Thus both vertices must be double traces with differentiated
degrees at least two. Write $c_q$ for the coefficient of
$\operatorname{tr}X^q\operatorname{tr}X^{H+1-q}$ for $2\le q\le m$.
In the gradient divided by $H+1$ let the term
$u_i^j u_k^{H-j}$ have coefficient $(-1)^j\binom Hj w_j$,
using binary powers. Differentiating the two traces gives

$$
w_{H-q}=\frac{(-1)^q c_q}{\binom{H+1}q}=-w_{q-1},
\qquad w_{H-1-j}=-w_j\quad(1\le j\le H-2).
$$

The contraction at label $i$ is obtained by taking coefficients
in $[u_i+z u_j,u_i+v u_k]^H=(zv\xi-v\eta-z\zeta)^H$.
The two binomial divisors cancel by polarization, giving $w_s w_t$
times the multinomial coefficient. Cyclically combine the three
contracted positions. The remaining coefficient equation is

$$
1+w_rw_s+w_sw_t+w_tw_r=0,\qquad r+s+t=H,\quad r,s,t>0 .
$$

At $r=1$ this gives $w_s^2=1$ for all $1\le s\le H-2$.
Reflect the square $1\le r,s\le H-2$ by
$(r,s)\mapsto(H-1-r,H-1-s)$. The product $w_rw_s$ is unchanged,
the sum over the square is zero and the separating diagonal
$r+s=H-1$ gives $-(H-2)$. Hence

$$
\begin{aligned}
\sum_{\substack{r,s\ge1,\ r+s\le H-1\\\mathrm{ordered\ pairs}}}w_rw_s
&=-\frac{H-2}{2},\\
0&=\binom{H-1}{2}-\frac{3(H-2)}2
=\boxed{\frac{(H-2)(H-4)}2}.
\end{aligned}
$$

This eliminates all couplings for even $H\ge6$. For $H=2,4$
the [explicit two-trace solutions](unitary.md) supply sufficiency.
The proof also rules out a traceless solution at stable rank,
since any traceless polynomial can be extended by projecting
$X$ to its traceless part before evaluation.

## A solution on three colours in every even dimension

Let $u=\operatorname{tr}X/N$, $Y=X-u\mathbf1$, $p_j=\operatorname{tr}Y^j$.
The $\mathfrak{sl}_3$ solution, also a solution with a decoupled
centre, is

$$
\boxed{\displaystyle
\mathscr P=c\,p_2^{m-1}p_3,\qquad
c^2=4(3/4)^m\frac{(2m+1)^2}{m+2}\binom{2m}{m-1}.}
$$

The Cartan is two-dimensional, so all plane values transform
by the $H$th power of a determinant. For a primitive cube root
$\omega$ of unity choose $x=(1,\omega,\omega^2)$ and
$y=(1,\omega^2,\omega)$. Their trace metric has diagonal zero
and off-diagonal $3$. The triangle has squared area $-27$ and

$$
p_2=6st,\qquad p_3=3(s^3+t^3),\qquad
\mathscr P=3c\,6^{m-1}(s^{m+2}t^{m-1}+s^{m-1}t^{m+2}).
$$

The tree term is
$\langle\partial_s\mathscr P,\partial_t\mathscr P\rangle_H/(3(2m+1)^2)$.
For $m\ge2$ its two summands, after extracting
$(-1)^{m-1}3c^2 6^{2m-2}/(2m+1)^2$, give

$$
\frac{(m+2)^2}{\binom{2m}{m-1}}-\frac{(m-1)^2}{\binom{2m}{m+2}}
=\frac{3(m+2)}{\binom{2m}{m-1}} .
$$

For $m=1$ omit the second term. Cancellation against $(-27)^m$
gives the stated square. At $m=1,2,3$ the positive coefficients
are $3,15/2,63/4$ respectively.

## Central completion and the four-colour exception

Here is a useful identity valid for every even $H$. If
$\partial_u\mathscr P$ is a multiple of
$(\operatorname{tr}X^2)^m$, the plane residual is independent of
both central external components. To see it, shift $sx+ty$ by a
linear form $\ell(s,t)$ times the identity and differentiate the
tree at zero shift. Apart from scalar factors the result is

$$
\sum_{\substack{i\\\mathrm{trace\ metric}}}
\left\langle(\nabla\mathscr P)_i,
(s x_i+t y_i)\ell(\operatorname{tr}X^2)^{m-1}\right\rangle_H
=
\frac1H\left\langle
\sum_{\substack{i\\\mathrm{trace\ metric}}}
(y_i\partial_s-x_i\partial_t)(\nabla\mathscr P)_i,
\ell(\operatorname{tr}X^2)^{m-1}\right\rangle_{H-1}=0 .
$$

The first equality follows from the binary coefficients. The
last sum contracts the symmetric Hessian with an antisymmetric
pair of colours. The identity holds at every shift and the bare
sum uses differences of colours. In particular one can complete
a central derivative $p_2^m$ on traceless fields to the integral
of $(p_2+N u^2)^m$ in $u$.

At $N=4$, $H=6$ take

$$
\begin{aligned}
\mathscr P={}&A p_4 p_3+B p_3 p_2^2\\
&+G\left(u^7+\frac{21}{20}u^5p_2+\frac7{16}u^3p_2^2
+\frac7{64}u p_2^3\right),\\
\partial_u\mathscr P={}&7G(u^2+p_2/4)^3 .
\end{aligned}
$$

Two solutions, each with independent simultaneous reversal of
$A,B$ and reversal of $G$, are

| $A$ | $B$ | $G$ |
|---:|---:|---:|
| $28/3$ | $-91/3$ | $320\sqrt3$ |
| $182/3$ | $-343/6$ | $160\sqrt{21}$ |

For an exact check on traceless planes put $D=7G/64$. The
three reduced coefficient equations from the traceless plane
polynomial are

$$
\begin{aligned}
0&=-270A^2+352D^2-1270080,\\
0&=-270AB-312D^2+1070160,\\
0&=-2160B^2+1840D^2-4774560 .
\end{aligned}
$$

The first and third determine the squares. Squaring the second
and multiplying out gives
$4D^4-40425D^2+94539375=0$ and the two rows above.
For $D=0$ the three equations are inconsistent. These two
traceless degree-seven monomials form the full basis at four by
Newton identities.

The [replay](verify_multitrace.py) checks sufficiency directly
before using the central identity. A determinant-one change
of binary variables puts the two central coordinates in the
form $(u,0)$. Eliminate the last traceless entry in each list.
The two degrees in $(x_1,x_2,x_3,u)$ and $(y_1,y_2,y_3)$ are
both six. Take the nonnegative integer points of sum six in
each list, giving $\binom93\binom82=2352$ tests. They determine
the entire polynomial: eliminating the last variable leaves a
simplex grid where products of binomial polynomials form a
triangular evaluation matrix with unit diagonal. Homogeneity
extends equality off the two affine hyperplanes. Both solutions
and their sign changes give zero everywhere. This is an existence
test for the stated solutions, without a classification claim
for other central couplings at four.

## Excluding all higher ranks at $H=6$

Ranks one and two have no distinct triple and the zero polynomial
suffices. For $5\le N\le8$ use the necessary equations with both
external colours traceless. In the expansion in powers of $u$
only the following two parts enter the gradient on these fields,

$$
\begin{aligned}
\mathscr P|_{u=0}&\in\operatorname{span}\{p_7,p_5p_2,p_4p_3,p_3p_2^2\},\\
\partial_u\mathscr P|_{u=0}&\in\operatorname{span}\{p_6,p_4p_2,p_3^2,p_2^3\}.
\end{aligned}
$$

Omit a monomial containing a trace of degree above $N$. The
result is a basis by the free generators of the symmetric
polynomials of traceless eigenvalues. For the derivatives in
$Y$ before imposing tracelessness write $P_i=\partial_{Y_i}\mathscr P$
and $P_{\rm tr}=\sum_{\substack{i\\\mathrm{eigenvalues}}}P_i$.
The numerator of the tree term is

$$
\sum_{\substack{i\\\mathrm{trace\ metric}}}\langle P_i,P_i\rangle_6
-\frac1N\langle P_{\rm tr},P_{\rm tr}\rangle_6
+\frac1N\langle\partial_u\mathscr P,\partial_u\mathscr P\rangle_6 .
$$

Evaluate on fifty explicit integer planes per rank, generated
with the fixed seed in the replay. The table gives rational
row ranks in the quadratic monomials and the constant. The last
column uses the original coupling variables over $\mathbb Q$.

| Algebra | Coefficients | Row rank | Reduced Gröbner basis |
|---|---:|---:|---|
| $\mathfrak{sl}_4$ | 2 | 3 | $1$ |
| $\mathfrak{gl}_5$ | 6 | 7 | $1$ |
| $\mathfrak{gl}_6$ | 7 | 11 | $1$ |
| $\mathfrak{gl}_7$ | 8 | 14 | $1$ |
| $\mathfrak{gl}_8$ | 8 | 16 | $1$ |
| $\mathfrak{gl}_9$ | 8 | 16 | $1$ |

In the last two cases a rational linear combination already
equals one. Since each plane is necessary, this unit ideal
excludes every complex solution. At $N\ge9$ the stable argument
applies independently.

## The full semisimple test at $H=6$

The [translation and minimum-degree argument](semisimple.md)
extends with six holomorphic and seven odd directions. The
holomorphic local quotient injects into the translation quotient
by the same Koszul resolution. In the difference of dilation
and total phase weights, every missing real differential costs
one and each missing antiholomorphic differential costs two.
Thus the zero-difference test uses full-wedge representatives.
The odd-loop contact with one such insertion vanishes.

On Cartan inputs the remaining free colour is fixed by the torus
and lies in the Cartan. Insertion of a zero-momentum colour in an
invariant closed cochain vanishes on commuting waves: the colour
is a sum of commutators, whose insertions are exact by Cartan's
formula. Each arity $k$ therefore has degree at least $k-1$
after eliminating the last momentum. At equality it is multilinear
and vanishes on setting the sum of the momenta to zero. Replacing
the last free momentum by the negative sum gives separate terms of
distinct multidegrees, forcing antisymmetry with every other slot.
Thus $k-1\le6$. At arity twelve and degree twelve in the tree,
$k+l-2=12$ forces both vertices to have arity seven and one
six-dimensional determinant each. The colour polynomial is
Weyl-invariant and symmetric since the determinant accounts for
the entire alternating character. This step removes any rotation
or homogeneous-derivative assumption on the original correction.

For type A the traceless tests above are decisive. For
$B,C,G_2,F_4,E_7,E_8$ the Weyl group contains the negative
identity, excluding every odd polynomial. For $D_n$, $n\ge4$,
the only odd degree-seven possibilities are the Pfaffian times
the quadratic at $n=5$ and the Pfaffian at $n=7$. Their gradients
vanish on the first coordinate two-plane. In all these excluded
cases a simple factor of rank at least two has nonzero bare
[Cartan sum](../../../physics/d8/roots/cartan.md).

For $E_6$ use coordinates $(x_1,\ldots,x_5,z)$ of metric
$\operatorname{diag}(1,1,1,1,1,3)$ from the
[quintic calculation](semisimple.md). Put
$p_j=\sum_{\substack{1\le i\le5\\\mathrm{coordinates}}}x_i^j$
in this paragraph. The $D_5$ subgroup gives the nine candidates

$$
\left(\prod_i x_i\right)p_2,\quad
\left(\prod_i x_i\right)z^2,\quad
zp_6,\quad zp_4p_2,\quad zp_2^3,\quad z^3p_4,\quad z^3p_2^2,\quad z^5p_2,\quad z^7 .
$$

The reflection subtracting $(p_1+3z)/4$ from each coordinate
has constraint rank eight, leaving the vector
$(-8,-24,0,-2,1,-6,1,-3,9)$. On the planes represented by
$(1,t,0,0,0,0)$ and $(1,t,t,0,0,0)$ the sole derivative is in
the $z$ direction. With $k=1,2$ respectively it equals

$$
-1+k t^2+(3k^2-2k)t^4+(k^3-2k^2)t^6 .
$$

The two binary norms including the inverse metric are both
$32/45$. The ordered root sums divided by twelve are $51/4$
and $627/4$, respectively. No common coefficient cancels both.

A test with external colours in one simple ideal cannot contract
a free colour in another ideal by invariance there. Both terms
scale by the same inverse metric factor. Conversely one can sum
the independent solutions. This proves the semisimple assertion.

## Exact replay

From the repository root with SymPy and python-flint,

```sh
python subject/foundations/bv/heat/verify_multitrace.py
```

[Output](multitrace.log). The grid check includes all central
legs. The stable sum is checked after collecting its individual
quadratic terms for every even $H$ from four through one hundred.
