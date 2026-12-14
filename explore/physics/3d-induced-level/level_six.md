# Spin six for the full family of two abelian charges

Use zero superpotential and the relative complex of [Paper II, section
3](../../../papers/II_supercharges/sec3_three.tex), with two chiral
multiplets of charge $(u,v)$, spin six, both flavour charges zero and
matter $R$-charge $1/2$. Let $P$ count the $R$-degree with variable $x$.
Compare the final page at zero bare level with classical cohomology
at **any nonzero** level $k$. If $u\ne0$, put $z=v/u$ and
$$
 F(z)=(z-1)^2(z+1)(z^2+1)^2(z^2-z+1).
$$
Then
$$
 P(E_\infty)-P\bigl(H(Q_0(k))\bigr)
       =\operatorname{ord}_z(F)\,x^2(1+x),                  \tag{1}
$$
where the multiplicity is zero off the roots. For integral charges
with at least one nonzero, the series agree exactly when $u^2\ne v^2$.
The extra dimensions have multiplicity two at $u=v\ne0$ and one at
$u=-v\ne0$. The complex roots in (1) refer to algebraic specialization
of this fixed flavour sector. No charge quantization is assumed for
that extension.

The table uses the triple $(a,b,c)$ for $ax+bx^2+cx^3$.
The first column of series uses zero bare level. In each row the
third page is obtained from that column by subtracting
$\operatorname{rank}d_2\,x^2(1+x)$.

| Condition | $P(H(Q_0(0)))$ | $\operatorname{rank}d_2$ | $\operatorname{rank}d_4$ | $P(E_\infty)$ | $P(H(Q_0(k)))$ |
|---|---|---:|---:|---|---|
| $zF(z)\ne0$ | $(3,20,3)$ | 1 | 1 | $(3,18,1)$ | $(3,18,1)$ |
| $z=1$ | $(3,21,4)$ | 0 | 0 | $(3,21,4)$ | $(3,19,2)$ |
| $z=-1$ | $(3,21,4)$ | 0 | 0 | $(3,21,4)$ | $(3,20,3)$ |
| $z^2+1=0$ | $(3,20,3)$ | 0 | 0 | $(3,20,3)$ | $(3,18,1)$ |
| $z^2-z+1=0$ | $(3,20,3)$ | 1 | 0 | $(3,19,2)$ | $(3,18,1)$ |

When exactly one charge vanishes,
$$
 \begin{aligned}
 P(H(Q_0(0)))&=12x+51x^2+26x^3+x^4,\\
 P(E_3)=P(E_\infty)=P(H(Q_0(k)))&=8x+36x^2+14x^3 .
 \end{aligned}
$$
Exchange the two species if $u=0$. If both charges vanish the
zero-level differential is zero, giving
$11+109x+243x^2+152x^3+21x^4$. At nonzero level only matter
remains and its series is $12x+51x^2+26x^3+x^4$.
In every case the absolute series are obtained by multiplication
by $1+x$, since the undifferentiated ghost gives a second copy
with opposite differential. The equality in (1) is only a graded
dimension comparison at the specified spin and flavour.

## Exact specialization

The [calculation](level_six.py) uses the independent
[relative monomials and Wick formulas](../../../notes/reviews/2026-12-13-d4lift.md).
Rescale the charges to $(1,z)$ as in Paper II. At fixed grade $(R,a)$
where $a$ counts dual fields, write $D=Q_0(0)$, $T=\widehat Q_2$,
$U=\widehat Q_4$. Only the thirty columns of $U$ in grade $(2,4)$
are used. The ordered fan difference is $2/5$ in units of its
bare kernel, giving the two signs of $q_i^5/75$ in the specified
matter order. The construction of $D,T,U$ can use polynomial
interpolation at zero and one. Each connected abelian matter line
has just one species. The ordinary vertices number one, three or
five respectively, so the two coefficients use exactly
$1,z$, $1,z^3$ or $1,z^5$. This step interpolates entries with known
support. All ranks are computed over the polynomial ring.

For nonzero $k$, write $B_j=\partial^jB$. Replace $c_{j+1}$
by the variable $Q_0(k) B_j=k c_{j+1}-\partial^j\sum_iq_i\psi_i\phi_i$.
Filter by total number of these variables and the $B_j$'s. The
differential preserves or raises this number, with the associated
graded equal to the product of the contractible pairs with the
matter quotient. The pair contraction preserves the spin and
neutrality, and the filtration is finite in this sector. Thus setting
the pairs to zero computes the cohomology. The resulting matter
differential is quadratic in the charges and has overall factor
$1/k$. The code evaluates its entries at $z=0,1,-1$ to form this
quadratic at level one.

Specialization does not require a division by an unknown polynomial.
Each sparse matrix is diagonalized over $\mathbb Q[z]$ by elementary
row and column operations. With pivot $p$, subtract polynomial
quotient multiples until the pivot column is clear or a nonzero
remainder has smaller degree. Use that remainder as the next pivot
in the latter case. Once the column is clear, the same step on
the row affects no other row. This process terminates, yielding
isolated pivots and then the zero matrix. Each operation is
invertible after every specialization. No divisibility ordering
of the diagonal is needed. The specialized rank drops by one per
pivot divisible by the corresponding irreducible polynomial,
irrespective of its exponent in that pivot. Across all blocks the
only nonconstant irreducible factors are
$$
 z,\quad z-1,\quad z+1,\quad z^2+1,\quad z^2-z+1.
$$

## Recovering the arrows

Subscripts indicate the source count $a$ at fixed $R$.
Write $M_a$ for the two-step block
$$
 M_a=\begin{pmatrix}D_a&0\\T_a&D_{a-2}\end{pmatrix}.
$$
The replay verifies $D^2=DT+TD=0$ and the nonzero-level
differential squares to zero as polynomial matrices.
The rank of $d_2$ is $\operatorname{rank}M_a-
\operatorname{rank}D_a-\operatorname{rank}D_{a-2}$. Indeed,
after fixing the first output, the remaining variation is
$T_a\ker D_a+\operatorname{im}D_{a-2}$. The analogous test for
$T^2$, with the second diagonal entry now $D$ in grade
$(R+1,a-4)$, gives zero rank on cohomology at every specialization.
After subtracting incoming and outgoing ranks, the sole source of
count at least four for $z\ne0$ is one dimension in $(2,4)$.
There is no such source at $z=0$.

At $R=2$ form the three-step block
$$
 N=\begin{pmatrix}
 D_4&0&0\\
 T_4&D_2&0\\
 U_4&T_2&D_0
 \end{pmatrix}.
$$
Fixing the upper two outputs at zero imposes $D_4X=0$ and
$T_4X+D_2Y=0$. The remaining row evaluates $U_4X+T_2Y$ modulo
$\operatorname{im}D_0$. Lift ambiguity adds $T_2\ker D_2$.
The replay verifies $U D+T^2=0$ on every column at $(1,4)$,
so source boundaries map to zero modulo these changes. There
is no incoming two-loop rank at $(2,4)$. Consequently
$$
 \operatorname{rank}d_4=
 \operatorname{rank}N-\operatorname{rank}M_4-
 \operatorname{rank}M_2+\operatorname{rank}D_2 .
$$
This independently recovers the rank of the
[explicit fourth arrow](fourth.md). For $z\ne0$ the four
ranks on the right, in order, are
$$
 68-2e-b,\qquad67-e,\qquad52-e,\qquad52-e,
$$
where $e$ indicates $z^2=1$ and $b$ indicates
$(z^2+1)(z^2-z+1)=0$. The only two-loop arrow for nonzero
$z$ has source $(2,3)$ and rank one unless $z^4=1$.
After the fourth differential no higher even order has a
possible source, since surviving counts are at most four.
Odd orders vanish by the three-dimensional graph rule.
These ranks and the matter quotient give (1).

The [receipt](level_six.json) records every matrix rank and
its losses. Keys beginning with D, T, S, U and K denote the
classical block, two-step block, square test, three-step block
and matter differential respectively. The remaining digits give
$R,a$ or just $R$ for the matter differential. Polynomial keys
list coefficients in ascending degree.

~~~sh
python3 -B level_six.py | cmp - level_six.json
~~~

## Comparison of representatives

After computing the independent ranks the replay reads
[fourth.json](fourth.json). Moving all ghosts past all odd
matter letters translates the orderings with sign
$(-1)^{N_cN_\psi}$. For each of the five signed minors it
reconstructs the requested rows and columns in that convention,
then verifies the determinant at $n+1$ distinct rational points
including zero. Its size $n$ bounds its degree since each entry
is affine in $z$. The sizes are $2,14,15,3,15$.
The independent fourth operator agrees on all thirty columns.
The three-term incoming preimage, 45-term correction and 50-term
row testing the 93 lift columns satisfy the full polynomial
identities after clearing $3,180z^2,60z$ respectively. In this
test the correction enters the representative with a plus sign,
as in [the charge-ratio proof](fourth.md). In particular the
output multiplied by $180z^2$ is
$-30z(z^4-1)(z^3+1)c_1 c_2 c_3$. This last comparison uses no
rank inference at a generic choice of charges.
