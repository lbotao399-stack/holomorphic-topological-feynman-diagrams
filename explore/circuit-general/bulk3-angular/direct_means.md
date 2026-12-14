# Arbitrary powers of the direct reading and ordered response rank

[Degree-five certificates](direct_means.json) · [Exact checks](direct_means.py)

In each of the ten graphs below let $T$ inject a unit at the tail
of original edge 15 and withdraw it at the head. Write $Z(S)$
for the response on edge 15 to charge $S$, and $\rho=Z(T)$.
Multiply the original signed measure by a polynomial $P(\rho)$.
For $j=0,1,2$ write
$$
       \nu_j=105\int_0^1 x^{2+j}(1-x)^4 P(x)\,dx.
$$
Here $105=1/B(3,5)$. For $\nu_0\nu_2\ne0$ put $m=\nu_1/\nu_0$.

**Theorem.** On each graph there is a nonzero polynomial in $m$
of degree at most **26**, nonvanishing at $3/8$, with the following
property. If $m$ is neither 0 nor 1 nor a root, all ordered lists
of at least two nonzero balanced charges on $8,9,10,11$ give
five independent formal coefficient rows as the original edge in
each slot varies. This holds over any characteristic-zero field.
The five coefficients refer to $1,\zeta(3),\zeta(5),\zeta(3)^2,\zeta(7)$.

| Graphs | First labels selected in the proof | Direct edge |
|---|---|---|
| [76](one_square.md), [90](z5_quadratic.md) | 0, 1, 3, 7, 15 | $10\to11$ |
| [95](one_square.md), [96](z5_quadratic.md) | 0, 1, 3, 10, 15 | $9\to10$ |
| [127](z5_quadratic.md) | 0, 1, 7, 10, 15 | $9\to10$ |
| [144](one_square.md) | 0, 1, 7, 11, 15 | $9\to10$ |
| [149, 156](z5_end.md), [151](unit_151.md) | 0, 1, 7, 10, 15 | $8\to9$ |
| [157](z5_end.md) | 0, 1, 7, 11, 15 | $8\to9$ |

In particular take the actual two-label word $P=x^i(1-x)^{N-i}$,
$0\le i\le N$, using the reverse orientation of a neighbouring
segment for $1-x$ as in the [dipole identities](dipole_words.md).
Here $m=(3+i)/(8+N)$. For every $N$ on a fixed graph, all but
at most 26 choices of $i$ work for every ordered list at once.
All ten graphs have this property simultaneously for all but
at most 260 choices. On $i=3r,N=8r$ there are no exceptions.
For fixed $P$ on slots preceding the variable directions this
conclusion only concerns coefficient rank. It does not assert
equality of the weighted and original moments. The roots of the
exception polynomials have not been enumerated.

## Reduction to a linear mean

Fix all resistances except the direct one $t$. The numerator is
$t^4$ times a polynomial independent of $t$ by the
[chain calculation](chain_omissions.md). Write the denominator
as $(A+tB)^8$. Then $\rho=A/(A+tB)$, and its conditional law
has density $105x^2(1-x)^4$. The tree expression makes every
response affine in $\rho$ at fixed exterior. The direct response
is $\rho$ times a linear form in $S$ independent of $t$, since
every contributing tree contains edge 15. For an exterior
reading at $T$, the factor is $1-\rho$, since sending $t$ to
zero routes the entire dipole along edge 15.

Normalize by $\nu_0$. All first rows are affine in $m$. The
direct first row scales from the unweighted one by $8m/3$.
The square $Z(S)^2$ scales by $6\nu_2/\nu_0$. These statements
also hold as identities of formal coefficient rows. To fix the
evaluation convention, expand the original bare, first and quadratic
integrals by the [finite evaluation theorem](README.md) with the
direct identities of the linked calculations. For an affine
conditional response its two coefficient rows can be obtained
from its unweighted and once $\rho$-weighted integrals by the
invertible moment matrix with first row $(1,3/8)$ and second row
$(3/8,1/6)$. Use these rows for all $P$ by the conditional formula.
Use linearity and pointwise conservation to insert constants.
No independence assertion for period values is needed.

Remove the bare line by rational row operations and take the
five listed rows $Y$ with four remaining columns. Use coordinates
$S=t'T+uE+vF$, where $E,F$ complete $T$ to a rational basis of
balanced charges. Divide out the nonzero scalar factors on the
direct first row and square. The direct first row now depends only
on $u,v$ since $Z(T)=\rho$ gives a multiple of the bare row.
For the square discard the terms containing $t'$ by a row
operation. Indeed the unweighted cross term with one $T$ is
$4/9$ times the unweighted direct first reading by the beta law.
The remaining square row $J$ is a quadratic in $u,v$ independent
of $m$. In $Y$ only the first four rows vary, each having the form
$$
        (1-m)t' A_j+u B_j(m)+v C_j(m),                     \tag{1}
$$
with $B_j,C_j$ affine. This reduction is valid for all the
allowed means independently of the higher moments of $P$.

## A full matrix at the known mean

First set $m=3/8$. The original first pencil after removing the
bare line has five independent rows of linear forms. The replay
checks that these are spanned by the five chosen labels. By the
linked first calculations, their rank drops from four to three on
exactly ten projective charges and nowhere else. Those calculations
also give rank four on adjoining $J$ at every such charge.

Use temporarily the original charge coordinates $(a,b,c)$ with
fourth charge $-a-b-c$. Let $\Delta_j$ be the five signed
four-row determinants of $Y$, omitting row $j$. In degree five
form the following 25 rows in the 21 monomial columns.

* The 15 products of a coordinate and a $\Delta_j$.
* The ten determinants of three rows of $Y$ and the last row $J$.

The first 15 span dimension 11. They vanish on the ten charges.
Evaluation at the ten charges has rank ten even on cubics.
Indeed in the chart $(a,b,c)=(x,1,h(x))$ the ten degree-three
monomials give a nonsingular matrix of coefficients modulo the
degree-ten polynomial. This check uses the full field and so
holds after splitting into the ten embeddings. Multiplication by
$b^2$ gives the same evaluation rank for quintics.

For an independent test row take $b^2(0,0,0,1)$ in place of $J$.
The exact replay gives rank 21 for the 25 rows. Thus its last ten
rows evaluate with rank ten at the exceptional charges. Replacing
the test row by $J$ scales the ten entries at each exceptional
charge by a nonzero scalar. Both rows are nonzero modulo that
three-dimensional first space, and the quotient has dimension
one. Hence the actual 25 rows have rank 21 as well.
Changing the charge coordinates and adding multiples of first
rows to $J$ preserves the span, since the additions give linear
multiples of the $\Delta_j$.

## Removing the four relations

Now let the mean vary. Denote the $25\times21$ matrix by $G$.
The four columns of $Y$ give four linear relations among the
first 15 entries of the list of quintics by cofactor expansion.
Write their coefficient matrix as $C$, of size $4\times25$ with
last ten columns zero. Thus $CG=0$. The receipt verifies rank
four for $C$ at the known mean.

Over the rational function field in $m$, the two matrices have
complementary ranks. Therefore for each four-set $D$ among the
first 15 positions,
$$
                \det G_{\overline D}=\pm R\,\det C_D          \tag{2}
$$
with a single nonzero rational function $R$. To see this, pick a
nonsingular $C_D$, write the four dependent rows of $G$ in terms
of the other 21 using $CG=0$, and expand determinants.
One may choose $D$ nonsingular at the known mean, so $R$ is
nonzero there.

In fact $R$ is a polynomial. For an irreducible factor let $k$
be the minimum order of the four-column minors of $C$. If $k=0$
use (2) with such a minor. Otherwise each coefficient of every
$\Delta_j$ is divisible by the factor to order at least $k$,
by multilinearity in its rows. Therefore all the determinants on
the left have order at least $11k$. Choosing the minimum on the
right proves divisibility of $R$ to order at least $10k$.
Thus wherever $R$ does not vanish, $C$ has full rank and $G$
has rank 21. The maximal minors of the six response rows cannot
all vanish at any projective charge there, since their multiples
span every quintic.

## Degree 26

Let $q_j$ count positions in $D$ belonging to $\Delta_j$.
Among all 25 rows, any specified first response occurs in 18,
namely 12 coordinate products and six determinants involving $J$.
Removing $D$ leaves $14+q_j$ occurrences. The only four responses
depending on the mean have linear coefficients. For the degree
count, homogenize $m$ with a variable $w$ in each of those four
responses. Then (2) is homogeneous of degree
$56+\sum_{j=1}^4 q_j$ on the left, and its minor on the right
has degree $\sum_{j=1}^4 q_j$, numbering the four varying rows
first. The divisibility argument also works for homogeneous
polynomials in $(m,w)$, including the factor $w$. Thus $R$ has
degree at most 56 in $m$.

Finally replace $(1-m)t'$ in (1) by an independent coordinate
and call the polynomial of this new matrix $\widetilde R$.
It too is a polynomial by the same proof and is nonzero at
$3/8$. On changing back put $c_0=1-m$ and let $h$ count the
omitted positions where the multiplying coordinate is $t'$.
Each degree-five column scales by $c_0$ to its exponent of
$t'$, with total exponent 35 over the 21 monomials. The $5-h$
retained multiples by $t'$ require one inverse factor each.
The complementary minor of $C$ scales by $c_0^h$. Hence
$$
               R=(1-m)^{35-(5-h)-h}\widetilde R
                 =(1-m)^{30}\widetilde R .
$$
This gives the degree bound 26.

## From a repeated charge to all lists

Away from the stated exceptions the five first rows together
with the direct square have rank four after removing the bare
line, for every projective charge. Two distinct first-rank
defects cannot share the same three-space. Otherwise the
corresponding annihilator kills the first rows on their whole
joining line. Its value on $J$ is a binary quadratic, which has
a projective zero over the algebraic closure. This contradicts
the matrix certificate. Consequently two distinct directions
already suffice using first rows alone. Repeated directions use
the direct square. Sum readings around a site of nonzero charge
and divide by that charge to insert the constant one at each
unused position. This proves the assertion for every ordered list.

~~~sh
python3 -B direct_means.py | cmp - direct_means.json
~~~
