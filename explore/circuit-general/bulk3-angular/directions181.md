# A rank jump along the reflection line on graph 181

[Original tensor](current_181.json) · [Compressed path driver](path_few.py) ·
[Support test](directions181.py) · [Counts and witnesses](directions181.json)

On the original twelve vertices, prescribe the balanced charge
$$
      (a,b+t,b-t,-a-2b)
$$
at $8,9,10,11$, with $(a,b,t)\ne(0,0,0)$. Reflection exchanges
9 and 10, hence changes the sign of $t$. The sixteen first
readings span three formal coefficients $1,\zeta(3),\zeta(5)$
off $t=0$. They have rank two at every charge on that line.
Only this coefficient span is asserted.

## Evaluation

The graph involution is $(0\ 1)(3\ 4)(6\ 7)(9\ 10)$.
The 82 incidence and symmetry equations have rank 42. The six
independent slots are $17,23,42,43,44,47$ in zero-based edge-major
order. The three entries per edge use the individual injections
at $8,9,10$ against 11. Of the 48 slots, 21 are positive and
26 negative by rational Euler bounds. The only zero is 21,
as reflection reverses edge $3\to4$ and preserves that injection.

There are 554,828 terms in the original integral minor. The
driver works with the integer polynomial, checking the two
archived density evaluations by clearing denominators in all
resistances and restoring degree 24. It passes one coefficient
at a time to the [series integration](../five-loop-completion/chain_currents.py).
The bare scalar digest is checked before inserting currents.
Star reduction at vertex 2 gives a total of 1,797,597 scalar
terms at level nine. The [two-path contraction](matrix_product.md)
gives 92,108 plane rows. The diagonal terms vanish. No higher
channel remains in any of these first integrals.

## A normal form and three mixtures

Use the bare row $K$ and the two responses on label 0 to
$(a,b,t)=(1,0,0),(0,1,0)$ as a basis of the three channels.
In this basis the full matrix has columns
$$
         (aA+bB+tC,\quad aS+tD,\quad bS+tE),                 \tag{1}
$$
where $A,B,C,S,D,E$ are fixed rational sixteen-vectors.
The receipt checks (1) coefficient by coefficient. The matrix
$U=[A,B,C,S,D,E]$ has rank six. Thus rational combinations of
the original readings can prescribe arbitrary six-tuples of row
coefficients. In particular three combinations give
$$
             \begin{pmatrix}
             t & a & b\\
             b & t & 0\\
             -a & 0 & t
             \end{pmatrix}.
$$
The determinant is $t^3$ and the rank is two for $t=0$ since
$(a,b)\ne(0,0)$ there. Conversely (1) has proportional last two
columns at $t=0$. This proves the full assertion and the sharp
three-mixture bound simultaneously in every characteristic-zero field.
The three mixtures in the receipt use only $0,1,3,4,7,12$.

## Original labels

For a subset of labels restrict all six columns of $U$ to the
selected rows. With the bare row supplied, preserving the full
directional ranks is equivalent to
$$
                \operatorname{rank}[S,D,E]=3.                \tag{2}
$$
On $t=0$ one needs $S\ne0$ and at $(a,b,t)=(0,0,1)$ the
columns $D,E$ must be independent. If then $S$ is in their
span, writing $S=xD+yE$ with $(x,y)\ne(0,0)$, choose
$ax+by=-1$ and $t=1$. The last two columns in (1) become
dependent. Conversely independence in (2) implies exactly the
required ranks. Thus three labels are necessary even with the
bare value.

Without supplying the bare row, (2) is still necessary since all
readings together generate the bare row by current conservation.
On $t=0$ one additionally needs $\operatorname{rank}[A,B,S]=3$.
Indeed $aA+bB$ must never be proportional to $S$ for a nonzero
pair. At $t\ne0$ set $t=1$ by homogeneity. The last two columns
are already independent. A failure is now exactly a solution of
$$
 (a,b,1,s,d,e)^{\mathsf t}\in\ker U,\qquad ad+be-s=0.
                                                               \tag{3}
$$
If the third coordinate vanishes identically on the kernel,
there is no such solution. Otherwise choose one vector with
third coordinate one and a basis with that coordinate zero for
the parallel linear space. This leaves an affine quadratic
equation in at most two variables. In particular no elimination
of the charge at infinity is needed.

The replay reduces $ad+be-ts$ on this affine space by completing
squares in reverse order. A vanishing square pivot with a
nonzero residual linear coefficient gives an immediate rational
zero, choosing the other free variable to make that coefficient
nonzero. Otherwise the remaining form is a constant plus up to
two nonzero multiples of squares. A zero constant gives a rational
solution and a nonzero constant alone gives none. Over the complex
numbers any remaining nonconstant form has a zero. Over the
reals, with nonzero constant, one needs a square coefficient of
opposite sign.

## Odd-degree fields

With one active square the rational test is a perfect-square
test. With two active squares and nonzero constant, homogenize
the equation to a diagonal ternary form. The receipt includes
prime obstructions for some of these forms. For each rational
coefficient multiply numerator by denominator, which changes
it by a rational square. At a trial prime remove even powers so
that valuations are zero or one.

* At two, exclude every primitive solution modulo sixteen using
  the square residues $0,1,4,9$.
* At an odd prime, suppose two coefficients have the same valuation
  and the third has the other one. The negative product of the
  unit parts of the pair must be a square modulo the prime. Indeed
  the least valuation among the three terms of a zero must occur
  at least twice. Only the indicated pair has equal parity, so
  divide by the common power and reduce modulo the prime.

There are 116 classes reaching a ternary test. The trial
primes settle 34 by the preceding argument. For the other
82 use [integer certificates](directions181_conics.json)
on one representative per row space. Cancel common content.
If two entries have common divisor $u$, divide these entries
by $u$ and multiply the third by $u$. This multiplies the
form by $u$ with a compensating rescaling of two variables
by $1/u$. The absolute product decreases. At the end the
entries are pairwise coprime.

* For 44 classes the certificate gives a nonzero integer zero.
  If the homogenizing coordinate is zero, the remaining
  binary part splits over the rationals as two independent
  linear factors, so it represents every rational number.
  In particular there is always a zero in the affine chart.
* For 38 classes remove the indicated square divisors of the
  three entries, obtaining $a,b,c$ in cyclic order. The
  witness is an odd $d>1$ dividing $a$ with
  $\gcd(d,a/d)=1$ and Jacobi symbol
  $\left(\frac{-bc}{d}\right)=-1$. Some prime dividing
  $d$ to odd order therefore gives nonsquare $-bc$. Its
  valuation on $a$ is odd and it divides neither $b$ nor $c$.
  This is the odd-prime obstruction above. The verification
  needs no factorization and no primality oracle.

A homogeneous quadratic form with no nontrivial rational zero
retains this property over every number field of odd degree.
For completeness choose such an extension of minimum degree,
write it using one primitive element of odd degree $d$, and
represent the coordinates by polynomials of degrees below $d$,
dividing out their polynomial common divisor. The evaluated
form is a nonzero polynomial of even degree at most $2d-2$,
since its leading coefficient is the form on the leading vector.
Dividing out the minimal polynomial gives an odd-degree
polynomial of degree at most $d-2$. An odd-degree irreducible
factor would give a smaller example, since the vector has no
common divisor. This is impossible. A real obstruction also
persists because an odd-degree field has a real embedding.

## Exact support counts

Each column counts subsets preserving both ranks in every
nonzero direction. Only the first and last columns supply
the bare value, except that in the last column it can be
formed by conservation on the selected labels alone.
The odd-degree column includes the rationals.

| Labels | With bare | Complex | Real | Odd degree | Padded |
|---:|---:|---:|---:|---:|---:|
| 3 | 479 | 0 | 12 | 108 | 0 |
| 4 | 1,796 | 0 | 298 | 1,036 | 0 |
| 5 | 4,364 | 2,982 | 3,110 | 3,328 | 0 |
| 6 | 8,008 | 6,898 | 6,920 | 6,940 | 39 |
| 7 | 11,440 | 10,593 | 10,595 | 10,595 | 493 |
| 8 | 12,870 | 12,364 | 12,364 | 12,364 | 2,563 |
| 9 | 11,440 | 11,219 | 11,219 | 11,219 | 4,587 |
| 10 | 8,008 | 7,942 | 7,942 | 7,942 | 4,703 |
| 11 | 4,368 | 4,356 | 4,356 | 4,356 | 3,217 |
| 12 | 1,820 | 1,819 | 1,819 | 1,819 | 1,542 |
| 13 | 560 | 560 | 560 | 560 | 518 |
| 14 | 120 | 120 | 120 | 120 | 117 |
| 15 | 16 | 16 | 16 | 16 | 16 |
| 16 | 1 | 1 | 1 | 1 | 1 |

Thus labels $0,1,3$ suffice with the bare value and labels
$0,1,12$ suffice alone over the reals and every odd-degree
field. Over the algebraic closure without the bare value the
minimum is five, attained by $0,1,3,4,12$. With incidence
padding the minimum is six, attained by $1,4,6,10,12,14$.

## Ordered insertions

A selection permits a unit scalar from incidence alone for
every nonzero charge exactly when the complement has the four
sources in distinct components. Indeed, potentials producing
a combination on the selected labels are constant on each
component of the complement. They give all linear charge
functionals exactly under this separation condition. The last
column counts selections satisfying separation and (2). Such
labels carry at least the full first span of each member of
any ordered list of nonzero charges, by inserting the unit
in the other positions. This is a lower bound for longer words.

~~~sh
archive=$(mktemp -d)
python3 -B path_few.py 181 --archive "$archive" | cmp - current_181.json
python3 -B path_few.py 181 --archive "$archive" --worker check | cmp - current_181.json
python3 -B directions181.py | cmp - directions181.json
~~~
