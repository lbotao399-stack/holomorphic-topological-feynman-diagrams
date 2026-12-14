# Four first measurements over the rationals and five over the reals

[Exact replay](four_readings.py) · [Witnesses](four_readings.json) ·
[The three first tensors](one_square.md)

For each of 144, 95 and 76 take fixed linear combinations of the
sixteen original first responses. Supply the bare row. The combinations
must keep the original rank in every nonzero balanced direction
$(a,b,c,-a-b-c)$ over the working field. The minimum is **four over
the rationals, five over the reals and five over the algebraic closure**.
The coefficients of each combination can be chosen in the working
field. In particular the real lower bound applies to arbitrary real
mixtures. The measurements here may mix edges with different labels.

By the [first-rank calculation](one_square.md), after the bare row
is removed the full pencil has a five-row basis, four columns, and
only ten exceptional projective directions over the algebraic closure.
None of them are rational. Three rows cannot suffice, while the five
basis rows always work. By multilinearity, the determinant of four
fixed combinations is a linear combination of the five quartic
maximal minors. Over an algebraically closed field a quartic
determinant necessarily vanishes somewhere on any projective line
avoiding the ten points. This proves that lower bound.

## Rational combinations

In the basis order of the receipt, take the coefficient vector of
each row in the three charges, listing all four channel coefficients
for $a$, then $b$, then $c$. Clear denominators and divide by positive
content separately in each row. On this primitive basis take the
five maximal minors in lexicographic order of the retained rows.
Their coefficient matrix $A$ uses monomials
$a^{4-t}b^{t-j}c^j$ for $0\le j\le t\le4$ with $t$ increasing first
as the outer index. The transpose of the nonzero rows in the row
Hermite form of $A^{\mathsf T}$ gives an invertible matrix $H$.
The rows of $H^{-1}A$ are integral.

The quartic of coefficient vector $yH^{-1}A$ has no rational
projective zero for the following choices.

| Graph | $p$ | $y$ | Projective zeros modulo $p$, with value divided by $p$ modulo $p$ |
|---|---:|---|---|
| 144 | 13 | $(1,2,9,8,2)$ | none |
| 95 | 11 | $(1,0,1,2,6)$ | $(1,8,5)$ gives 9 |
| 76 | 17 | $(1,0,12,11,1)$ | $(1,3,4)$ gives 8 and $(1,13,16)$ gives 6 |

Test the $p^2+p+1$ points with first nonzero coordinate one.
Every listed zero has zero gradient modulo $p$, so Taylor expansion
shows that no lift is a zero modulo $p^2$. A primitive integer zero
would supply such a lift after rescaling by a unit.

To recover the four measurements, reverse $yH^{-1}$ and multiply
entry $j$ by $(-1)^j$, starting with $j=0$. Scale to the primitive
kernel vector $z$ in the receipt. For the first nonzero $z_i$ use
the four rows $z_i R_j-z_j R_i$ for $j\ne i$, where the $R_j$ are
the primitive basis readings. The signed omitted minors of this
four-by-five row transformation give precisely its kernel up to scale,
so the resulting determinant is a nonzero multiple of the chosen
quartic. The replay also verifies proportionality coefficient by
coefficient.

## A real obstruction using just two points

Here use the **unscaled** five rows after subtracting the bare
multiple that kills the rational coordinate. Let $P$ be the column
of their five quartic minors in the same subset order as above.
Any four successful mixtures would give a determinant $wP$ with
zeros only at the real defects. It must vanish at every defect.
Each such zero is isolated, hence both partial derivatives in the
chart $(a,b,c)=(x,1,h(x))$ must vanish, taking the derivatives
before substituting $c=h(x)$.

Take the first two real roots of the
[eliminant](one_square.md#detecting-an-entire-orbit) in increasing
order. Stack the derivatives of $P^{\mathsf T}$ in $a,c$ at those
two points to get four rows. Append $P^{\mathsf T}$ at a test point
and take the determinant. The signs are as follows.

| Graph | At $(1,1,1)$ | Second point | Sign there |
|---|---|---|---|
| 144 | negative | $(-3,-3,1)$ | positive |
| 95 | positive | $(-1,1,3)$ | negative |
| 76 | negative | $(-3,-3,1)$ | positive |

For each entry the replay reduces the derivatives modulo the
degree-ten polynomial after substitution. It brackets both roots
between rational endpoints separated by $10^{-80}$ and verifies
opposite polynomial signs at each bracket. Rational interval
multiplication, addition and Horner evaluation then enclose each
determinant strictly on the indicated side of zero.

Either sign proves independence of the four derivative rows. Hence
the proposed determinant is proportional to this test determinant
as a quartic. But the two opposite signs are impossible on the
complement of finitely many real projective points. Indeed the
degree is even and the complement is connected, so the sign must
be constant there. This also settles graph 95, where the entire
real defect locus consists of the two points used.

~~~sh
OPENBLAS_NUM_THREADS=1 python3 -B four_readings.py | cmp - four_readings.json
~~~
