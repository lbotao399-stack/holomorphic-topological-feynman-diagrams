# A theta charge with a sharp test for every list of directions

For the two-loop theta in the
[source conventions](../../explore/circuit-general/source-support/README.md)
there is a full-rank charge for which the bare and all first
moments vanish. This example has an exact criterion at **every**
word length, with each direction prescribed.

Order the three paths $A,B,C$ as
$(0,2,3,1),(0,4,1),(0,5,1)$, oriented in path order.
Use edge indices $0$ through $6$ in that order, positive
resistances $t_i$ and ground vertex 5. Let $L$ be the grounded
unit-conductance Laplacian and $e_j$ the coordinate vector
at vertex $j$. Take the source matrix
$$
                         (L e_2, L e_4, e_2),
$$
balancing each column at 5. For a rational direction $w$ write
$Y_e(w)$ for the electrical current on edge $e$ under the source
obtained by multiplying this matrix by $w$. Put
$$
             f(w)=w_1+w_3/2,\qquad g(w)=w_2 .
$$

**Test.** Given any list of nonzero directions $w_i$, there are
original edges, with repetitions allowed, making the integrated
product of the corresponding currents nonzero if and only if
$$
                f(w_i) g(w_j)\ne0\quad\text{for some }i\ne j .
$$
For an empty or singleton list the condition fails. Every word
containing a zero direction vanishes as well.

## Voltage calculation and orientation

Write $a,b,c$ for the total resistances along $A,B,C$, in that
order, $U=ab+bc+ca$, and $d=t_1-t_0$, $h=t_4-t_3$. At unit
resistances choose the three routing columns
$$
 (-1,1,0,0,0,0,0),\quad
 (0,0,0,-1,1,0,0),\quad
 (-1,0,0,0,0,1,0).
$$
These give the prescribed divergences at every resistance.
For a scalar combination let $F_e$ be the corresponding routing
and $v_P=\sum_{e\in P}t_e F_e$ on path $P$. The electrical solution
adds to each $F_e$ on $P$ the same number
$$
 Z_P=\frac1U\sum_{Q\ne P}R_{P,Q}(v_Q-v_P),
$$
where $R_{P,Q}$ is the total resistance of the third path.
Indeed the shifts sum to zero and the three corrected voltages
are equal.

Take cycles $B-C,A-C$ in that order. The grounded incidence
rows stacked above them give determinant $16$, fixing the sign.
With the volume rows ordered by component and then cycle,
the [calculation](2026-12-13-theta-charge.py) verifies **all seven**
signed polynomial cofactors. Multiplying the individual current
entries by $U$ before the determinant, the minor omitting edge $j$
is
$$
                   (-1)^j t_j U^4\,2dhc.
$$
Thus the radial density is $2dhc/U^5$, nonzero when $dh\ne0$.

## All ordered second moments

At fixed path totals, the signed numerator is odd under each
of the two independent swaps $0,1$ and $3,4$. In the first
path voltage $v_A=d w_1-t_0w_3$, the coefficient of $d$ at
fixed $t_0+t_1$ is $f(w)$. In $v_B$ the coefficient of $h$
is $g(w)$. No other dependence on these two odd variables
occurs. In particular every edge current is affine in $d,h$
and contains no product $dh$. Its two coefficients are
$$
   f(w)\,p_P/U,\qquad g(w)\,q_P/U,\qquad
   p=(-b-c,c,b),\quad q=(c,-a-c,a).
$$
Consequently the test is necessary even at arbitrary order.
For a nonvanishing integral at least one factor must supply
a $d$ and a different one an $h$.

Write $K$ for integration against the signed density. For edges
$e$ on $P$ and $e'$ on $Q$ the entire second answer is
$$
 K[Y_e(w)Y_{e'}(w')]
   =\frac{ f(w)g(w')M_{PQ}+g(w)f(w')M_{QP}}{12960},
 \qquad
 M=\begin{pmatrix}
 -4&14&-10\\
 2&-6&4\\
 2&-8&6
 \end{pmatrix}.
$$
Indeed the path shares have simplex volume factor $a^2bc/2$ and
normalized averages $a^2/6,b^2/3$ for $d^2,h^2$ respectively.
The first coefficient in the numerator thus comes from the
projective integral
$$
 \frac1{18}\int \frac{a^4 b^3 c^2 p_P q_Q}{(ab+bc+ca)^7}.
$$
Set $c=1$. For powers $a^i b^j$ in the numerator, integrating
$a$ and then $b$ gives
$(5-i)!(5-j)!(i+j-6)!/6!$.
For example $P=Q=C$ gives $i=5,j=4$, and the mixed moment
of the first two components on edge 5 is $1/2160$.

The matrices $M$ and $M^{\mathsf T}$ are independent.
Accordingly any pair meeting the test has some nonzero
second moment. To reach the full word, choose at every other
position a vertex whose prescribed directional source is
nonzero. Such a vertex exists by source rank three. The signed
sum of the incident currents divided by that source equals one
pointwise. Multiplying the chosen second moment by these sums
proves sufficiency on expanding the product.

## Direct integral check

The [receipt](2026-12-13-theta-charge.json) uses the original
current polynomials. For a monomial $\prod t_e^{m_e}/U^q$, put
$k_P=\sum_{e\in P}(1+m_e)$. The three simplex integrals followed
by the same two beta integrations give
$$
       \frac{\prod_e m_e!}{\prod_P(k_P-1)!}
       \frac{\prod_P(q-1-k_P)!}{(q-1)!}.
$$
The replay checks $\sum_P k_P=2q$ and $k_P<q$ individually for
461 different monomial inputs. In fact each additional current
numerator uses at most one resistance from each path, increasing
$q$ by one. These strict inequalities therefore persist at
every word length. The bare value and all 21 first entries are zero.
Of the 441 ordered second entries 196 are nonzero, and the
matrix has rank four.

~~~sh
python3 -B 2026-12-13-theta-charge.py | cmp - 2026-12-13-theta-charge.json
~~~
