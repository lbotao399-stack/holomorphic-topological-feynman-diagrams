# Mixed moments and the two triangular systems

This checks the [fixed-source construction](../../explore/circuit-general/source-support/fixed.md)
and adds the mixed coefficient over the full three-parameter
[shared-edge family](2026-12-13-glue.md).

Use the ordered edges $03,01,02,14,42,13,23$ and second charges
$0,u,v,-t-u-v,t$, with a unit first dipole on $03$.
Write $Y_{ab}^j$ for the current of component $j$ on $a\to b$.
Let
$$
  x=t+u+v,\quad z=u-v,\quad L=t^2+3z^2,\qquad
  A^j=Y_{01}^j-Y_{02}^j-Y_{14}^j .
$$
In the signed single-block integral the result is
$$
 M=\int A^1Y_{03}^2
   =t x(x^2-L)\left(\frac{781}{1814400}-\frac{\zeta(3)}{2800}\right).
$$
Also $\int (Y_{01}^1+Y_{02}^1)Y_{03}^2=\tfrac12\int Y_{03}^2$.
Indeed the sum in parentheses is $1-Y_{03}^1$, and the simplex
factor ratio is $\mathrm B(3,4)/\mathrm B(3,3)=1/2$.
Writing $P=\int Y_{14}^1$, the two channel rows have determinant
$$
  [P,M]=-\frac{t^2 x(x^2-L)(7x^2-L)}{72576000}.
$$

The [replay](2026-12-13-fixed-branch.py) computes the full original
tree expansion. It solves each unimodular tree incidence system
to form the polynomial currents $U Y$, with $U$ the tree-complement
polynomial. For the bare numerator at level five it takes the
six-row volume determinant using $UY$ and omitting the first edge,
and divides exactly by the first resistance times $U^3$. Multiplying
by two polynomial readings gives level seven. The terminal integrals
use the angular sum, independently of the two-loop cuts.
Every answer has total degree four in the three charges, since only
three volume rows and one inserted current use the second direction.
The degree-four grid on $t=1$ has monomial determinant $47775744$.
The [receipt](2026-12-13-fixed-branch.json) records the homogeneous
polynomials checked on three further triples.

## Finite sums in the gluing argument

Now take $u=v$ and $t=1$. For $x\notin\{0,1,-1\}$ rational, put
$$
 r=\frac{3x^2-1}{3(7x^2-1)},\qquad
 F_k(r)=\sum_{j=0}^k\binom{4m+1}j r^j .
$$
For $k$ second readings of $A$ and the other $m-k$ readings of
$Y_{14}^1$, choose the $j$ shorted terms among the $k$ factors.
The $k-j$ remaining potential insertions must go bijectively to
the $k-j$ even flows of $A$ by terminal reflection. The bijections
give $(k-j)!$, so the combinatorial factor is $k!/j!$.
The simplex denominator contributes
$(4m+1)!/(4m+1-j)!$ relative to $j=0$. The normalized diagonal
is therefore $F_k$.

For $0<k<m$ switch one of those $A$ readings to direction one
and one $Y_{14}$ to direction two. The latter must contribute its
potential term, since the other terms cannot supply enough odd
factors. There are now $\binom{k-1}j$ shorted choices and still
$(k-j)!$ bijections. Normalizing by $(k-1)!$ yields
$kF_k-rF_k'$. This covers the failure of the first diagonal
at $m=2,k=1,x=1/2$. The two cannot vanish together because
$$
 (1+r)F'_k=(4m+1)F_k-(4m+1-k)\binom{4m+1}k r^k.
$$
The replay counts all choices through twelve blocks.

## The last diagonal

A rational root of $F_m$ must be $-1/q$ for some positive integer
$q$, by positivity and constant term one. The root would force
$x^2=(q+3)/(3q+21)$. For $q\ge14$ the terms omitted from the
binomial expansion decrease in magnitude. Bounding the first
omitted binomial coefficient by evaluating $(1+y)^{4m+1}$
at $y=1/3$ shows that the first omitted term divided by the full
value is at most
$$
          \frac4{q-1}\left(\frac{256q^3}{27(q-1)^4}\right)^m<1 .
$$
The last ratio decreases with $q$ and is less than one already
at fourteen. For $1\le q<14$, the only rational square occurs
at $q=9$. Even $m$ then gives a negative tail. For $m=1,3,5$
the integers $9^m F_m(-1/9)$ are $4,92,144$.
For odd $m\ge7$ the first omitted term divided by the full sum
is $\binom{4m+1}{m+1}9^{3m}/8^{4m+1}>3/2$. It exceeds $3/2$
at seven, and the ratio of successive values exceeds one by a
polynomial inequality with positive coefficients in $m-7$, recorded
in the receipt. Since the next term is smaller by a factor greater
than three, the positive tail exceeds the full sum. This verifies
the last diagonal without an upper limit on block count.

~~~sh
python3 -B 2026-12-13-fixed-branch.py | cmp - 2026-12-13-fixed-branch.json
~~~
