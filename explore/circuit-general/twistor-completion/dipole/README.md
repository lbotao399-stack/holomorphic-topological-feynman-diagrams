# One balanced dipole realizes the five-spoke period space

Use [twistor graph 435](../cases/case_435.json) in its original edge
order. Change only the momenta at vertices 5 and 6, with a rational
parameter $x$,
$$
 \lambda_5=(-2+x,3,-2),\qquad \lambda_6=(-1-x,-1,2).
$$
All other momenta, including the hub, remain fixed. Write $K(x)$ for
the bare integral. For **every** rational $a$ and nonzero rational $h$,
$$
 \operatorname{span}_{\mathbb Q}\{K(a+jh):0\le j\le4\}
 =\mathbb Q+\mathbb Q\zeta(3)+\mathbb Q\zeta(5)+\mathbb Q\zeta(7).
$$
For $h=1$ the first **four** values suffice, for every rational $a$.
Even **any four distinct integers** work, with no spacing condition.
At each fixed finite insertion order the same equality holds for the
span of the original current moments at these sources. No independence
of the real zeta values is needed.

## Integration along the line

Only five of the fifteen chord-current rows of the original Jacobian
depend on $x$, one for each chord in the first holomorphic direction.
Each is affine in $x$ by the linearity of the grounded current solve.
The resistance polynomial, its chain integral and the final period thus
have degree at most five in $x$. The [tree expansion](../../twistor-wheel-periods/README.md)
also proves integrability of the coefficient polynomials term by term.

The [full coefficient matrix](polynomial.json) has six rows indexed by
ascending powers of $x$ and four columns ordered by
$1,\zeta(3),\zeta(5),\zeta(7)$. In particular the leading coefficient is
$$
 [x^5]K(x)=
 \frac{15660878620668229}{237027409920000}
 +\frac{82025059807}{489888000}\zeta(3)
 -\frac{240181909}{1524096}\zeta(5)
 -\frac{86579}{840}\zeta(7).
$$
The coefficient matrix is obtained by interpolating the four channels
at $-2,-1,0,1,2,3$. This defines a polynomial representation of the
real integral by the degree bound, regardless of uniqueness of the
representation. The independent evaluation at $-3$ agrees in every
channel. Before integration, the integer reconstruction of every one
of the 387,632 reciprocal coefficients satisfies the sixth-difference
identity, after applying the common denominator.
The determinant of the four evaluation rows at $0,1,-1,2$ is
$$
 -\frac{680862342320472980061954015530327364966856740870203}
 {10115692056411980199588129669120000000000}.
$$
The inverse in the certificate gives explicit rational combinations
isolating the four periods.

## Why the rank persists

Let $A$ be the six-by-four rational coefficient matrix. Its four column
polynomials are independent by the displayed determinant. Two integral
row vectors annihilating $A$ are recorded in [the modular certificate](arithmetic.json).
The exact products are checked before reduction. Modulo seven the rows are
$$
 \begin{pmatrix}1&5&2&6&4&0\\2&4&3&1&0&4\end{pmatrix}.
$$
Write $L$ for the action of these two integral rows on a polynomial's
coefficient column, with zero padding through degree five. On $1,x$ their
determinant is $1$ modulo seven.

If five evaluation rows have rank less than four, a nonzero rational
combination of the four column polynomials vanishes at all five points.
It must be proportional to their monic degree-five root polynomial.
Thus the product of primitive integral linear factors for these five
roots is killed by $L$.

Write the five points as $(b+jc)/d$ for $j=0,\ldots,4$ with coprime
triple $b,c,d$ and $d>0$. If $7$ does not divide $d$, the product
reduces up to a unit to $\prod_{j=0}^4(x-u-jv)$ with
$u=b/d,\ v=c/d$ in the field of seven elements. The certificate evaluates
both rows for all 49 pairs. In no case do both vanish, including $v=0$.
If $7$ divides $d$, at most one of $b+jc$ is divisible by seven.
After making each factor primitive, at least four factors reduce to
nonzero constants and the fifth reduces to a nonzero polynomial of
degree at most one. This contradicts the invertible first minor.

For four consecutive points $a,a+1,a+2,a+3$, any polynomial of degree
at most five vanishing at the points is a linear combination of their
primitive product $P$ and $xP$. For denominators prime to seven take the
monic product modulo seven. In order of the seven residues of $a$ the
determinants of $(L(P),L(xP))$ are
$$
 2,\ 3,\ 1,\ 4,\ 5,\ 5,\ 2.
$$
If the reduced denominator of $a$ is divisible by seven, $P$ reduces
to a nonzero constant and the first minor again suffices. This proves
the rank claims. A rational left inverse of each evaluation matrix
recovers all four periods as actual real numbers.

There is also a short proof for arbitrary four distinct rational
shifts whose reduced denominators are prime to three. The two **integer**
rows of $L$ reduce modulo three to twice the fourth and fifth coefficient
functionals, numbering from zero. The product $P$ of primitive root
factors has unit leading coefficient. On $P,xP$ the determinant therefore
reduces to $4([x^4]P)^2\ne0$. The
[independent verification](../../../../notes/reviews/2026-12-13-routes.md)
checks the reductions and the original current convention.

## All fixed current orders

Vertex 7 has only two incident edges, numbered 4 and 9 from zero, both
incoming. In the convention that outward current sums to the source,
$y_4+y_9=-\lambda_7$ with $\lambda_7=(1,3,-3)$ independent of $x$.
For any fixed sequence of holomorphic indices $i_1,\ldots,i_r$ sum
the inserted integral over all ordered edge choices from these two
edges. The sum is exactly
$$
 (-1)^r\lambda_7^{i_1}\cdots\lambda_7^{i_r}K(x).
$$
The multiplier is a nonzero rational number. This proves the lower
inclusion even with the edge choices restricted to this pair and
the indices fixed. The [wheel reduction](../transfer.md) proves
the upper inclusion for all original edges. This is a span statement
over the indicated edge words and source values.

## Replay

Run from this directory with the parent directory's dependencies.

~~~sh
python compute.py
python verify.py
python arithmetic.py | diff -u arithmetic.json -
~~~

The first command repeats the strict height, independent scalar,
original density and rational chain checks for all seven points.
For reconstruction from scratch use **python compute.py --write**
with an empty temporary checkpoint directory. The point at zero always
uses the original census case. None of the six new source evaluations
is counted as another graph.
