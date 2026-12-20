# Colour channels and the two choices at a pole

Use the [cluster quotient](fusion.md) with exchange character
$\sigma$, common cluster size $j\ge2$ and two blocks of sizes
$j,b$ where $b=j$ or $1$. Let $u,v$ be their centres, $r=u-v$
and $C=(ju+bv)/(j+b)$ the total mean. Work first in polynomial
gauge. A superscript on a partition below denotes transposition
only when explicitly stated.

For $\sigma=1$ the two-block colours decompose by Pieri into
the irreducibles indexed by
$$
 (j+b-l,l),\qquad 0\le l\le b .
$$
For $\sigma=-1$ transpose every partition. Omit shapes with
more than $K$ rows. Each allowed colour occurs once in the
tensor product. The following entries multiply its full
irreducible space.

| Block sizes | Channel | Polynomial image | After division by $\phi$ |
|---|---|---|---|
| $j,j$ | $l$ | $r^l\mathbb C[C,r^2]$ | $r^{l-j}\mathbb C[C,r^2]$ |
| $j,1$ | $0$ | $\mathbb C[C,r^2,r^3]$ | $r^{-1}\mathbb C[C,r^2,r^3]$ |
| $j,1$ | $1$ | $r\mathbb C[C,r]$ | $\mathbb C[C,r]$ |

In the middle row the pole is allowed, but the constant
coefficient in $r$ must vanish. In polynomial gauge this is
the derivative condition
$(\partial_u-j\partial_v)F|_{u=v}=0$ on that channel.
For two singletons before any additional marking impose just
the original spin exchange. In a larger system a new cluster
can require [extra identifications](global.md).

## Exact image

By Schur–Weyl duality it suffices to take the isotypic
polynomials for the indicated symmetric-group shape. The sign
character transposes the spin shape, so the polynomial shape
is always $(j+b-l,l)$. On the chosen component taking
$S_j\times S_b$ invariants in that Specht representation gives
one line. A column-alternating vector in any copy of this
shape is divisible by the differences across the $l$ two-box
columns. Translation to the mean isolates the power of $C$,
so relative degree less than $l$ is absent. The Specht
polynomial
$$
 \prod_{\substack{1\le i\le l\\\mathrm{paired\ boxes}}}
                   (x_i-x_{j+i})
$$
restricts to $r^l$. Averaging in the two blocks does not change
this restriction. The orbit generates the Specht copy. Thus
contracting with the matching spin representation gives a
nonzero restriction in this degree.

For $b=j$ exchange of the blocks acts on the invariant line by
$(-1)^l$ from this polynomial. The centred quadratic power
sum restricts to $jr^2/2$. This proves the first row.
For $b=1$ and $l=0$ there is no invariant relative linear
polynomial. The centred second and third power sums restrict to
$$
 \frac{j}{j+1}r^2,\qquad \frac{j(1-j)}{(j+1)^2}r^3 .
$$
They generate every relative degree except one. For $l=1$ use
$x_i-x_{j+1}$ and
$(x_i-C)^2-(x_{j+1}-C)^2$, which restrict to $r$ and
$(1-j)r^2/(j+1)$. Both belong to copies of the reflection
representation. Multiplying by the quadratic power sum
gives every degree from one onwards. The pair factor in
$\phi$ is $r^j$ or $r$ respectively.

## Independent calculation from the double pole

In the two-block spin space $\Omega_{12}$ sums the
transpositions between the two groups. The full transposition
sum acts by the sum of the contents, the column number minus
the row number of each box. Subtracting the two internal
transposition sums gives the eigenvalue
$$
 \sigma\big(j b-l(j+b-l+1)\big).
$$
In potential gauge the relative kinetic coefficient in
$t_{2,0}$ is $\epsilon_2(1/j+1/b)$. Divide by this coefficient.
For $b=j$ the relative equation at zero eigenvalue is
$$
 \left(\partial_r^2-\frac{(j-l)(j-l+1)}{r^2}\right)f=0,
 \qquad f=r^{l-j}\ \text{or}\ r^{j-l+1}.
$$
The spin projection and the pole in (4) of
[the coproduct calculation](fusion.md) are both needed for
the factor $(j-l)(j-l+1)$. The first exponent is selected by
the polynomial quotient. The second has opposite parity.
For symmetric blocks the [matrix model](matrix.md) selects
the second exponent after its own change of gauge.

For $b=1$ the relative operators on channels $0,1$ are
$\partial_r^2-2/r^2$ and $\partial_r^2$. The respective
exponents are $-1,2$ and $0,1$. The middle row of the table
has exactly the missing constant term needed for stability.
Indeed on a relative monomial of degree $d$ the coefficient
of $r^{d-2}$ is $(d+1)(d-2)$. It kills $r^{-1}$ and
$r^2$, whereas a constant would give $-2r^{-2}$.
