# Exact threshold in the primary complex on one configuration

Use $D,J,W,W_e,K$ of the [generic fusion theorem](README.md). The
complex is exact at the reciprocal potentials for generic configurations
with **nine or more** waves. With seven or eight waves it fails, by
three or two dimensions respectively. This gives an obstruction on a
single tuple even before requiring the scalar primitive to be one
polynomial on all tuples. It makes no assertion that any particular
physical potential realizes a nonzero obstruction.

| Waves | Scalar columns | Reciprocal dimension | Rank of $D$ | Rank of $J$ | $\dim(\ker J/\operatorname{im}D)$ |
|---|---:|---:|---:|---:|---:|
| 7 | 140 | 189 | 118 | 68 | 3 |
| 8 | 266 | 364 | 236 | 126 | 2 |
| 9 | 462 | 612 | 412 | 200 | 0 |

## A criterion by polynomials of degree at most four

All arguments are in characteristic zero. For $n\ge7$ write
$K=\langle\mathbf1\rangle\oplus S$, where $K$ is the space of
relations on the five-dimensional conserved momenta and
$\dim S=n-6$. By genericity every coordinate difference $z_i-z_j$
is nonzero as a function on $S$. I claim that the dual of
$\ker J/\operatorname{im}D$ is isomorphic to the space of linear
maps $c:S\longrightarrow\mathbb C^n$ satisfying
$$
 \boxed{\quad \sum_i z_i^k c_i(z)=0
 \quad(z\in S,\quad k=0,1,2,3).\quad}                         \tag{1}
$$
Thus for nine waves and below there is a small test, involving
only polynomials on at most three variables.

First take a functional annihilating $D$ and construct its skew array
$x$ by [the triangle lift](README.md#2-lift-a-functional-vanishing-on-the-scalar-image).
This uses only genericity, including full span at every first fusion.
It is valid already at seven waves. With $Q(z)$ the formal edge array
of off-diagonal products $z_i z_j$, the row relations give
$$
 x(ij,Q(z))=(z_i-z_j)B_{ij}(z),\qquad
 B(z)z=z\cdot c(z),\qquad c(z)=B(z)\mathbf1 .
$$
Here $B(z)$ is skew and linear in $z$, and the dot denotes the
entrywise product. Adding a constant to $z$ only changes $Q(z)$
by row relations, so $B(\mathbf1)=0$. Skewness gives successively
$$
 \mathbf1^t c(z)=0,\quad
 z^tc(z)=-\mathbf1^t B(z)z=-z^t c(z),\quad
 \sum_i z_i^2c_i(z)=z^tB(z)z=0.
$$
Finally $0=x(Q(z),Q(z))=\sum_i z_i^3c_i(z)$ by collecting the
unordered pairs. This proves (1).

Two choices of $x$ differ only by triangle circulations with all row
sums zero. They come from alternating three-forms $\omega$ on the
slot space with $\omega(\mathbf1,-,-)=0$. On contraction with $Q(z)$
they change $B_{ij}(z)$ by $\omega(e_i,e_j,z)$, hence leave $c$
unchanged. A functional coming from $J$ has $B=0$ for a descended
choice. Conversely, if $c=0$, the [alternating extension](README.md#3-remove-the-remaining-relations-simultaneously)
applies directly. In fact $B(z)\mathbf1=B(z)z=0$ on all of $K$,
so $a^tB(z)b$ extends to an alternating three-form vanishing on
$\mathbf1$. Subtract its triangle circulations to make $x$ descend
through every $Q(z)$. This proves injectivity on the dual quotient.

## Every obstruction in (1) occurs

Extend $c$ to $K$ by zero on $\mathbf1$. The binomial formula
preserves all four identities. Define the symmetric bilinear map
$$
 Y(z,w)=\frac{z\cdot c(w)+w\cdot c(z)}2 .
$$
Construct $B(z)$ first for $z\in S$, prescribing it as a bilinear
form in its two matrix slots. For $a,b\in S$ put
$$
 a^tB(z)b=\frac23\big(a^tY(z,b)-b^tY(z,a)\big).
$$
Polarization of $z^tY(z,z)=0$ gives
$2z^tY(z,a)=-a^tY(z,z)$, hence $a^tB(z)z=a^tY(z,z)$.
Choose a complement to $K$ in the full slot space. For $a$ in this
complement and $b\in S$ put $a^tB(z)b=a^tY(z,b)$, and use zero on
two complement slots. Prescribe $B(z)\mathbf1=c(z)$ and extend by
skewness. This is consistent by the $k=0$ identity. On the remaining
test vector $\mathbf1$, both $\mathbf1^tB(z)z$ and
$\mathbf1^tY(z,z)$ vanish by the $k=1$ identity. Therefore
$B(z)z=Y(z,z)$. Set $B(\mathbf1)=0$. Both identities now hold
on all of $K$, since translating $z$ by $t\mathbf1$ adds $t c(z)$
on both sides.

Take the formal edge space modulo row sums only. On it prescribe
the second slot of a skew form by
$$
 x(ij,Q(z))=(z_i-z_j)B_{ij}(z).
$$
The right side annihilates row sums by $B(z)z=z\cdot c(z)$.
It is quadratic in $z$ modulo $\mathbf1$, so specifies a linear
functional of $Q(z)$ by the [independence of polarized relations](README.md#1-relations-among-the-edge-forms).
It remains to check skewness on the subspace of quadratics. For
$z,w\in K$, summing over pairs and polarizing $B(z)z$ gives
$$
\begin{aligned}
 x(Q(w),Q(z))+x(Q(z),Q(w))
  &=(z\cdot w)^t(B(z)w+B(w)z)\\
  &=\sum_i(z_i^2 w_i c_i(w)+w_i^2 z_i c_i(z))=0 .
\end{aligned}
$$
The last sum is one third of the coefficient of $t^2$ in the
$k=3$ identity for $z+t w$. Extend $x$ arbitrarily by skewness
on the remaining slots.

At each first fusion $ij$ use its row of $x$ on disjoint pairs,
and the sum of the entries at $ik,jk$ on the merged edge to $k$.
The fused row sums vanish by the original ones. The fused quadratic
relations correspond exactly to $z_i=z_j$ and vanish by the imposed
factor. These rules define a functional on $\bigoplus W_e$. It
annihilates $D$ by skewness on the disjoint pairs and on the three
pairs in every triangle. Its image is the prescribed $c$. This
finishes the proof of the criterion without a dimension assumption
on $S$ beyond the stated genericity.

## Exact ranks

Choose coordinates on $S$, and let $P_i$ be the point of $S^*$
given by restriction of the $i$th coordinate. Write the coefficients
of the linear form $c_i$ as a vector at $P_i$. Equations (1) say
that the sum of directional derivatives along these vectors
annihilates every polynomial of degrees one through four on $S^*$.
Indeed it suffices to test powers of linear forms, whose directional
derivatives give (1) up to the nonzero degree factor. The coefficient
matrix thus has $n(n-6)$ columns and
$\binom{n-2}{4}-1$ rows. Its rank is at most the smaller number.

The [exact checks](low.py) give minors attaining this bound for
$n=7,8,9$. The [receipt](low.json) specifies the points and both
sets of minor indices, starting at zero. In each case deleting any
three of the points still leaves full affine span. Thus the subspace
spanned by the coordinate columns and $\mathbf1$ is a valid $K$,
with no relation among three or fewer momenta.

| Waves | Gradient matrix | Maximal minor |
|---|---|---:|
| 7 | $4\times7$ | $288$ |
| 8 | $14\times16$ | $11943936$ |
| 9 | $34\times27$ | $-122305904640$ |

Nonzero minors give the generic gradient ranks. The nullities are
$3,2,0$. As a separate check the script constructs $W$ and each
$W_e$ by rational elimination of the row sums and polarized relations.
It builds both maps on the complete partition set, verifies $JD=0$,
and recovers the first table. Together with the general theorem this
gives exactness at every $n\ge9$ on a generic single configuration.

~~~sh
python -B low.py | cmp - low.json
~~~
