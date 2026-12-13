# A necessary length for the full period span

Use either [unsplit](arms.md) or [split](split.md) markings.
As in [the sharpness result](sharp.md), name the two depths $2u+1$
and $2v$ and put $H=s+u+v$. For any $k\ge0$ current factors, every
coefficient after removing $\pi^{H+1}$ is a polynomial in $\pi^2$
of degree at most
$$
 \max\left(0,\min\left(s,\left\lfloor
       \frac{H+2k+2}{2}\right\rfloor-u\right)\right).
$$
In particular a full $(s+1)$-dimensional rational span requires
$$
 \boxed{2k\ge s+u-v-2 .}
$$
This holds even allowing all source polynomial coefficients, all
coordinate choices and all lengths up through $k$. Together with
the sufficient length in [sharp.md](sharp.md), it shows that the
required number of insertions grows at least and at most linearly
in the number of squares for fixed arm depths.

## Orientation and local shifts

Traverse from the **odd-depth arm**, regardless of which side of
the ordered graph it occupies. A square traversed backwards uses the
transpose of its outer index matrix. This keeps its determinant and
puts the first closing edge on the incoming pair. Number a square
by $i=u+j$ where $1\le j\le s$ counts from the odd-depth end.
The bare incoming index is $H+7/2-i$ and the outgoing one $3+i$.
Indeed at the odd end the first incoming index is
$H+3-(2u+1)/2$. At the even end the last outgoing index
$3+u+s=H+3-v$ agrees with the fold through $2v$ layers. A split
preserves the folded index. Swapping the two physical ends keeps
$u,v$ tied to the same depths.

Expand $k$ factors by [whole spanning trees](transfer.md).
Write $a,d$ for the numbers of joined boundary pairs among the $k$
forests before and after processing this square. The shifted pole
and closing indices are
$$
 Q=H+k+7/2,\qquad g=Q-i-a,\qquad f=3+i+d .
$$
In fact on a connected prefix with $b$ cycles and $a$ joined bits,
the total number of omissions is $kb+k-a$. The prefix closing
index rises by $a$. On the remaining side, the forest of each tree
has the opposite bit, since exactly one side connects the two
shared vertices. This gives the incoming shift $k-a$. The outgoing
shift is $d$ by the same prefix count.

The four outer edges in square order have additional powers
$b_1,b_2,b_3,b_4$. They count tree omissions, so
$$
 0\le b_j\le k,\qquad \sum b_j=2k+a-d,\qquad
 \min(b_1+b_3,b_2+b_4)\ge a .
$$
The sum follows from the difference of the two omission counts.
Each joined incoming pair forbids keeping both edges to either
specified output vertex. This gives the last inequality.

## Vanishing of the upper coefficient

We show that the completed integral with numerator
$L^H\prod l_j^{b_j}$ on the four unit-index outer edges has zero
$\pi^3$ coefficient whenever
$$
 C=H+2k+3-2i-a-d\le0 .
$$
Use the [same one-square coordinates](sharp.md#reduction-to-a-single-series)
with outer sum one. Thus $F=l_2+l_4$, $G=l_3+l_4$, $L=l_4-FG$.
Expand the four extra powers using
$$
 (l_1,l_2,l_3,l_4)=
 \big((1-F)(1-G)+L,\ F(1-G)-L,\ (1-F)G-L,\ FG+L\big).
$$
Each summand, omitting its integer coefficient, has the form
$$
 L^E F^A(1-F)^{N-A}G^B(1-G)^{N-B},
 \quad E=H+p,\quad N=2k+a-d-p ,
$$
where $p$ additional factors of $L$ were selected.
The residual powers on edges four and one differ by $A+B-N$,
so $|A+B-N|\le k$. Also $p+\min(A,N-A)\ge a$.

First expand the denominator in $L^2$ and integrate the opposite
lengths as in the unshifted proof. The original series is absolutely
integrable. Indeed the binomial series has positive terms before
multiplication by the signed numerator, and the absolute determinant
power is bounded by the sum of the positive bare monomials with these
tree shifts. Each full shifted monomial is bounded by its bare one
before completion since every tree probability is at most one.
The positive cut formula gives convergence on this square.
In what follows we expand the outer powers at **fixed** series index
$n$, and combine all resulting terms before summing in $n$.

Put $I=i+a$, $J=Q-f$ and $D=2k+5-C$.
The rational part depending on $n$ from the opposite lengths
and the integral of $L^{E+2n}$ is
$$
 \frac{\prod_{b=1}^{I-1}(n+b)}
 {(2n+E+1)\prod_{b=0}^{f-1}(n+J+b)}.
$$
The common multiplier $\Gamma(g)\Gamma(f)/\Gamma(Q)$ is rational.
Use the chamber $0<L<F(1-G)$, $F<G$ and substitute
$G/(1-G)=y,\ F/(1-F)=ty$. The remaining integral there is
$$
 \int_0^1 t^{n+A+E+1-I}\,dt
 \int_0^\infty
  y^\mu(1+ty)^{-C}(1+y)^{-D}\,dy,\qquad
 \mu=3/2+k+A+B-N.
$$
Here the inner integral depends on $t$. Since $C\le0$, expand
$(1+ty)^{-C}$ as a polynomial. The resulting angular sum is
$$
 \sum_{b=0}^{-C}
 \frac{\binom{-C}b\mathrm B(\mu+b+1,D-\mu-b-1)}
 {n+A+E+2-I+b}.
$$
Both beta arguments are positive half-integers because
$3/2\le\mu\le2k+3/2$. Every denominator offset lies between $2$
and $I-1$. The lower bound uses $p+A\ge a$ and $i\le H$.
At $b=-C$ the offset is $I-1+A-N$. Thus each angular
denominator cancels a numerator factor.

Include all four chambers by summing this expression at $(A,B)$
and $(N-A,N-B)$, and adding the expressions at $(N-A,B)$
and $(A,N-B)$ with sign $(-1)^E$. These changes invert both
fractions or reflect one, respectively. Every transformed pair still
satisfies the stated bounds, since $A-B$ is the difference of two
other residual edge powers. We check the possible special pole
$n_0=-(E+1)/2$.

* For $E$ even the angular denominators are regular at $n_0$.
  Pair $(A,B,b)$ with $(N-A,N-B,-C-b)$.
  The beta arguments exchange, the binomial coefficients agree and
  the denominators at $n_0$ are opposite. The same pairing works on
  the reflected terms. Thus the angular sum vanishes there, removing
  any double pole.
* For $E$ odd the numerator has the factor $n-n_0$, since
  $C=E+N+3-2I\le0$. A coincident angular denominator could use
  that factor first. Whenever $A+E+2-I+b=-n_0$, pair this term with
  $(N-A,B,-C-b)$. Indeed $-C-b=b+2A-N$ under this equality,
  so the two offsets and both beta arguments agree. Their signs
  are opposite. This cancels every coincident denominator.

After removing a factor $\pi$ from the beta integrals, the combined
rational function of $n$ therefore has only simple poles at negative
half-integers. Absolute convergence of the original series forces its
polynomial part and the sum of its residues to vanish. Shifting each
simple reciprocal sum to the same offset leaves a rational number.
This proves the local vanishing.

Finally each $i$ with $2i\ge H+2k+3$ satisfies $C\le0$ for every
forest choice. Only the earlier squares can add a power of $\pi^2$.
Counting them proves the degree bound. Since $s\ge1$, attaining
degree $s$ forces the stated necessary length.

## Exact checks

The [checker](filtration.py) enumerates all acyclic local choices with
both possible incoming bits, discards components missing the output,
and adds up to three such shifts. It tests the signed tetrahedron by
the [independent momentum recursion](../../k4/period.py) whenever
$H+k\le10$, $1\le i\le H$, $C\le0$.
All 1,914 cases give zero $\pi^3$ coefficient, including
776 at $C=0$. The [receipt](filtration.json) distinguishes nonzero
$\pi$ coefficients and odd powers of the determinant.

~~~sh
python3 -B filtration.py | diff -u filtration.json -
~~~
