# Excitation threshold and determinant multiplicities

Use the [commutative branch](determinant.md) and its original
fermionic state space $W_N$. Count powers of the holomorphic
position by $q$. This is polynomial degree of line states.
Fix the colour occupations $\lambda=(\lambda_1,\ldots,\lambda_K)$
with total $N$. Here a weight counts how many sites have each
defining colour. In this weight the least allowed degree in
$W_N$ and the degree series of $W_N$ are
$$
 d(\lambda)=\sum_{\substack{i\\\mathrm{colours}}}
                         \binom{\lambda_i}{2},\qquad
 \operatorname{ch}_q W_N[\lambda]
       =\frac{q^{d(\lambda)}}{\prod_{i=1}^K(q)_{\lambda_i}},
 \qquad (q)_s=\prod_{l=1}^s(1-q^l).
$$
Indeed identical colours require distinct nonnegative powers.
The first $\lambda_i$ powers give the minimum, with a partition
of length at most $\lambda_i$ for the excess.

The kernel $L_N$ of the first determinant restriction is a
simple physical module. Its degree series is
$$
 \boxed{\displaystyle
 \operatorname{ch}_q L_N[\lambda]
 =q^{d(\lambda)}
 \sum_{\substack{0\le m\le\min_i\lambda_i\\
                    \mathrm{determinant\ counts}}}
 \frac{(-1)^m q^{\binom m2}}{(q)_m\prod_{i=1}^K(q)_{\lambda_i-m}} .} \tag{1}
$$
There is a positive formula below. In particular for $t$
lines of **each** colour, write $t=(K-1)a+b$, $0\le b<K-1$.
The first degree and the number of states of that weight there are
$$
 \boxed{\displaystyle
 K\binom t2+\frac{t^2+(K-1)a^2+(2a+1)b}{2},\qquad
                       \binom{K-1}{b}.}                          \tag{2}
$$
For $K=3,t=3$ the full fermionic sector begins at degree nine.
The kernel begins at degree sixteen with two states, then
eight at degree seventeen. For $K=5,t=3$ it begins at
degree twenty-one with four states.

## Counting each layer

The kernel at the $m$th stage of [the restriction sequence](determinant.md)
has factors $(\det V)^{\otimes m}$, symmetric centre polynomials
$R_m$ and the singleton kernel $L_{N-mK}$. Its original degree
shift is the degree of the forced divisor (1) there,
$$
 K\binom m2+m(N-mK)=d(\lambda)-d(\lambda-m),
$$
where $\lambda-m$ subtracts $m$ from every occupation.
Hence, if $B(\lambda)=q^{-d(\lambda)}\operatorname{ch}_q L_N[\lambda]$,
exactness gives
$$
 \frac1{\prod_{i=1}^K(q)_{\lambda_i}}=
       \sum_{\substack{0\le m\le\min_i\lambda_i\\
                    \mathrm{determinant\ counts}}}
                    \frac{B(\lambda-m)}{(q)_m}.                   \tag{3}
$$
The common-shift convolution by $1/(q)_m$ has inverse
$(-1)^m q^{\binom m2}/(q)_m$, since their generating series
in a variable $z$ are $\prod_{l\ge0}(1-zq^l)^{-1}$ and
$\prod_{l\ge0}(1-zq^l)$, respectively. This proves (1).

## A rank interpretation of the entire distribution

At $q=1/Q$ for any prime power $Q$, take independent uniform
linear maps of vector spaces over the field of $Q$ elements,
of successive dimensions
$$
                 \lambda_1\longrightarrow\lambda_2
                    \longrightarrow\cdots\longrightarrow\lambda_K .
$$
Then the fraction of the graded trace of $W_N[\lambda]$ carried
by the $m$th kernel in the sequence is exactly the probability
that their composite has rank $m$,
$$
             \frac{\prod_{i=1}^K(q)_{\lambda_i}}{(q)_m}
                         B(\lambda-m).                            \tag{4}
$$
The probability counts the composition, including all
intermediate kernels. In particular its value is invariant
under permuting the dimensions.

To prove this, let $r_1=\lambda_1$, and let $r_i$ be the image
dimension after reaching the $i$th vector space. Given
$r_{i-1}=c$, the next map on that image is uniform. Counting
a full-rank factorization through a space of dimension $r$
and dividing by its general linear group gives the probability
$$
 q^{(c-r)(\lambda_i-r)}
 \frac{(q)_c(q)_{\lambda_i}}
      {(q)_{c-r}(q)_{\lambda_i-r}(q)_r},
 \qquad 0\le r\le\min(c,\lambda_i).
$$
Multiply along the path with final rank $m$. Subtracting $m$
from every dimension and rank leaves every exponent unchanged.
The ratio of the two path probabilities telescopes to
$$
      \frac{\prod_{i=1}^K(q)_{\lambda_i}}
           {(q)_m\prod_{i=1}^K(q)_{\lambda_i-m}} .
$$
The shifted paths end at rank zero. Summing over $m$ gives
(3) for the zero-rank probability divided by
$\prod_i(q)_{\lambda_i}$. The recursion is triangular with
unit diagonal. This proves (4).

At rank zero the telescoping factors give a positive formula
for the formal series itself. Equality on all $1/Q$ implies
the rational-function identity
$$
 B(\lambda)=
 \sum_{\substack{r_1=\lambda_1,\ r_K=0\\
        0\le r_i\le\min(r_{i-1},\lambda_i),\ 2\le i\le K\\
        \mathrm{image\ dimensions}}}
 \prod_{i=2}^K
 \frac{q^{(r_{i-1}-r_i)(\lambda_i-r_i)}}
      {(q)_{r_{i-1}-r_i}(q)_{\lambda_i-r_i}} .                     \tag{5}
$$
For uniform occupations $t$, the successive drops
$l_i=r_{i-1}-r_i$, $2\le i\le K$, are any ordered decomposition
of $t$ into $K-1$ nonnegative parts. The exponent is
$$
 \sum_{\substack{2\le i\le K\\\mathrm{rank\ drops}}}
       l_i(t-r_i)=
 \frac12\left(t^2+
       \sum_{\substack{2\le i\le K\\\mathrm{rank\ drops}}}l_i^2\right).
$$
Moving one unit from a larger to a smaller part strictly
reduces the cost if they differ by at least two. At the minimum
there are $b$ parts $a+1$ and $K-1-b$ parts $a$. Every denominator
has constant term one. This proves (2).

## Lowest colour and a direct check

For general $N=(K-1)s+c$, $0\le c<K-1$, the lowest spin
multiplet of $L_N$ has partition and degree
$$
 ((s+1)^c,s^{K-1-c}),\qquad
                  (K-1)\binom s2+cs .
$$
Indeed [Etingof–Stoica, Theorem 5.10 (ii)](https://arxiv.org/abs/0901.4595v3)
gives the minimal ideal's lowest Specht representation
$((K-1)^s,c)$, with a zero last part omitted. Its least degree
is the total column Vandermonde degree. Column alternation
forces that bound and the Specht polynomial attains it.
A lower degree in the ideal would contradict the lowest-weight
statement. Taking the sign component transposes the shape.
For $N<K$ the formula reduces to $\bigwedge^N V$ at degree zero.
At $N=0$ it gives the empty partition.

The [replay](count.py) also computes the kernel without
Cherednik theory. Fix an ordering grouping like colours.
Divide that spin component by its within-colour Vandermondes.
The remainder is symmetric separately on each colour.
All vanishing conditions are equivalent to setting one
variable of each colour equal to the same $z$, since a repeated
colour already vanishes. No within-colour Vandermonde vanishes
identically on this test locus. On a monomial symmetric function
one selects a distinct exponent in each colour, deletes it
and multiplies by $z$ to the total selected power. Integer
elimination gives [the ranks](count.log). A separate check
enumerates maps over fields of sizes two and three and forms
their products before counting their ranks.
