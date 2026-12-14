# A comparison of whole sets of paths at common resistances

Use the two electrical flows of the [paired detector](../paired/README.md)
and their [strand simplices](sweep.md#simplex-decomposition). Keep the
absolute currents $X_e,Y_e$ of the [pencil test](strand_paths.md).
Here the two orientations can use **different paths**. A simultaneous
test of all edges on those paths produces a square multiplicity in the
volume formula.

## The bypass inequality

Say $e$ contains $f$ horizontally if $e\ne f$ and in the horizontal
orientation a path runs from the tail of $e$ through $f$ to the head of
$e$. Define vertical containment with the other orientation. Let $E,F$
be nonempty sets of edges such that, for every $e\in E,f\in F$,
$e$ contains $f$ horizontally and $f$ contains $e$ vertically.
The two common paths of the pencil test imply these conditions with
singleton sets, including when the vertical orientation is reversed.

Write $x_i,y_j$ for the horizontal and vertical strand masses. On the
horizontal strand $i$ let $m_i$ be the number of $F$ edges, and on the
vertical strand $j$ let $n_j$ be the number of $E$ edges. Necessarily
$$
 \boxed{\left(\sum_{e\in E}X_e\right)\left(\sum_{f\in F}Y_f\right)
 \ge \left(\sum_i m_i^2 x_i\right)\left(\sum_j n_j^2 y_j\right).} \tag{1}
$$

Indeed put $S_F$ equal to the maximum, over horizontal strands, of
the sum of potential drops $t_f X_f$ on their $F$ edges. Define $S_E$
vertically, using $t_e Y_e$. Both are positive. For every $e\in E$
we have $t_eX_e\ge S_F$. The portion of a maximizing strand from
its first to its last $F$ edge extends to a path from the tail of
$e$ to its head by the two containment hypotheses for those edges.
Concatenation yields a path since the orientation has no directed
cycle. Similarly $t_f Y_f\ge S_E$ for all $f\in F$.

Put $R_f=X_f/Y_f$. On each horizontal strand $i$ the sum of $R_f$
over its $F$ edges is at most $S_F/S_E$, by the last drop bound.
By Cauchy–Schwarz on this strand,
$$
             m_i^2\le\frac{S_F}{S_E}\sum_{f\in F\text{ on }i}\frac1{R_f}.
$$
Multiply by $x_i$ and sum. The last double sum becomes
$\sum_f X_f/R_f=\sum_f Y_f$. Interchanging the two roles cancels
the drop ratio and proves (1).

The $E$ edges have mutually disjoint horizontal path sets. A path
containing two of them successively would force the same $f\in F$
to lie in two successive intervals in a topological order. Nor can
a horizontal strand contain both $e\in E$ and $f\in F$, since $f$
lies within the interval of $e$. The corresponding vertical assertions
hold with $E,F$ exchanged. In particular both sets have cardinality at
most six. The [enumeration](strand_bypass.hpp) forms the bipartite
relation of two-way containment. To list each complete pair of
nonempty subsets once, fix the smallest element of $F$, take every
nonempty subset $E$ of its neighbors, then adjoin to $F$ any larger
common neighbors. There are at most $19\cdot63\cdot64$ choices.

## Four independent sums

Represent the two lists of uniform strand masses by independently
normalized lists of seven unit exponential variables. The normalizing
sums cancel in (1). The preceding disjointness shows that the four
factors are now independent. In either direction the quotient of its
left factor by its right factor has the form
$$
      \frac{G_a}{W},\qquad W=\sum_{k=1}^6 k^2 G_{b_k},
$$
where $G_j$ is a sum of $j$ independent exponentials of mean one,
with fresh variables at each occurrence. Here $a$ is the number
of strands crossing an edge of the left set, and $b_k$ the number
with multiplicity $k$ on the right. Thus $a\ge1$ and
$1\le\sum b_k\le7-a$.

The [probability routine](strand_bypass.py) uses partial fractions
$$
 \mathbb E e^{-zW}=\prod_k(1+k^2z)^{-b_k}
                =\sum_{i,r} A_{i,r}(1+iz)^{-r}.
$$
All $i$ are positive integer squares through 36 and $r$ is at most the
pole order. Extract the coefficients by Taylor expansion of the remaining
factors at $1+iz=0$. The common denominator has degree at most six,
so checks at $z=0,\ldots,7$ independently determine the identity.
Each summand corresponds to $W=iG_r$ with signed weight $A_{i,r}$.
This follows directly by Laplace transformation, or by convolving the
integer gamma densities. Both directions use finite sums.

For a horizontal summand $(a,i,r)$ and a vertical summand $(b,j,s)$
put $L=ij$. The probability of failure in (1) for these summands is
$$
 \Pr\left(\frac{G_a}{G_r}<L\frac{G_s}{G_b}\right).
$$
Transform both ratios by $x\mapsto x/(1+x)$ to obtain beta variables
of parameters $(a,r)$ and $(s,b)$. With $n=a+r-1$ the distribution
function of the first is $\sum_{d=a}^n\binom nd t^d(1-t)^{n-d}$,
as seen by differentiation. Conditional on the second variable $u$
the threshold is $t=Lu/(1+(L-1)u)$. Hence the probability is
$$
 \frac1{B(s,b)}\sum_{d=a}^n\binom nd L^d
 \int_0^1\frac{u^{s+d-1}(1-u)^{b+n-d-1}}{(1+(L-1)u)^n}\,du .
$$
Here $B(s,b)=(s-1)!(b-1)!/(s+b-1)!$. For $L=1$ the integrals are
beta values. Otherwise put $w=1+(L-1)u$ to integrate a rational
Laurent polynomial from 1 to $L$. This leaves rational numbers and
$\log L$. Factor $L$ into twos, threes and fives. For $d=2,3,5$
use $\log(d/(d-1))=2\operatorname{arctanh}(1/(2d-1))$, together with
$\log4=2\log2$. At argument $z$ use 48 terms with remainder between
zero and $2z^{97}/(97(1-z^2))$. The full signed sum is bounded from
both sides before rounding its lower bound down to millionths.

The [input list](strand_bypass.pairs) gives pairs of base-eight
indices with digits $a,b_1,\ldots,b_6$ from least to most significant.
The program checks that every requested probability is present.
The bound of 1709 on the number of indices follows by distributing
at most six units between $a-1$ and the six $b_k$, then removing the
seven choices with all $b_k$ zero.

## Joint exclusion with shared exponentials

For each pair of sets, mark the horizontal and vertical exponentials
in the numerators separately from those in the denominators. The
event that (1) holds is increasing in its numerator variables and
decreasing in its denominator variables. Take a list of tests in which
no variable occurs twice in the same role. Then
$$
   \Pr(\text{every test passes})\ \le\ \prod_i\Pr(\text{test }i\text{ passes}).
$$
For the first event and the intersection of all remaining events, any
shared variables enter in opposite directions. This implies nonpositive
covariance. First average out variables exclusive to either side,
which preserves monotonicity in the shared variables and factors
conditionally by independence. For a single shared variable, twice
the covariance is
the expected product of the differences on two independent samples,
which is nonpositive. For more independent variables use conditional
covariance and induction, as averaging out the last variable preserves
all other monotonicities. Apply the bound to the remaining events in
turn to get the product.

The implementation forms a list of tests ordered by decreasing
individual excluded probability, preserving enumeration order on ties
of the rounded fractions. Starting from each possible first test,
scan the list once, retaining a test if both roles are still free.
Compute the excluded lower bound from the product by starting at the
first probability and adding each next probability times the remaining
fraction, rounding each increment down to millionths. Take the largest
result or the [prior test](strand_paths.md) if larger. The program uses
28 bits for the two roles on the fourteen variables and checks its
512-test working bound on every pair of simplices sent to the routine.

## All assignments

The [receipt](strand_bypass.json) checks the original 9,716 assignment
rows against the pencil calculation before using the new tests.
The individual bypass bounds remove at least
$5357188505211/10^6$ additional product cells by volume. The product
bound adds at least $886362254257/10^6$ more. Together these improve
54,723,817 distinct product cells.

Use the resulting residual widths with the same $1/720^2$ factor,
[shift vectors](strand_four.md#integrated-bounds) and strict leading
interval as before. This gives
$$
 -2337308/1000<c_2<2337306/1000,\qquad
 -281096/1000<c_4<281096/1000 .
$$
The [full sixth-order polynomial](../paired/README.md) and all six
derivatives are strictly negative for **real ranks $N\ge1572$**,
since at 1572
$$
 (2337306+281096N^2)10^{17}-11384484505617481N^4
       =-57977377223577361469204736.
$$
After division by $N^4$ the positive terms decrease with $N$.
As in the pencil test this upper bound also works after replacing
the polynomial by $N^j(6-j)!/6!$ times its derivative of order $j$.

~~~sh
g++ -O3 -march=native -std=c++17 -DSTRAND_FOUR -DSTRAND_PATHS -DSTRAND_BYPASS sweep.cpp -o /tmp/strand-bypass
OPENBLAS_NUM_THREADS=1 python3 -B strand_bypass.py /tmp/strand-bypass | cmp - strand_bypass.json
~~~
