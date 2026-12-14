# A prime test for tetrahedral periods

Use the [completed labels and normalization](README.md#coefficient-theorem)
at integer $q=n+2$, with $n\ge1$. Write $c_n(m)$ for the coefficient
of $x^m$ in $(\det X/2)^n$.

**Theorem.** If $2q-3$ is prime, a strictly convergent integer
tetrahedron has irrational period **if and only if** at each vertex
the incident powers sum to more than $q$.

The converse implication for a low vertex is already in the
coefficient theorem at every $q$. Thus we take all ten completed
labels between 0 and $n$, with sum $2n$ at each vertex. The
strictly positive prefactor there reduces the question to
$c_n(m)\ne0$.

## A Gaussian identity

Keep $u_i=x_{0i},v_i=x_{1i}$ for $i=2,3,4$ and set the other
four entries above the diagonal to one. Write $D$ for the
three by three block with zeros on the diagonal and ones elsewhere.
Schur elimination of the first two rows gives
$$
 F=-\det X/2=\det(D-uv^t-vu^t)/\det D .
$$
Put $A_i=m_{0i},B_i=m_{1i},C_i=n-m_{jk}$ with
$\{i,j,k\}=\{2,3,4\}$, and $p=2n-m_{01}$. These three rows and
the three columns have sum $p$. Define the polynomial
$$
 L(z)=\Big(\prod_i A_i!B_i!\Big)[u^A v^B] F^z .
$$
The four missing exponents are forced by homogeneity at every
vertex, so $L(n)=(-1)^n c_n(m)\prod_i A_i!B_i!$.
In fact $L$ has integer coefficients. In the Taylor expansion in
$F-1$, the multiplier of the falling factorial
$(z)_{\downarrow h}=z(z-1)\cdots(z-h+1)$ counts derivatives on
$h$ nonempty factors divided by $h!$. The ordered partitions of the
labelled derivative slots into $h$ nonempty blocks have free block
permutation action, and the derivative product is constant on each
orbit. Only $h\le p$ can contribute.

For a rising factorial write $(z)_{\uparrow h}=z(z+1)\cdots(z+h-1)$.
We claim
$$
                  L(-1/2)=p!\prod_i(1/2)_{\uparrow C_i}.        \tag{1}
$$
First take any real symmetric positive definite $D$ in the
determinant ratio. With $Z$ a centered Gaussian vector of covariance
$D^{-1}$, completion of the Gaussian integral gives
$$
 F^{-1/2}=\mathbb E\exp((u^t Z)(v^t Z)).
$$
This holds near the origin, and the Taylor coefficients on both
sides are rational functions of the entries of $D$. Hence it holds
coefficient by coefficient also at the indicated indefinite block.
The term of degree $p$ in the exponential contributes
$p!\,\mathbb E\prod_i Z_i^{A_i+B_i}$ to $L(-1/2)$.
Since $A_i+B_i=C_j+C_k$, the monomial is
$\prod_i(Z_jZ_k)^{C_i}$. Its moment is obtained by applying
$\prod_i(-\partial_{D_{jk}})^{C_i}$ to $\det(D)^{-1/2}$ and
dividing by the undifferentiated expression. Each off-diagonal
variable varies both symmetric entries. With diagonal zero the
determinant is $2D_{23}D_{24}D_{34}$, proving (1).

In particular the [normalized square function](../../../notes/reviews/2026-12-13-odd-tetrahedron.md#the-square)
satisfies $R(-1/2)=(-1)^p p!$. Each fixed square therefore has only
finitely many exceptional integer or half-integer dimensions.
For integral $n$ the polynomial identity modulo $2n+1$ yields
$$
 2^p(-1)^n c_n(m)\prod_i A_i!B_i!
 \equiv p!\prod_i (2C_i-1)!!\pmod{2n+1}.                       \tag{2}
$$
Here the double factorial is the product of positive odd integers
up to its argument, with the empty product one. For $2n+1$ prime
the right side is a unit since $p\le2n$ and $C_i\le n$. This
proves the theorem.

## Digits at prime powers

Suppose $2n+1=P^s$ for an odd prime $P$. Then $c_n(m)$ is a unit
modulo $P$ **exactly when** at every base-$P$ digit position the
four labels incident at each vertex sum digitwise to $P-1$.

Indeed every digit of $n$ is $h=(P-1)/2$. By Frobenius, the
polynomial modulo $P$ is the product of copies of $(\det X/2)^h$
in variables raised to $P^i$ for $0\le i<s$. Each edge exponent
of a single copy is at most $2h=P-1$, so there are no carries
between copies. The coefficient is a product of digit coefficients.
The vertex condition is necessary by homogeneity.

For sufficiency, an edge digit can exceed $h$. In the argument for
(1) with $n=h$, the $A_i,B_i$ still lie between zero and $P-1$.
At most one $C_i$ is negative, since $C_j+C_k\ge0$. If $C_i=-t<0$
then $C_j,C_k\ge t$ and the required monomial is
$$
 (Z_i^2)^t (Z_i Z_j)^{C_k-t}(Z_i Z_k)^{C_j-t}.
$$
Apply $(-2\partial_{D_{ii}})^t$ first, using
$\det D=2D_{ij}D_{ik}D_{jk}-D_{ii}D_{jk}^2$ with the two other
diagonals zero. On setting $D_{ii}=0$ the multiplier relative to
the original inverse square root is
$(-1)^t(1/2)_{\uparrow t}(D_{jk}/(D_{ij}D_{ik}))^t$.
The remaining off-diagonal derivatives give the moment
$$
       (-1)^t\frac{(1/2)_{\uparrow C_j}(1/2)_{\uparrow C_k}}
                         {(1/2)_{\uparrow t}} .
$$
Again all factors are units modulo $P$, proving sufficiency.
Failure of the digit test detects divisibility only. It does not
imply rationality.

## Odd dimensions

For $q=m+1/2$ suppose the opposite integer edge has power $e=m$
and $P=m-1$ is an odd prime. Then the cubic coefficient is nonzero
exactly when both endpoint sums at the half-integral edge exceed
$q$. Indeed the [square-root test](odd.md) handles low sums.
Otherwise in the [square](../../../notes/reviews/2026-12-13-odd-tetrahedron.md#the-square)
one has $p=m-2=P-1$, and $\nu=q-2=P-1/2$. At $-1/2$ the
falling factorials in the denominator of $R$ could vanish modulo
$P$. Cancel the longest one first. For any integer $z$ from zero
through $\max_i C_i-1$, a forced exponent $z-C_i$ is negative,
so $L(z)=0$. The division by $(z)_{\downarrow\max_i C_i}$ is
monic over the integers. Each remaining length is at most
$\lfloor p/2\rfloor$, so its evaluation at $-1/2$ is a unit modulo
$P$. Thus $R(\nu)\equiv(-1)^p p!\ne0$ modulo $P$, as required.

## Counting the units

Here is a small exact computation even at very large $q$. For
one digit fix two disjoint edge labels $a=m_{01}$ and $b=m_{23}$,
now between 0 and $2h$. The remaining rectangular block of edges
from $\{0,1\}$ to $\{2,3\}$ has sum $S=3h-a-b$ by the degree of
vertex 4. Every row sum must be at most $2h-a$ and every column
sum at most $2h-b$. The four edges to vertex 4 are then forced.
For fixed margins the number of nonnegative integer two by two
tables equals one plus the smallest margin, by fixing the upper
left entry. Sum over the possible lower bounds $k$ on that
smallest margin. The total at $a,b$ is zero for $S<0$ and
otherwise
$$
 \sum_{k=0}^{\lfloor S/2\rfloor}
 \max(0,S+1-2\max(k,h-b))\,\max(0,S+1-2\max(k,h-a)).
$$
The two factors count the possible first row and first column
sums. Group the counts according as each of $a,b$ is less than,
equal to or greater than $h$. Starting with both equal, update
these comparisons one digit at a time from least to most
significant. A new equality preserves the old comparison, and
a strict comparison replaces it. Finally exclude labels greater
than $n$. Two such edges must be disjoint, so inclusion and
exclusion subtracts ten times the one-edge count and adds
fifteen times the two-edge count. No third term is possible.

The [exact table](prime.json) includes the following counts of
admissible labelled inputs with nonzero determinant coefficient
modulo the indicated prime.

| $P$ | $s$ | $q$ | Units | Admissible |
|---:|---:|---:|---:|---:|
|3|1|3|12|12|
|3|2|6|204|835|
|3|3|15|4068|135604|

The [program](prime.py) checks (1) after modular specialization
against 238,480 nonzero integer coefficients through $n=10$,
including 55,641 tests with a negative third-row entry. In this
range the 97,305 admissible labels are all present. Through
$q=40$ the prime criterion proves irrationality in 66,221,095
admissible charts, agreeing with the independent orbit calculation.
The [incident-pair test](incident.md) extends the obstruction to
arbitrary composites and bounded local labels.

~~~sh
python3 -B prime.py | cmp - prime.json
~~~
