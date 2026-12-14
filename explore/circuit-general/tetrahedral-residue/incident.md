# A finite obstruction at every pair of incident edges

Use the [integer tetrahedron](prime.md) with $n=q-2\ge1$ and
all labels in $[0,n]$. For a vertex choose any pair of its
incident labels, with sum $d$. Write $P$ for the largest prime
factor of $2n+1$.

**Theorem.** A rational period requires
$$
                  \frac{P+1}{2}\le d\le 2n-\frac{P+1}{2}
$$
at **every** such pair. Moreover, at fixed $d$ only finitely many
$n$ can work, with a computable finite list of divisors below.

The stronger assertion matters for prime powers, where the
largest prime factor can stay small. For example there is no
rational cancellation with even one incident pair of bounded
sum along a sequence of increasing dimensions.

## Parameters and divisibility

Replace a pair by its complementary pair at the same vertex if
necessary so $d\le n$. Name the edges at vertex 1 as follows,
using $j\le k$ and $j+k=d$:
$$
  m_{13}=j,\quad m_{14}=k,\quad m_{01}=n-l,\quad m_{12}=n+l-d.
$$
Here $0\le l\le d$. Put $p=n+l$ and
$$
 m_{02}=r,\quad m_{03}=a,\quad m_{04}=b=p-r-a,\qquad
 m_{23}=b+k-l,\quad m_{24}=a+j-l,\quad m_{34}=n-d+r .
$$
The last three labels follow from the vertex sums. In particular
$0\le r\le d$. The [inversion fixing vertex 1](../../../notes/reviews/2026-12-13-tetrahedral-residue.md#six-letters-from-inversion)
sends $r$ to $d-r$ and preserves whether the coefficient vanishes.
Use it if necessary to take $r\le d/2$. Thus $r+j\le d$.

Let $O_t=\prod_{i=1}^t(2i-1)$, including $O_0=1$. We will prove
that vanishing requires
$$
           2n+1\ \big|\ O_l O_{d-l} O_{d-r} O_{r+j}.             \tag{1}
$$
Every index is at most $d$, proving both claims. The argument also
gives an explicit terminating polynomial test.

## Cancellation polynomial

With $F$ as in [the Gaussian calculation](prime.md#a-gaussian-identity)
use $u=(y,x,1)$ and $v=(R,s,t)$. Homogeneity fixes the dropped
exponent $b$. Direct expansion gives
$$
\begin{aligned}
 F &= F_0+yG+y^2st,\\
 F_0 &=(1-R)(1-xR)-(1-R)(1-x)s+(1-x)(1-xR)t,\\
 G &= R-(1+R)s-(1+xR)t+s^2-(1+x)st+xt^2.
\end{aligned}
$$
Consider the following normalized integer, where the coefficient
is taken in $F^n$:
$$
 T=(-1)^p\frac{r!a!b!j!k!\,(b+k-l)!(a+j-l)!}{n!(n-r-j)!}
            [y^r x^a R^{p-d} s^j t^k] F^n .                     \tag{2}
$$
For fixed $r,j,k,l$, this is a polynomial in $n,a$ over
$\mathbb Z$. We give the formula and the integrality proof, since
it is important that no denominator depending on $n$ remain.

In the expansion select $H$ factors from $yG+y^2st$. Let
$g$ be the coefficient of $y^r s^J t^K x^e R^w$ in
$(yG+y^2st)^H$. Keep $J\le j,K\le k$ and put $i=j-J$,
$h=k-K$. The other $n-H$ factors must supply $s^i t^h$.
After these extractions the variable factors left are
$$
               (1-x)^{i+h}(1-R)^{n-H-h}(1-xR)^{n-H-i}.
$$

Take degree $v$ from $(1-x)^{i+h}$. The summand of (2) is
$$
\begin{aligned}
 &(-1)^{d+w+i+v}\frac{r!}{H!}\frac{j!}{i!}\frac{k!}{h!}\,
     g\binom{i+h}{v}
   (n-H-h)_{\downarrow i}(n-H-i)_{\downarrow r+j-H-i}\\
 &\quad{}\cdot
    (a)_{\downarrow e+v}
    (b)_{\downarrow d+w-e-v-r}
    (b+k-l)_{\downarrow d-r+H-J-e-v}
    (a+j-l)_{\downarrow H-K-w+e+v}.
\end{aligned}
$$

Indeed the degrees selected from the last two binomials are
$b+r-d-w+e+v$ and $a-e-v$ respectively. Substituting their
factorials and cancelling the multinomial coefficients gives the
displayed term. For nonnegativity of the lengths it suffices to
check
$$
 J+K+w-e-r\ge0,\qquad H+K-r-e\ge0,\qquad H-K-w+e\ge0 .
$$
These inequalities are additive on products and hold on each of
the ten monomials of $yG+y^2st$. Also $H\le r$, $i\le j$.
An out-of-range binomial contributes zero because a falling
factorial crosses zero. In detail, if $H+i+h>n$ with $H+h\le n$,
the factor $(n-H-h)_{\downarrow i}$ vanishes. If $H+h>n$, the
arguments of the two factorials left after reducing $b$ and
$a+j-l$ by their displayed lengths sum to $n-H-h<0$, so one
of those falling factorials vanishes. This proves the polynomial
assertion including the boundary.

## Interpolation

For fixed $j,k,l,r$ and any sufficiently large **fixed** integer
$a$, take $n=(P'-1)/2$ for arbitrarily large primes $P'$.
All the displayed labels then lie in $[0,n]$, and the factorials
in (2) and [the congruence](prime.md#a-gaussian-identity) are
units modulo $P'$. The three entries of the third row there are
$d-r,n-m_{24},n-m_{23}$. Since
$(1/2)_{\uparrow C}\equiv(-1)^C(n)_{\downarrow C}$, cancellation
gives
$$
 T(n,a)\equiv (n+l)_{\downarrow d}(n)_{\downarrow d-r}
                         (n)_{\downarrow r+j}\pmod {P'} .
$$
The two polynomials evaluated at $n=-1/2$ therefore agree modulo
infinitely many odd primes. Their values are dyadic rationals, so
they agree exactly. This holds at infinitely many $a$ and hence
is a polynomial identity in $a$. In particular
$$
 T(-1/2,a)=
 (-1)^{j+l}\,2^{-2d-j}\,O_l O_{d-l} O_{d-r} O_{r+j}.
$$
Reducing this equality modulo the original $2n+1$ proves (1),
without any primeness hypothesis on that modulus.

## Classification without a dimension cutoff

**Corollary.** Among admissible labels with some incident pair of
sum at most ten, exactly four rational classes occur, up to
[permutations, inversion and complement](complement.md).
In lexicographic edge order they are

| $q$ | Representative |
|---:|---|
|19|$(17,11,4,2,4,5,8,10,9,15)$|
|21|$(19,10,7,2,5,4,10,12,11,15)$|
|21|$(19,11,8,0,5,4,10,10,12,16)$|
|26|$(24,16,4,4,4,11,9,13,15,20)$|

The smallest possible incident pair sum in a rational class is
six. There are no such pairs of sum seven.

Here are the details of the finite proof. In addition to $r,j$
take $l\le d/2$ by interchanging 0 and 2, which preserves $r,j,k$.
For $0\le d\le10$ there are 666 choices of $d,j,l,r$ in these
ranges. For each, the [program](incident.py) forms the integer
polynomial (2). Divide out the greatest common divisor of its
coefficients as a polynomial in $a$. The divisor, a polynomial
in $n$, is checked to have no integer roots for $n\ge\max(1,d)$.
The quotient is integral and still has a nonzero constant
specialization at $n=-1/2$. Thus $2n+1$ divides the numerator
of that dyadic constant at every possible root. Enumerate all
positive odd divisors. This gives 329,902 parameter and dimension
choices with largest $n=214335080825177812$. For the longer lists
first reject specializations without a root modulo a small prime.
Find all integer roots of each remaining univariate polynomial by
exact factorization and impose the ten label inequalities.
The [receipt](incident.json) lists all 33 parameter choices that
survive, grouped by the enlarged symmetry. The result agrees with
the orbit enumeration through $q=40$. There are also 3,247 direct
checks of (2) by determinant expansion through $n=8$.

~~~sh
python3 -B incident.py | cmp - incident.json
~~~
