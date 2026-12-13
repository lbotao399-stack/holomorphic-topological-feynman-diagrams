# Graph 337 by real Euler identities and a cubic Fourier integral

The [independent replay](2026-12-13-wagner-cascade.py) and
[receipt](2026-12-13-wagner-cascade.json) give the following signed
bare integral for the [twelve-edge chart](../../explore/circuit-general/bulk3-angular/wagner/cascade.md).

$$
 \frac{153351227809886101}{469314271641600000}
 -\frac{3084421806989119}{1086375628800000}\zeta(3)
 -\frac{612734744029}{241416806400}\zeta(5)
 +\frac{997747}{16765056000}\zeta(3)^2
 +\frac{258682753}{45619200}\zeta(7).
$$

It is negative. The floor of its absolute value multiplied by
$2^{180}$ is $7998717086925539361767235301995415294787827$.
The source convention and exact rational enclosures are as in the
[eleven-edge check](2026-12-13-wagner-bare.md).

## From signed determinants to two planes

The full marked chains are $3,8,5$ and $3,9,7$ and $4,10,11,7$.
The two centers 0 and 6 give distinct private triangle edges.
At each of two inverse resistance charts use $5^2\cdot10=250$
original determinants with no parallel share. Both values agree
with the 40,647 scalar terms of denominator 7,200. Two direct
numerator tests check the sign separately. The minimum strict
convergence margin is one.

For the completed graph take the paired points 3 and 5, the
spectator 4 and the finite anchors 1, 2 and 7. The sparse
elimination is shared with the producer. Its last two passes
require the spectator identity a total of six times. The
independent check described below tests all possible spectator
charge patterns. In all 2,212,626 terminal summands the seven
incident sums and all 21 pair and 35 triple tests pass, with least
triple margin one. The input stream includes multiple batches so
the same monomial can occur more than once.

There are 1,575,521 product terms and 637,105 other terms.
The [Gaussian expansion](2026-12-13-wagner-bare.md) reproduces
all 508,540 nonzero input coefficients for the two endpoints.
The product plane agrees at two formal points after exchanging
the finite pins in each positive triangle. The positive triangle
recurrence and the endpoint plane are shared inputs. These
polynomial comparisons at specified points are diagnostics.

## Spectator signs before integration

Use anchor labels $0,1,2,3$, sending 3 to infinity. Write $T$
for the spectator position, $c_i$ for its four charges and
$d_{ij}$ for the anchor pair powers. Dividing the divergence
along $T-A_0$ by its density gives

$$
16-2\sum_{i=0}^2 c_i
 \frac{(T-A_0)\cdot(T-A_i)}{|T-A_i|^2}
=c_3-c_0+\sum_{i=1}^2 c_i
 \frac{|A_i-A_0|^2-|T-A_0|^2}{|T-A_i|^2}.
$$

For the positive summand increase $c_i,d_{03}$ and decrease
$c_3,d_{0i}$. For the negative one increase $c_i,d_{03}$ and
decrease $c_0,d_{i3}$. These are shifts of one. The identity holds
by an ordinary divergence, with finite radial flux powers
$16-2c_0$ and $15-2c_i$ at the other two finite points, and
$2c_3-16$ at infinity. Each shifted integral separately satisfies
the strict cuts.

Enumerate all charges of sum 16 with $c_0,c_3\le7$ and
$c_1,c_2\le6$. For every one of the 286 lists the replay embeds
this identity in a strict seven-point configuration using bridge
one and charges $(3,4,4,4)$ at **both** linked points. To obtain
the anchor powers let $r_i$ be sixteen minus the three incoming
charges at anchor $i$. The six pair powers sum to nine. Choose
$d_{01},d_{02}$ by finite search and put $d_{12}=9-r_3-d_{01}-d_{02}$.
The remaining three entries follow from the $r_i$. Test every
shift and the original with all pair and triple inequalities.
The resulting rows, containing 1,334 nonzero coefficients, agree
with the [production generator](../../explore/circuit-general/bulk3-angular/wagner/cascade.py).
Evaluate the unshifted divergence directly at two spectator
positions per list and compare to the shifted density ratios.
The least embedded triple margin is one.

## The missing cubic integral

In this section $T$ instead denotes the four-dimensional unit
triangle at the three points $0,e,Z$, with $e$ a unit vector.
Its integral uses $d^4u/\pi^2$ and three inverse squared distances
from $u$. Use $z$ with real part $Z\cdot e$ and imaginary part
equal to the transverse radius, $x=|z|^2$, $y=|1-z|^2$, and
$d\mu=d^4Z/\pi^2$. Write $F=(z-\bar z)T$.
Inversion about zero sends $(x,y,T,d\mu)$ to
$(1/x,y/x,xT,x^{-4}d\mu)$. Interchanging zero and the unit pin
exchanges $x,y$. Thus

$$
 \int \frac{T^3}{xy}\,d\mu
 =\int T^3\frac{y}{x}\,d\mu
 =2\int T^3\,d\mu-2\int T^3\frac{\Re z}{x}\,d\mu .
$$

Indeed $y=1+x-2\Re z$ and $\int T^3/x\,d\mu=\int T^3\,d\mu$.
The logarithmic growth of $T$ at zero and one and decay
$O(x^{-1}(1+\log x))$ at infinity ensure absolute convergence.
The [calibrated real Euler equations](../../explore/circuit-general/zigzag-angular/ladder_regulator.md)
give $\int T^3\,d\mu=36\zeta(3)^2$ from the single plane monomial
$-F^3/(2(z-\bar z))$ before adding the cubic control. The replay
reconstructs that value with the original 125 pivots.

### Fourier sum

Write $A=\int T^3(\Re z)/x\,d\mu$. Inversion exchanges the two
radial regions and preserves this integrand including its measure.
In the unit disk put $z=\sqrt{x}\exp(i\theta)$, $0<\theta<\pi$.
Then $d\mu=x\,dx\,(2/\pi)\sin^2\theta\,d\theta$. With
$\chi_j=\sin((j+1)\theta)/\sin\theta$ the dilogarithm series gives

$$
 T=\sum_{n\ge1} x^{(n-1)/2}\chi_{n-1}
     \left(\frac{2}{n^2}-\frac{\log x}{n}\right).
$$

The series is uniformly absolutely convergent in angle for each
fixed $0<x<1$. The angular measure makes the $\chi_j$ orthonormal.
Multiplication gives every $\chi_k$ between $|a-b|$ and $a+b$ in
steps of two in $\chi_a\chi_b$, each once, by the sine identity.

The radial duplication and $\Re z/x$ insert $\chi_1/\sqrt{x}$.
For indices $n,m,l$ the angular integral therefore counts the
common terms of $\chi_{n-1}\chi_{m-1}$ and $\chi_{l-1}\chi_1$.
It is zero unless $n+m+l=2s$ and $1\le n,m,l\le s$. On this set
the multiplicity is two minus the number of indices equal to $s$.
All resulting terms are nonnegative, justifying radial summation.
The radial power is $x^{s-1}$. Applying
$\int_0^1 x^{s-1}(-\log x)^k dx=k!/s^{k+1}$ gives

$$
 A=\sum_{s\ge1}\left(
 \frac{16U_{222}}s+\frac{12U_{112}}{s^3}
 +\frac{6U_{111}}{s^4}\right)
 =\sum_{s\ge1}\left(
 \frac{12U_{220}}{s^3}+\frac{36U_{120}}{s^4}
 +\frac{36U_{110}}{s^5}\right).
$$

Here $U_{abc}$ sums $n^{-a}m^{-b}l^{-c}$ with the indicated
multiplicity at fixed $s$. The second equality follows by
multiplying by $(n+m+l)/(2s)$ repeatedly and using symmetry.

Use $H(a)=\sum_{s>n>0} n^{-a}$ and
$H(a,b)=\sum_{s>n>m>0}n^{-a}m^{-b}$. Then

$$
\begin{aligned}
 U_{110}&=2H(2),\\
 U_{120}&=2H(3)-2H(2,1)-H(1)/s^2,\\
 U_{220}&=2H(4)-8H(3,1)-4H(1)/s^3 .
\end{aligned}
$$

For example, to obtain all three formulas let
$C_{ab}(r)=\sum_{n+m=r}n^{-a}m^{-b}$ with positive indices.
Subtract the lower half of the square $1\le n,m\le s$ and the
three boundaries with multiplicity one to get

$$
 U_{ab0}=2H(a)H(b)+s^{-a}H(b)+s^{-b}H(a)
         -2\sum_{r<s}C_{ab}(r)-C_{ab}(s).
$$

Inside each convolution use $1=(n+m)/r$ until one exponent
vanishes. Thus $C_{11}(r)=2H_{r-1}(1)/r$,
$C_{12}(r)=C_{11}(r)/r+H_{r-1}(2)/r$ and
$C_{22}(r)=2C_{12}(r)/r$, where the subscript gives the upper
summation limit. Expanding $H(a)H(b)$ by the three possible orders
of the two indices gives the displayed formulas.

### Weight seven

Writing $\zeta(a,b,\ldots)$ for the sum on strictly decreasing
positive integers with those inverse powers gives

$$
 A=24\zeta(3,4)-96\zeta(3,3,1)+72\zeta(4,3)
 -72\zeta(4,2,1)+72\zeta(5,2)-84\zeta(6,1)
 =\tfrac{21}2\zeta(7).
$$

Here is an explicit certificate for the last equality. For lists
$a,b$ write $P(a,b)$ for their stuffle product minus their shuffle
product. Each is zero. The stuffle interlaces decreasing indices
and adds exponents on ties. The shuffle interlaces the iterated
integral words, encoding each entry $m$ by $m-1$ zeros followed
by a one, for the forms $dt/t,dt/(1-t)$ in decreasing integration
order. This integral representation follows by expanding
$1/(1-t)$ in a geometric series and integrating from the innermost
variable. Reversing a word and exchanging zero and one gives the
same value by $t\mapsto1-t$. Modulo these reversals,
$4A-42\zeta(7)$ is the following combination.

$$
\begin{aligned}
 &216 P(2,(2,3))+864P(2,(3,1,1))
 +462P(2,(3,2))-54P(2,(4,1))\\
 &\quad -63P(2,5)-216P(3,(2,2))-492P(3,(3,1))+21P(3,4).
\end{aligned}
$$

An isolated integer denotes a one-entry list. The replay expands
every coefficient and checks the cancellations against the reversed
words. Only convergent sums occur. It also checks the finite angular
and harmonic formulas through $s=20$.

Consequently $\int T^3/(xy)\,d\mu=72\zeta(3)^2-21\zeta(7)$.
The level-one moment $(3,0,0,0)$ of the Euler calculation has
twice this value because $d\mu$ contains the angular normalization
$1/2$. This supplies the 126th pivot independently of the
logarithmic complex-plane primitive.

## Separate plane results

| Plane | Rows | Laurent orders | Nonzero calibration weights |
|---|---:|---:|---:|
| Product | 17,579 | $-4$ through $0$ | 248 |
| Endpoints | 18,262 | $-5$ through $0$ | 340 |

Every unreduced Laurent row is reconstructed over the rationals.
All negative orders cancel and the sum of finite parts agrees with
the signed production value. There are no separate two-point terms.

## Reproduction

With the complete archive from the twelve-edge calculation run
from the repository root.

~~~sh
(cd explore/circuit-general/bulk3-angular/wagner && python -B scalar.py /tmp/htf-v84 337 && python -B calculate.py /tmp/htf-v84/337.scalar.json)
SV_WMAX=9 python -B notes/reviews/2026-12-13-wagner-cascade.py /tmp/htf-v84 | cmp - notes/reviews/2026-12-13-wagner-cascade.json
~~~
