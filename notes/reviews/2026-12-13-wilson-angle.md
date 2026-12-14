# Independent Wilson angle checks

I checked the [three exchanges](../../explore/circuit-general/rational-pole-closure/wilson/cubic/README.md)
and the [even part of four exchanges](../../explore/circuit-general/rational-pole-closure/wilson/even/README.md).
Both original receipts replay exactly. The [additional verifier](2026-12-13-wilson-angle.py)
uses the following independent integrations. Its [output](2026-12-13-wilson-angle.json)
includes the four degree-two witnesses.

## Three exchanges

For shapes $A,B,C$, put $N=A+B+C$. Integrate the density of
Section 2 of the cubic proof in the product variable $x=uv$. For
a numerator monomial $u^i v^j$ the inner integral from $x$ to one,
in $du/u$, is
$$
 \frac{x^j-x^i}{i-j}\ (i\ne j),\qquad -x^i\log x\ (i=j).
$$
Call their weighted sum $F(x)$, before the gamma prefactor. At
one it vanishes to order at least $N+A-1$ by the original beta
powers and the length of the inner interval. For $s>N-1$
integrate by parts $N-1$ times to get
$$
 M(s)=\frac{(-1)^{N-1}}{\Gamma(A)\Gamma(B)\Gamma(C)}
       \int_0^1\frac{(x^s F(x))^{(N-1)}}{1-x}\,dx .
$$
There are no endpoint terms. Powers without logarithms have zero
sum of coefficients at one, giving a finite geometric sum. Each
logarithmic power $x^r\log x$ gives $-\psi'(r+1)$ by geometric
expansion, hence a rational number plus a rational multiple of
$\pi^2$ at half-integral or integral $r$. This reproduces 870
moments on all 120 ordered triples with $N\le10$. For each triple
the $N-1$ distinct arguments suffice to check the two polynomial
multipliers of degrees $N-3,N-2$ against this method.

In the general proof a double pole at $-v$ leaves the numerator
depending only on $w-s$ after removing the other denominator
factors. At $s=-\ell$ with $1\le\ell<v$ it vanishes, so the two
first derivatives have opposite signs. This proves the second-order
divisibility. The alternating sum for $P'(0)$ has difference order
$A+B-1$ on a polynomial of degree $B-1$, including the endpoint
$A=1$. The leading coefficients at the double poles have the
common sign $(-1)^{A-1}$. Consequently no degree is lost at the
leading Euler derivative. In the adjacent-order formula simultaneous
cancellation of the coefficients of $\pi$ and $\phi$ after removing
the common factor would force the third leading coefficient to vanish.

## The half-integer sums

With $H(k)=\psi(k+1/2)+\gamma$, integrating the double geometric
series in the even proof gives
$$
 -\sum_{k\ge0}\frac{H(k+1)}{(k+1/2)^2}
 =2(I_+-I_-)=-\frac72\zeta(3).
$$
Indeed $I_-=2\zeta(3)$, and after $y=(1-t)/(1+t)$ the log-ratio
square integral is
$2\int_0^1\log^2 y/(1-y^2)\,dy=7\zeta(3)/2$.
Adding the log-product square gives $2(I_++I_-)=9\zeta(3)/2$.
The shift $H(k+1)-H(k)=1/(k+1/2)$ costs $7\zeta(3)$ in the
sum, so $\sum H(k)/(k+1/2)^2=-7\zeta(3)/2$ as asserted.

For an independent recurrence let $W$ denote $H$ or the
trigamma tail $T$ in the proof. The difference of its two shifted
sums at consecutive offsets $j,j+1$ and pole order $m$ is
$$
 \frac{W(0)}{(j+1/2)^m}+
 \sum_{k\ge0}\frac{W(k+1)-W(k)}{(k+j+3/2)^m}.
$$
This uses a common upper cutoff, also at simple poles. The last
numerator is either $(k+1/2)^{-1}$ or $-(k+1/2)^{-2}$. Partial
fractions by subtracting the two denominator arguments reduce all
195 tests at $-32\le j\le32$ to the base sums. There is no pole at
an integer summation index. In the divided-logarithm terms of the
two-triple calculation possible integer poles have offsets between
1 and $N-1$, hence cancel against the numerator binomial. In the
mixed triple and pair case it is essential to integrate at fixed
summation index before splitting the Laurent polynomial. The finite
terms at zero have half-integer powers and no log resonance. The
rational coefficient of $H(k)$ has at most two coincident factors,
and its shifts add at most one more to the rational part. The
summability of the combined sequence rules out a polynomial part
or a simple tail at infinity in either coefficient by the distinct
logarithmic growth.

## The crossed pair triangles

Write $T(a,b,c,d)$ for the iterated integral over $0<X<Y<1$
with powers $a-1/2,b-1/2,c-1/2,d-1/2$ on $X,1-X,Y,1-Y$.
Throughout take $X$ first. Let $I(i,j)$ be the finite integral
of $Y^i(1-Y)^j$ with the original cutoff in
$t=\sqrt{Y/(1-Y)}$. For $i,j<0$ partial fractions give zero
since every negative pure power has zero finite integral, including
the logarithmic case. With a nonnegative exponent ordinary binomial
expansion or the beta formula suffices.

Differentiating $X^{a+1/2}(1-X)^{b-1/2}$ on the inner interval
gives the recurrence
$$
 (a+1/2)T(a,b,c,d)-(b-1/2)T(a+1,b-1,c,d)
 =I(a+c,b+d-1).
$$
The inner lower endpoint has zero constant. The contiguous identity
$T(a,b)=T(a+1,b)+T(a,b+1)$ on those indices then reduces to
$T(0,0,c,d)$. Its inner primitive is $2\arctan t$. For the
outer recurrence replace $I(c,d-1)$ on the right by
$$
 \left[2\arctan t\,t^{2c+1}(1+t^2)^{-c-d}\right]_0^\infty
       - I(c,d-1),
$$
using endpoint constants. This leaves $T(0,0,0,0)=\pi^2/2$.
All 14,641 choices of four indices in $[-5,5]$ agree with the
rational-primitive implementation. In 7,090 cases reflection and
interchange before regularizing would change the result. For
example $T(0,0,0,-1)=-4$ whereas $T(-1,0,0,0)=0$. The common
iterated convention in both triangles is necessary.

## Independent coefficient assembly

For unit shapes at angular degree two only one index two or two
indices one can occur. The former receives contributions from
triple signs only. For equal triples the two possible products
of $R$ factors have means $1/18$ and $10/3-\pi^2/3$. For the
second value integrate $2bc(1-b-c)/((1-b)(1-c))$ on the unit
simplex. Different triples use the single integral
$$
 \int_0^1 x(1-x)\frac{1-u}{x+(1-x)u}\,dx
 =\frac{(1-u^2)/2+u\log u}{(1-u)^2}.
$$
For two such factors use their divided difference. With two active
indices one, the same expression at $1-u$ suffices for a triple
and a disjoint pair. For the crossed pair contribution all powers
on the rectangle are integrable term by term at this degree.
Reflecting the lower triangle gives the following numerator on
$X<Y$, over the two beta weights of parameters $1/2,1/2$:
$$
 6X^2Y-2X^3-6X(1-Y)(Y-X)
 -3(X+1-Y)(Y-X)^2-2(Y-X)^3 .
$$
The triangle recurrence gives $\pi^2/4-20/9$.

The verifier interpolates the seven remaining rational functions
of the binomial index in the poles $-1/2-j$ for $0\le j\le5$,
orders one through three, and verifies the identities at 31 integers.
The common denominator has degree 18. In the displayed moment
formulas implemented by `block`, the additional binomial has degree
three and all beta factors are proper. The divided-log denominators
at integer offsets 2 and 3 cancel against that binomial. Thus 31
checks exceed the cleared degree. The shifted-sum recurrence gives
the six blocks in the receipt. Independent assembly with the
Hermite factorials and the signed indicator factors reproduces all
24 orders at degree two and determinant $91/442368$. This checks
the sharp rational span. An assertion about the odd part of four
exchanges does not follow from this calculation.
