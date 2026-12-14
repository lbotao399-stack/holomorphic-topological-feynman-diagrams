# Twelve integrations on the two expanded stars

For both [core 62 sums](doubled.md), two ratios suffice after
integrating twelve lengths. The key is to vary the original and
merged conductance rays together so that **their mixed cubic is
fixed**. The last integration uses complete periods of curves of
genus at most three. The bound on successive integrations in the
last parameter is thirteen, allowing coefficients polynomial in
those periods on a finite algebraic cover and regular initial data.

## Two products and a relative ratio

Use the conductance rays $G=(x,y,1)$ and $R=(r,t,1)$ and split
$\lambda$ from [the box calculation](doubled.md#conductance-rays-and-a-fixed-cubic).
Write $D(z)=z_1z_2+z_1z_3+z_2z_3$. Instead of varying one
conductance at a time set
$$
    x=X-1,\qquad y=H/X-1,\qquad
    r=\rho X-1,\qquad t=K/(\rho X)-1 .
$$
Then $H,K>1$,
$$
   1/H<\rho<K,\qquad
   \max(1,1/\rho)<X<\min(H,K/\rho),
$$
with ordinary positive Jacobian
$dx\,dy\,dr\,dt=dX\,dH\,d\rho\,dK/(\rho X)$.
Integrate $X$ and then $\rho$ at fixed $H,K$. The three
determinants satisfy
$$
 D(G)=H-1,\qquad D(R)=K-1,\qquad
 d(\lambda):=D(G-\lambda R)
 =H-1-(H\rho+K/\rho-2)\lambda+(K-1)\lambda^2 .
$$
Thus $\lambda d(\lambda)$ is independent of $X$. Its roots
are simple away from the proportional rays since
$H\rho+K/\rho-2\ge 2\sqrt{HK}-2\ge 2\sqrt{(H-1)(K-1)}$
with simultaneous equality only at $H=K,\rho=1$.

## Three sets of square classes

Use the [class convention](paired_twelve.md#tracking-a-conic-integral)
with $X$ the integration variable and $\rho$ moving. Coefficients
independent of $X$ may be carried outside this integration.
All the following operations preserve the rule that differentiating
a function leaves a sum of lower functions multiplied by rational
differentials times the original radical divided by the lower one.

**First triangle.** The response is $(x,y,1)/(H-1)$.
Homogeneity removes the common scale. Use the nine classes
[before the conic pairing](paired_thirteen.md#inner-list),
now with the second lower limit equal to $y$. They are
$$
       1,\quad x,\quad x\pm1,\quad y,\quad y\pm1,
                  \quad x+y,\quad xy .
$$
The depth is at most three. This system is independent of
$\rho$. Rational polynomial factors from translating the shifted
arms do not change the classes.

**Box.** In (2) of [the box rule](doubled.md#the-second-triangle)
take the three faces separately. After extracting the common
scale $1/(\lambda D(R))$ the upper bounds are $r,t,1$.
At a face with one arm $a$ fixed and upper bounds $A,U$ on
the other two, apply the [full two-arm primitive](paired_triangles.md#a-one-arm-integral-and-its-full-primitive).
The additional powers are nonnegative integers and the power
of the fixed arm from the face multiplier is integral.
Consequently the four possible classes are $AaU,a,U+a,A+a$.
All choices together give
$$
           rt,\quad r,\quad t,\quad1,\quad r+1,\quad t+1,\quad r+t .
$$
Each function is constant or one angle, whose total derivative
has the appropriate ratio to the algebraic class $AaU$.
Thus depth one suffices.

**Radial split.** Apply (3) of [the fixed cubic argument](doubled.md#conductance-rays-and-a-fixed-cubic)
on the interval from zero to the least of $1,x/r,y/t$.
For generic data this minimum $p$ is unique. Reduce by parts on
the cubic $Z^2=\lambda d(\lambda)$ to exact forms and
$d\lambda/Z,\lambda\,d\lambda/Z$. There are no nonbranch poles.
The exact boundary at zero has zero constant, by oddness in the
square-root coordinate. The boundary at $p$ uses class $p d(p)$.

For the two remaining functions use the inverse of the
[complete period matrix](diagonal5.md#complete-periods-for-a-single-letter)
of this cubic to normalize the basis, including the constant
leading scale. Its coefficients are independent of $X$.
After normalization the $\rho$ derivative of each form at
fixed $\lambda$ is exact. The lower endpoint is a stationary
branch point. The primitives in (4) of that construction for
the two moving roots are zero at $\lambda=0$. At the upper
endpoint the primitive and the endpoint velocity term have class
$p d(p)$. The $X$ derivative uses only this upper endpoint.
Thus the normalized integrals have class one and depth one,
with complete periods in their differential coefficients.
No moving incomplete elliptic integral needs to be used as a
coefficient.

Explicitly, let
$$
  J=(H-X)\rho(\rho X-1)-(X-1)(K-\rho X).
$$
For $p=1$ the class is constant in $X$, since
$d(1)=(1-\rho)(H-K/\rho)$. At $x/r$ or $y/t$,
one coordinate of $G-pR$ vanishes and $d(p)$ is the product
of the other two. The classes after removing squares and
$X$-independent factors are, respectively,
$$
   (X-1)(\rho X-1)J,\qquad (H-X)(K-\rho X)J .
$$

## Bound and integration order

The first two lists have degree at most three in $X$, and
every class of degree two or three in either contains $X$.
Indeed $x+y=(X^2-2X+H)/X$ and $xy=(X-1)(H-X)/X$, with the
same expressions for $\rho X,K$ on the box. Thus each product
of the two lists has degree at most four up to squares. The
radial split adds at most four. The [symbolic catalogue](doubled_twelve.json)
gives the following distinct class counts before excluding
zero coefficients or inapplicable sectors.

| Degree in $X$ | 0 | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Count | 1 | 7 | 15 | 18 | 20 | 20 | 23 | 10 | 6 |

Apply [complete-period transport](diagonal5.md#reduction-of-the-parameter-dependence)
in $X$ while varying $\rho$. Every square class gives a double
cover with at most eight branch points including infinity.
The function depth is at most $3+1+1=5$. Thus at most
$2(5+1)=12$ successive differentials in $\rho$ are required
before including $d\rho$ itself. This gives the bound
**thirteen**. The radial cubic periods already multiplying some
of the differentials are carried as coefficients. Their derivatives
also lie in the same coefficient ring by the complete-period
connection.

Use all intervals sorted by the minimum defining $p$, branch
collisions and changes of pole order. On a boundary shared by
two radial sectors take the same physical cutoff on the appropriate
side before recombining. Endpoint powers and logarithms in $X$
are obtained recursively from the class equations on finite covers,
including the endpoint velocities. At exceptional $\rho$ take the
one-sided limit of the combined primitive. Almost-everywhere
existence follows from the absolute convergence argument of the
box calculation and the positive changes of variables. Initial
values at regular parameters are obtained by meromorphic
integration on fixed covers. The final two ratios are $H,K$.

## A positive test including the two remaining ratios

Use the sector $x>r,y>t$, equivalently
$1<K<H$, $K/H<\rho<1$, $1/\rho<X<K/\rho$.
The upper radial endpoint is one. For the first triangle take
the [unmarked derivative control](paired_twelve.md#a-positive-twelve-length-control).
At this response it gives $\pi(H-1)^{7/2}/(15 X^{3/2})$.
On the second triangle take all three side powers four and
no powers on its outgoing edges or the simple star. The box
integral is $(2/5)^3(rt)^{5/2}/(\lambda(K-1))^{15/2}$.
Thus including the conductance factors and Jacobians gives
$$
 \frac{8\pi}{1875}
 \frac{(rt)^{5/2}\lambda^{7/2}d(\lambda)^{9/2}}
 {(H-1)^4(K-1)^3\rho X^{5/2}}
  \,d\lambda\,dX\,d\rho\,dK\,dH .
$$
Use the additional rational test multiplier
$$
 \frac{(H-1)-(K-1)\lambda^2}{2\lambda^4 d(\lambda)^6}
 \frac{\rho^2 X^3}{(rt)^2}
 \frac{(K-1)(H-1)^4}{H^2} .
$$
It is positive throughout the sector. The radial integral is the
integral of $\partial_\lambda\sqrt{\lambda/d(\lambda)}$ and gives
$1/\sqrt{(1-\rho)(H-K/\rho)}$. The remaining factor depending
on $X$ is $\sqrt{\rho(\rho X-1)(K-\rho X)}$ with integral
$\pi(K-1)^2/(8\sqrt\rho)$. This leaves
$$
  \frac{\pi^2}{1875 H^2}
  \int_{K/H}^1\frac{d\rho}{\sqrt{(1-\rho)(H\rho-K)}}
    =\frac{\pi^3}{1875H^{5/2}} .
$$
Finally $\int_1^\infty (H-1)H^{-5/2}dH=4/3$. The full
weighted value is $4\pi^3/5625$. This tests the reduction,
leaving the physical sums distinct from this control.
The [program](doubled_twelve.py) checks the two Jacobians,
cubic and classes, and the positive test.

~~~sh
python3 -B doubled_twelve.py | cmp - doubled_twelve.json
~~~
