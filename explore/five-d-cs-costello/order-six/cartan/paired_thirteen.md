# One remaining ratio on core 64

The three [paired-triangle integrals](paired_twelve.md) each
admit a **one-dimensional formula**. The thirteenth integration
uses at most seventeen successive differentials in the arm $i$,
with algebraic coefficients and polynomial products of complete
elliptic integrals as in the [Legendre rule](last3.md#transport-on-a-moving-elliptic-curve).
The remaining integration is $0<k<\infty$. This is an upper bound
on the function class, without a claim that any specific elliptic
curve survives the physical sums.

The issue is the dependence on $b$ of the classes for integrating
$a$. We prove that on **each** side the classes have representatives
of degree at most one in each of $a,b$ separately, and all possible
pole locations in $a$ are fractional linear or constant in $b$.
As usual remove squares, allowing factors algebraic in $i,k$ alone.
Track factors involving $b$ even when independent of $a$.

## Exterior list

Keep $A=M/k,B=M,C=M/i,M=ik+i+k$ fixed while computing the two
pendant integrals. Put $g=Aa/(A+a)$ and $h=Cb/(C+b)$. The
[simplex states](paired_twelve.md#exterior-classes) use the products
of one of $Aas,s+a$ with a right factor from this table.

| Right factor | Sites for evaluating the product in $s$ |
|---|---|
| $Cb(B-s)$ | $0,-a,-g,B,B+b,B+h,\infty$ |
| $b$ | $0,-a,-g,B,\infty$ |
| $B-s+b$ | $0,-a,-g,B,\infty$ |
| $C+b$ | $0,-a,-g,B,\infty$ |

Take the leading coefficient at infinity and skip zero evaluations.
For the second and fourth rows the right coefficients are
polynomials in $B-s$ since they come from the constant endpoint
and the simple fraction at $-h$ respectively in the
[full primitive](paired_triangles.md#a-one-arm-integral-and-its-full-primitive).
For the third the only extra pole $B+b$ is a branch point.
Differentiating a right angle passes to the first row.
Thus the extra right poles cannot enter a different row by
transport. A derivative of a left angle only adds left poles.

At $-g$ both left factors have class $A+a$. The right factors
after multiplication use at most one power of $b$ and at most
one of $a$ after clearing the squared denominator. At $B+h$
the first right factor has class $C+b$ and the left evaluation
has denominator $C+b$. At $B+b$ the first right factor is
$-Cb^2$. The other evaluations are immediate. This proves the
separate degree bounds for all sixteen resulting classes.

Possible poles in $a$ come from the leading coefficients, the
differences of the listed sites and the original factors $a,A+a$.
Thus they are contained in
$$
        0,\quad -A,\quad -r,\quad -Ar/(A+r)
                 \qquad (r=B,B+b,B+h)
$$
and infinity. These include the zeros in $a$ of every class.

## Inner list

As in the [two-arm reduction](paired_twelve.md#the-inner-triangle-in-the-same-coordinate),
use $x=b+k$ for the first lower limit and $a+i$ for the second.
Call the last shifted integration coordinate $y$.
By [separation of the two pair sums](last3.md#a-separation-inside-the-tripod-recurrence)
the finite $y$ poles are contained in
$$
                  0,\quad 1,\quad -1,\quad -x,\quad -x/(1+x).
$$
The possible classes before that integration, **keeping** factors
in $x$, are
$$
                1,\quad y,\quad y+1,\quad y-1,\quad
                x+y,\quad x+1,\quad xy.
$$

One restriction on evaluations matters. The classes $y,y-1$
need no simple fraction at $y=-x/(1+x)$. To see this, expand all
translated numerator powers before the first lower limit is
taken. The coefficients of the [paired logarithms](ten5.md#inner-integrals-depend-on-the-second-arm-by-the-same-rule)
are computed at their poles before endpoint evaluation, hence
independent of $x$ except for polynomial coefficients. In
particular a logarithm of class $y$ or $y-1$ has no rational
multiplier pole at that site. The same holds for the exceptional
integral of class $y$ because its multiplier apart from the root
is Laurent in $y$. The three arctangents carry class $xy$,
including the root from the first lower limit. The other boundary
angles have class $x+y$. The odd rational primitives at the first
lower limit have class $x+y$ or $x+1$. The remaining algebraic
terms use only $1,y+1$. Finally the differentiated functions
on the [angle list](elliptic0.md#the-bound-on-the-last-integrated-ratio)
pass to $x+y,x+1,y+1$, and a paired logarithm passes to the
class of its endpoint. Thus the same restriction holds throughout
the reduction by parts. A lower integral introduced by the
exceptional term uses $x+y$ or $y+1$.

Evaluate these classes at $y=a+i$, the allowed poles, and infinity
using leading coefficients. At the last listed pole, $x+y$ and
$xy$ have class $x+1$, as does $y+1$. This gives the nine classes
$$
        1,\quad x,\quad x-1,\quad x+1,\quad a+i,\quad
        a+i-1,\quad a+i+1,\quad a+i+x,\quad (a+i)x .
$$
Since $a$ enters only in the polynomial translation and lower
limit, the only extra finite poles in $a$ are the five $y$ sites
minus $i$.

## Evaluation of the conics and the last moving parameter

The combined list has twelve finite sites in $a$. In fact
$$
          \frac{A(B+h)}{A+B+h}=i+\frac{x}{1+x}.
$$
All are fractional linear or constant in $b$. For each product
of a left and right class in the sense of exterior and inner
systems, the degree in $a$ is at most two. The branch points
are rational in $b$ and are on the site list. Integration by
the conic rule introduces no new poles in $a$ beyond these
sites. At a site $a=u(b)/v(b)$ with affine numerator and
denominator multiply the evaluation by $v^2$. Its degree in
$b$ is at most four since the unevaluated product has degree
at most two in each coordinate. The leading coefficient at
infinity has degree at most two.

This argument also handles the endpoint constants. At a pole
use the physical difference from the endpoint, or $1/a$ at
infinity. When the evaluated class has even valuation, the
constant term uses its first nonzero coefficient up to squares.
At the two endpoints this means the nonzero evaluation or
leading coefficient, since distinct exterior and inner
classes share no factor involving $a$, as checked in the
[replay](paired_thirteen.py). At odd valuation no independent
endpoint constant of the function times the radical can
contribute. Indeed a constant times the radical has only
half-integer powers. For the other terms expand the downward
equations recursively. The intermediate radicals cancel in
successive ratios, so a contribution with integer exponent
comes from a lower state of even valuation and uses only its
endpoint class. This reasoning includes logarithms and the
endpoint velocities, since Laurent multiplication and integration
of a differential preserve the exponent modulo integers.

The [catalogue](paired_thirteen.json) allows evaluations even
when their numerical multipliers might vanish. It gives 1675
nonzero evaluations and the following counts of distinct classes
after discarding squares and factors independent of $b$.

| Degree in $b$ | 0 | 1 | 2 | 3 | 4 |
|---|---:|---:|---:|---:|---:|
| Classes | 1 | 27 | 129 | 182 | 86 |

Each of the two systems before integrating $a$ has depth at
most three. Thus the result after integrating $a$ has depth
at most seven. Apply [moving elliptic transport](last3.md#transport-on-a-moving-elliptic-curve)
to each $b$ integral while varying $i$. It costs at most
$2(7+1)=16$ differentials. Include one more for $i$ itself.
Complete periods of different curves may occur in products
on the same parameter interval. The initial values at regular
$i$ use meromorphic integrals on fixed covers.
Use common physical cutoffs throughout, split at collisions
and singular values, and continue both period columns together.
The [absolute convergence](paired_twelve.md#pairing-and-convergence)
of the original combined expressions ensures cancellation of
divergent pieces almost everywhere in $k$.

## A full positive test

In the normalized [twelve-length control](paired_twelve.md#a-positive-twelve-length-control)
insert the further rational weight $i^{-3}k^{-2}(1+k)^{-2}$.
At fixed $k$ substitute $M=(1+k)i+k$. The bracket in that
calculation is $2\int_0^1 v^4(M+v^2)^{-3/2}\,dv$.
Integrating $M$ from $k$ to infinity gives
$$
 4\int_0^1\frac{v^4\,dv}{\sqrt{k+v^2}}
   =\frac{(2-3k)\sqrt{1+k}+3k^2\operatorname{arsinh}(1/\sqrt k)}2 .
$$
Hence after thirteen integrations the answer is
$$
 \frac{\pi^3}{268800(1+k)^2}
       \left(2-3k+\frac{3k^2}{\sqrt{1+k}}
                        \operatorname{arsinh}(1/\sqrt k)\right).
$$
Set $t=1/\sqrt{1+k}$, so the inverse hyperbolic sine becomes
$\operatorname{artanh}t$. After removing $\pi^3/268800$ the last
integral is
$$
  2\int_0^1\left(5t+3\left(\frac{\operatorname{artanh}t}{t^2}
 -\frac1t\right)-6\operatorname{artanh}t
       +3t^2\operatorname{artanh}t\right)dt=12-16\log 2 .
$$
The three moments starting with the parenthesized difference
are $1-\log 2,\log 2,(1/2+\log 2)/3$. Thus this weighted test
has the exact value $\pi^3(3-4\log2)/67200$. Positivity justifies
the exchange of integrations. No physical numerator is replaced
by the test weight.

~~~sh
python3 -B paired_thirteen.py | cmp - paired_thirteen.json
~~~
