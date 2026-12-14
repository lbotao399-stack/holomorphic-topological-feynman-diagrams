# Seven integrations on all six triangle-free cores

The [358 six-loop placements without a triangle](fold.md) now have
**seven-dimensional formulas**, with the original 13 scalar sums.
Use the same vertices, five lengths and conventions as in
[the adjacent calculation](adjacent.md). The first additional
integration uses just one common elementary angle on each of four
cores, and at most four common integrals of meromorphic differentials
on an elliptic curve on each of the other two. The second uses the
[fixed-shape equation](seven5.md#transport-in-the-second-exterior-direction)
with at most four successive meromorphic differentials. All counts
are upper bounds. These reductions leave the final seven integrations
and possible relations of their values open.

## Setup

Remove vertices 0 and 7, retaining the ten exterior lengths.
The four terminals in physical order are the far ends of $x,y$
in the [adjacent table](adjacent.md#affine-data), then vertices
8 and 9. Take edge numbers and vertices from zero. Reduce the
conductance network to these terminals. Write $g_{ij}$ for the
terminal conductances in a specified order, indexed $0,1,2,3$.
Use the shape in that order
$$
 L=\frac{g_{02}g_{13}-g_{03}g_{12}}{g_{01}g_{23}-g_{03}g_{12}}.
 \tag{1}
$$
In physical order this is the ratio of shift differences by
[the grounded calculation](seven5.md#four-terminal-network).

As there, write $\tau$ for the terminal tree sum and $V$ for
the product of the ten exterior lengths times the internal
Laplacian determinant, now of order four. The exterior cotree
polynomial is $V\tau$. The full cotree polynomial $U$ divided by
$V$ depends only on the terminal conductances and the five lengths.
By the [sharp pole bound](poles.md) including the [ordered positions](fold.md#six-loops-with-ordered-marks),
the original scalar density is polynomial over $U^{15/2}$.
We give two changes of the ten exterior lengths with absolute
Jacobian $J$. A variable $z$ leaves all six terminal conductances
unchanged. Thus at fixed values of the other exterior parameters
we integrate the polynomial against $J V^{-15/2}\,dz$ before
performing the five-length rule. In both cases $z$ runs between
regular finite endpoints. The result has the same polynomial
degree bounds in the five lengths.

## A shared pair in two stars

Use the following two trivalent centers and the common pair of
their neighbors. The four untouched exterior lengths start with
the two to be used for varying the shape.

| Core | Centers | Common pair | Untouched edges in order |
|---:|---|---|---|
| 49 | 2, 3 | 5, 6 | 4, 5, 12, 13 |
| 52 | 1, 3 | 6, 8 | 6, 8, 12, 13 |
| 53 | 1, 3 | 6, 8 | 6, 8, 12, 14 |
| 54 | 6, 4 | 3, 5 | 4, 5, 6, 8 |

Eliminate the two centers independently. The triangles produced
have conductances $(a,b,z)$ and $(c,d,G-z)$ with the last
conductance on the common pair. Take all entries positive.
Fix $G=1$ by homogeneity. The seven other exterior data besides
the first two untouched lengths and $z$ are $a,b,c,d,G$ and the
last two untouched lengths. Put
$$
 A=ab+(a+b)z,\qquad B=cd+(c+d)(G-z).
$$
The original star lengths in opposite-vertex order are
$(a,b,z)/A$ and $(c,d,G-z)/B$. Thus $J=(AB)^{-3}$ and
$V=V_0/(AB)$ where $V_0$ is the product of the four untouched
lengths times the two-by-two internal determinant in the merged
network. This follows from the [inverse star factors](seven5.md#core-1).
Both $V_0$ and the terminal conductances are independent of $z$.

Set $Q=AB$. Up to factors independent of $z$ the first
integration is against $Q^{9/2}\,dz$ on $[0,G]$, with rational
multipliers having poles only at the roots of $Q$ and infinity.
Modulo exact derivatives it suffices to use
$$
 \int_0^G\frac{dz}{\sqrt Q}
 =\frac{2}{\sqrt{(a+b)(c+d)}}
 \left[\arctan\sqrt{\frac{z+ab/(a+b)}
 {G+cd/(c+d)-z}}\right]_0^G .
 \tag{2}
$$
The exact derivative reduction is given below.

Call the first two untouched lengths $p,q$. Trade $q$ for $L$
from (1) in physical order, with additional Jacobian
$1/|\partial_q L|$. For fixed $L$, $q$ is fractional linear in
$p$, including the possibility of constant dependence. Indeed
the inverse Laplacian entry differences in (1) are differences
of cofactors over the same grounded determinant, also before
eliminating internal vertices, by the Schur complement.
Each minor is multiaffine in the conductances by the rank-one
edge updates. Multiplying numerator and denominator by $pq$
therefore gives polynomials of separate degree at most one in
$p,q$. At the original lengths equal to the one-based edge numbers,
the [receipt](adjacent7.json) verifies $\partial_q L\ne0$ for each
core. This proves generic invertibility. The $p$ intervals are
given by $p,q>0$, excluding poles and critical values. The angle
and both endpoints in (2) are constant throughout this variation.

## Two networks with two centers each

For cores 57 and 65 use two networks in parallel on the same four
terminals. Each consists of a central edge and four outer edges.
The first central edge joins the center serving terminals $0,1$
to the center serving $2,3$. The second uses the analogous order
$0,2,1,3$. In each list below the first four lengths go to the
terminals in the indicated order and the central edge comes last.

| Core | Terminal labels for (1) | First network | Second network |
|---:|---|---|---|
| 57 | 2, 3, 8, 9 | 7, 10, 4, 5, 3 | 6, 14, 9, 13, 12 |
| 65 | 5, 8, 9, 6 | 11, 12, 5, 4, 3 | 9, 10, 8, 7, 6 |

For core 65 physical order is $0,3,1,2$ in these labels, so the
physical shape is $1-1/L$. Both shapes will be fixed.

### One network

Use terminal conductances
$$
 g_{01}=C,\quad g_{23}=D',\quad
 (g_{02},g_{03},g_{12},g_{13})=(r,s,t,st/r).
$$
All are positive and $CD'>st$. Put
$$
 R=t(r+s)+C(r+t),\qquad S=s(r+t)+D'(r+s).
$$
Then the inverse lengths, meaning the **original lengths** as
functions of conductances, and the single-network factors are
$$
 \left(\frac tR,\frac rR,\frac sS,\frac rS,
        \frac{r(CD'-st)}{RS}\right),\qquad
 V_*=\frac r{RS},\quad J_*=\frac{V_*^3}{r}.
 \tag{3}
$$
For proof let $P_1,P_2$ be the sums of the two outer conductances
at the centers, with fractions $\alpha,1-\alpha$ and
$\gamma,1-\gamma$ respectively. Let $w$ be the central conductance.
The total cross conductance $K$ satisfies
$1/K=1/P_1+1/P_2+1/w$. Eliminating the centers gives the four
cross entries as $K$ times the outer product of the two fraction
vectors. Also
$$
 C=\alpha(1-\alpha)(P_1-K),\qquad
 D'=\gamma(1-\gamma)(P_2-K).
$$
Solving gives $\alpha=r/(r+t)$, $\gamma=r/(r+s)$ and (3).
The inequality is exactly positivity of the central length.
The internal determinant is $wP_1P_2/K$, giving $V_*$ after
multiplication by all five lengths. In the coordinates
$P_1,P_2,K,\alpha,\gamma$ the absolute Jacobian of the lengths
is
$$
 \frac1{P_1^3P_2^3 K^2\alpha^2(1-\alpha)^2\gamma^2(1-\gamma)^2}.
$$
That of $C,D',r,s,t$ is
$K r\alpha(1-\alpha)\gamma(1-\gamma)$, by differentiating
the three cross entries. Division gives $J_*$.

### The two simultaneous changes

Use the parameters in (3) as follows, with $D=ab$.

| Network | $C$ | $D'$ | $r$ | $s$ | $t$ |
|---|---|---|---|---|---|
| First | $c$ | $d$ | $z$ | $a$ | $b$ |
| Second | $h-z$ | $i-D/z$ | $e$ | $f$ | $g$ |

The sum of the terminal conductances, in lexicographic pair
order, is
$$
          (c+e,h,a+f,b+g,i,d+fg/e).
$$
To keep the poles fixed introduce
$$
 p=\frac{b(a+c)}{b+c},\qquad q=\frac{a(b+d)}{a+d},\qquad
 u=\frac{g(e+f)}{e+g},\qquad v=\frac{f(e+g)}{e+f}.
$$
Thus $uv=fg$ and the rational inverse is
$$
 b=D/a,\quad c=\frac{b(a-p)}{p-b},\quad d=\frac{a(b-q)}{q-a},
 \qquad f=\frac{v(e-u)}{e-v},\quad g=\frac{u(e-v)}{e-u}.
$$
Use the positive domain for all original parameters with
$cd>D$, and impose the following $z$ conditions from the second
network
$$
  D/i<z<h,\qquad (h-z)(i-D/z)>uv .
 \tag{4}
$$
Take $h=1$ on the section. Generically this is a bijective change
before trading $e$ for $L$. Specifically $a=b$ or $e^2=fg$ can
be omitted as proper algebraic exceptions. By (1)
$$
 L=\frac{hi-(a+f)(b+g)}{(c+e)(d+uv/e)-(a+f)(b+g)}.
$$
For fixed $D,p,q,u,v,h,i,L$ solve this equation for $e$ as a
function of $a$, retaining **all** admissible roots. Multiplication
by $e(e-u)(e-v)$ gives degree at most four. The [test](adjacent7.json)
has $\partial_e L=-662358/14799409$, so this derivative is
generically nonzero. Split at its zeros, at poles, and at the
endpoints of the positivity conditions. This gives intervals in
$a$ with real algebraic branches. Persistent coincidences of
nonidentical roots can be excluded by taking the square-free
equation first.

Let $V$ be the product of the two factors $V_*$ from (3).
The full absolute Jacobian including the trade of $e$ for $L$ is
$$
 J=\frac{V^3}{ze}\,
    \frac{b(a-b)^2}{(p-b)^2(q-a)^2}
    \left|\frac{e^2-uv}{(e-u)(e-v)\partial_e L}\right|.
 \tag{5}
$$
Indeed the two fractions after $V^3/(ze)$ are from
$(D,p,q)$ to $(b,c,d)$ at fixed $a$, then $(u,v)$ to
$(f,g)$ at fixed $e$, and finally the shape derivative.
The changes to the two within-pair conductances of the second
network are translations of $h,i$.

Now put
$$
 Q=(z+p)(z+q)(h+u-z)\left(z-\frac{D}{i+v}\right).
$$
On each admissible interval in $a$ all four roots and both
endpoints from (4) are **fixed**. In (3) the first $R,S$ are
$(b+c)(z+p),(a+d)(z+q)$ and the second are
$(e+g)(h+u-z),(e+f)(i+v)(z-D/(i+v))/z$.
Consequently $V$ is $z^2/Q$ times a factor independent of $z$.
All ten lengths are rational functions of $z$ with finite poles
only at the roots of $Q$. In the last central length the factor
$1/z$ in its numerator cancels the one in $S$. By (5)
the first integration has measure $Q^{9/2}z^{-10}\,dz$ up to
factors independent of $z$. Four common integrals suffice
$$
               \int_{\text{interval (4)}}\frac{z^j\,dz}{\sqrt Q},
                 \qquad j=-1,0,1,2 .
 \tag{6}
$$
All endpoints are strictly between the two positive roots of $Q$
on nonempty regular fibers. These are ordinary convergent values.

## Reducing to the common integrals

For either square-free $Q$ above subtract derivatives of
$\sqrt Q\,g$ by subtracting $Qg'+Q'g/2$ from the numerator over
$\sqrt Q$. At a simple root $w$ the monomial $(z-w)^{-n}$,
$n\ge1$, removes a pole of order $n$ with multiplier
$(1/2-n)Q'(w)$. No other finite poles appear. In (6) additionally
remove poles at zero of orders $n\ge2$ by $z^{1-n}$ with leading
multiplier $(1-n)Q(0)$. Finally $z^j$, $j\ge0$, gives degree
$j+\deg Q-1$ with nonzero leading multiplier equal to the leading
coefficient of $Q$ times $j+\deg Q/2$. This leaves the constant
for (2) or precisely the allowed powers in (6). Evaluate every
subtracted primitive at the endpoints. No claim of independence
of the definite integrals is needed.

## Last direction and checks

Use the [transport proof](seven5.md#transport-in-the-second-exterior-direction)
with $r=p$ in the square charts or $r=a$ on a branch of the paired
charts. After factoring the constant integrals (2) or (6), the
coefficients are algebraic in this parameter, and the physical
shape is fixed. The proof uses only these conditions and the common
five-length bound. It works on an algebraic branch by using its
derivative on each regular interval. Use all branches, preserving
the absolute Jacobians and the original signs outside the measure.
As in the [marked calculation](seven5.md), contracting the radial
field on the section $G=1$ or $h=1$ removes that differential with
unit absolute factor. Absolute convergence on the initial
placements gives the same common endpoint rule by Fubini.

The [replay](adjacent7.py) tests all 32 interpolation settings
of the five lengths on each core against the cotree determinant,
checks the nonconstant shape tests, the paired Jacobian and quartic,
and the fixed-shape divergence for both transported moments.
It also checks independence of the derivative columns together
with the stated remainders at two example polynomials over the
field of 1,009 elements. This is an algebra check, independent
of any possible relations between integral values.

~~~sh
python3 -B adjacent7.py | cmp - adjacent7.json
~~~
