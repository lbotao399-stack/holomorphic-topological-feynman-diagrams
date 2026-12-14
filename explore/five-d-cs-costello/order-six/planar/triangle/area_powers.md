# Uniform bounds on all area powers of a marked chain

Consider a [marked chain](chain_state.md) of $h=n+1\ge2$ stars
with any number of turns. Divide the signed integral by its bare
value. This is a probability law, since the original density has
constant sign. For an integer $j\ge2$ let $S_j$ denote the sum of
the $j$th powers of the $2h+1$ normalized final face areas. With
$(x)_j=x(x+1)\cdots(x+j-1)$, choose $b=n+3$ when
$(n+2-j)(j-1)!\ge(n+1)_j/(2n+1)^{j-1}$, and
$b=n+7/2$ otherwise. Then
$$
 \boxed{\displaystyle
 \frac{2j!+(n+1)_j/(2n+1)^{j-1}}{(b)_j}
   < \mathbb E S_j <
 \frac{2j!+(n+1)_j}{(n+3)_j}.}                                  \tag{1}
$$
Both inequalities hold even conditional on all normalized data
of the inner $n$ stars. In particular one may reweight the chain
by any nonnegative integrable function of these data with nonzero
mean. At four vertices this puts the second moment on **every**
one of the 27 chains strictly between $8/49$ and $4/7$.

## Proof

In the [outer-star recursion](chain_state.md#retain-the-mark-in-the-electrical-network)
write $\rho=\rho_A$ for the retained ratio, with $0<\rho<1$.
Use the share variable
$$
                m=\frac{(1-\rho)t}{1-\rho t}.
$$
After multiplication by the weight in (2) there, its density on
$(0,1)$ is proportional to
$$
        m^{-1/2}(1-m)^{n+2}(1-\rho+\rho m)^{-(n+1)/2}.
$$
Indeed $t=m/(1-\rho+\rho m)$ and the scale of the remaining
simplex is $(1-t)/(1-\rho t)=1-m$. The new areas are
$$
      (1-m)X_B+mr,\quad (1-m)X_C+m(1-r),\quad
      (1-m)X_A\,a_i\quad(1\le i\le 2n+1).
$$
Here $a_i$ are the fixed inner areas of sum one,
$r=(H_{AB}+s_As_B)/(d_A-s_A^2)$ is between zero and one,
and $(X_A,X_B,X_C)$ independently has Dirichlet parameters
$(n+1,1,1)$. This extends the [single outer star](inside_three.md)
comparison to arbitrary power and chain depth.

The conditional mean at fixed $m$ is convex in $m$. It increases
with $\sum a_i^j$, and as a function of $r$ it is convex and
symmetric around $1/2$. For the lower envelope take $a_i=1/(2n+1)$
and $r=1/2$. At $m=0$ its value is the first fraction with $b=n+3$ by the
Dirichlet moments. Its derivative there divided by $j$ is
$$
 \frac{(j-1)!}{(n+3)_{j-1}}
 -\frac{2j!+(n+1)_j/(2n+1)^{j-1}}{(n+3)_j} .
$$
After clearing factors, nonnegativity is exactly the displayed
test for $b=n+3$. Strict convexity then gives the first inequality
since $m>0$. When the derivative is negative, drop both positive
translations in the first two shares. This leaves their original
contributions and the inner contribution multiplied by $(1-m)^j$.
The mean of that factor is at least $(n+3)_j/(n+7/2)_j$ because
the tilt relative to the beta law of parameters $1/2,n+3$ is
decreasing, as is the factor itself. This proves the other case.

## Upper envelope

Take $r=1$ and replace the inner sum of powers by one.
Write $G(m)$ for this convex upper envelope and $U=G(0)$
for the upper value in (1). First average under the untilted
beta law with parameters $1/2,n+3$. The result is
$$
          \frac{(n+1)_j+j!+(3/2)_j}{(n+7/2)_j}.
$$
Indeed the four shares consisting of the three rescaled simplex
shares and $m$ have Dirichlet parameters $n+1,1,1,1/2$.
Adding the last share to $B$ gives the stated numerator.

This average is strictly less than $U$. For the denominator ratio,
multiplying the individual factors and applying the arithmetic
and harmonic mean inequality gives
$$
 \frac{(n+7/2)_j}{(n+3)_j}\ge
  1+\frac{j}{2n+5+j}.
$$
For the numerator ratio use
$(3/2)_j/j!\le1+j/2$, by induction, and
$\binom{n+j}j\ge n+j$. Thus
$$
 1+\frac{(3/2)_j-j!}{(n+1)_j+2j!}
   \le 1+\frac{j}{2(2+n+j)} <1+\frac{j}{2n+5+j}.
$$
Finally $G(m)-U$ is convex, vanishes at zero and has negative
untilted mean. It is nonpositive up to a crossing and nonnegative
afterwards, allowing a crossing at one. The positive tilt
$(1-\rho+\rho m)^{-(n+1)/2}$ decreases. Replacing it by its
value at the crossing can only increase the signed integral.
This proves the strict upper bound.

## All 55 marks and the difference of the two sixth-order sums

The [affine estimates](angular_affine.md) and (1) improve the
[radial comparison](radial_ratio.md#sum-over-all-55-marks).
In the [marked notation](marked.md) and the [corner notation](README.md)
the resulting strict intervals are
$$
\begin{aligned}
59366520 &<10^{12}D_4(S_2)<254062697,\\
-114438411 &<10^{12}(k_6^{\rm top}-D_6(1)/6)<-113627176,\\
-1025414 &<10^{12}(D_6(1)-T_6(1))<3841991 .
\end{aligned}
$$
In particular a sign estimate on the unmarked $T_6(1)$ transfers
to the marked sum with a known additive error. The last interval
does not determine the sign of the difference.

Here are the multiplicities and the calculation. Use the
[three fixed-side and six turning disks](turn_joint.md)
together with the [three two-corner terminal stars](terminal31.md).
Let $B,P$ be the total bare and inserted periods of these twelve
marks. For the remaining eighteen chains take the common bare lower
bound
$$
 L=\frac{6\cdot843967127159956681+761856471687284619}{10^{24}}
$$
from the [size-four row](chain_state.json). The first term counts
the six longer single turns, the second all twelve double turns.
For a lower and an upper bound respectively take
$$
 (r,x,y)=
 (1/12,8/49,4591778),\qquad
 (207/200,4/7,-31554901).
$$
The two bounds on the total insertion are then given by
$$
 P+r\big(4A_4+D_2(S_2)/40-B\big)+(x-r)L+3y/10^{12}.
$$
Indeed the four remaining terminal stars obey the radial bound
with factor $r$. The eighteen chains improve it to $x$ by (1),
and the coefficient $x-r$ has the sign for using the lower
mass in both bounds. The remaining 21 marks give three copies
of the affine comparison with seven marks each. This accounts
for $12+4+18+21=55$ with no overlap.

Use the [marked conversion](ternary.md#lower-terms) and subtract
the [exact corner conversion](low.json) with a common value of
$\pi^2$ before rounding. The endpoints are affine in this
quantity. The [program](area_powers.py) uses rational arctangent
bounds and also checks the envelopes in 1,440 beta integrals.
These use terms of the expansion of
$(1-\rho(1-m))^{-(n+1)/2}$ in powers of $\rho$, shifting the
second beta parameter by each test order. The [receipt](area_powers.json)
also includes the interval after using the older absolute
bound on $D_6(1)/6$.

~~~sh
python3 -B area_powers.py | cmp - area_powers.json
~~~
