# One cubic vertex on the four classes with a paired hard edge

At the [soft frame](soft_core.md) the contribution of the four classes
to $[\tau^3]D\mathcal O_4(x)[x^3]$, before the factor $(384/\pi)^2$
in [the equation for $u_7$](projections.md#the-remaining-two-coordinates),
is
$$
 \boxed{\displaystyle
 \begin{aligned}
  \frac{8577515465324243227764501492682680124193}
       {3615532621230364439375479859879958028800000000}\pi^2\\
  {}-\frac{141676406672075327817943827726029321}
         {589397174092335778088198222727924940800000}\pi^4<0 .
 \end{aligned}}
$$

The [paired graph values](marked_pairs.log) and
[other placements](marked_double.log) include their signs,
orbit sizes and automorphism divisors. Here $e$ carries the single
hard mark, $f$ carries the other two and $g$ is the soft edge.
Apply the multipliers to the two numerator formulas specified below.
The multiplier for $g\ne e,f$ includes the doubled derivative
convention of [the original calculation](soft_double.md#the-integral).
Each representative there still carries its indicated orbit size.

| Three-input class | $(e,f)$ | Four-input graph for $g=e$ | Multiplier for $g=e$ | Multiplier per $g\ne e,f$ | Graph and soft-slot choices |
|---:|:---:|---:|---:|---:|---:|
| 16 | $(1,3)$ | 32 | $1/2$ | $-1/4$ | 12 |
| 18 | $(1,4)$ | 35 | $1/4$ | $-1/8$ | 8 |
| 29 | $(0,1)$ | — | $0$ | $1/8$ | 4 |
| 30 | $(0,5)$ | 42 | $-1/4$ | $1/8$ | 10 |

The two orders on $e$ and the placement $g=2$ in class 29 have
zero linear and quadratic bare factors. A third mark on $f$ gives
three vertical columns in a two-dimensional space. These zeros
survive every area insertion.

## The ten choices of vertex

Use the [period determinant](soft_core.md#the-remaining-polynomial)
$U$ and incoming vertex areas $A_i$. Replacing one area by its cube
and summing replaces the scaled area product by
$$
 \left(\prod_{i\in\Gamma}UA_i\right)
 \sum_{\substack{i\in\Gamma\\\mathrm{vertices}}}(UA_i)^2 .
$$
The soft area and the bare factor each vanish at $\tau=0$.
Thus the soft square gives zero through cubic order. Both the constant
and the linear terms of the other nine squares enter.

For velocity $Q=(q,r)$ in the three cyclic hard orders let
$M$ denote the product of the three scaled hard areas and
$\dot M$ its derivative at $\tau=0$. For the
[paired formula (2)](soft_pairs.md#four-fractional-integrals) and
[other placements (1)](soft_double.md#the-integral) perform the replacements
$$
 \begin{aligned}
 M&\longmapsto M
   \sum_{\substack{i\in\Gamma\\\mathrm{vertices}}}(UA_i)^2,\\
 \dot M&\longmapsto
   \dot M\sum_{\substack{i\in\Gamma\\\mathrm{vertices}}}(UA_i)^2
   +2M\sum_{\substack{i\in\Gamma\\\mathrm{vertices}}}
     (UA_i)(U\dot A_i).
 \end{aligned}
$$
All quantities on the right are at zero. In the second formula
double the entire derivative, including the last sum.
Let $a,b,c,d$ be the remaining fractions for the soft input, the
single hard input and the pair on $f$, respectively. Write
$\delta=c-d$, $\chi=dr+\delta q$ and $\delta Y_v=UA_v(0)$ at a core
vertex $v$. In the two original current directions $X_v,Z_v$ the
ordinary derivative is
$$
 \left.\frac{d}{d\tau}
 \sum_{\substack{v\\\mathrm{core\ vertices}}}(UA_v)^2\right|_{\tau=0}
 =
 \delta\sum_{\substack{v\\\mathrm{core\ vertices}}}
 Y_v(rX_v+\chi Z_v)
 \begin{cases}
 2(a-b)&g=e,\\
 1&g\ne e,f .
 \end{cases}
$$

The [centering map](soft_pairs.md#centering-and-the-two-orders-of-a-pair)
has determinant $1+\tau(2q-r)/3$. Four determinant powers come from
the bare factor, twelve from the areas. Pulling back the quadratic term
therefore gives
$$
 [\tau^3]\left(1+\tau\frac{2q-r}{3}\right)^{16}
 \left(\frac{\tau}{1+\tau(2q-r)/3}\right)^2
 =\frac{14}{3}(2q-r).
$$
Replace $4(2q-r)$ by this value in the paired formula and $8(2q-r)$
by $28(2q-r)/3$ in the doubled formula. The centered alternating
quadratic still vanishes because a quadratic alternating in the
three hard labels vanishes on all three reflection lines.
The determinant power remains even, so the odd hard orders again
double the cyclic contribution. For $g=e$ the interchange of the
two pairs supplies the other factor two, canceling the Pfaffian
divisor four. For $g\ne e,f$ the negative orientation of the six-column
determinant remains and the hard-order factor cancels the derivative
doubling.

## Integration and checks

For $g\ne e,f$ only the first variation depends on the soft fraction
and that dependence is affine, so the midpoint remains exact.
For $g=e$ use both ordered intervals on $e$. The
[same fractional moments](soft_pairs.md#four-fractional-integrals)
give integer numerators with common denominators $1038874636800$
and $519437318400$ for $g=e$ and $g\ne e,f$, respectively.

For any proper nonempty subset of core edges let $h$ be its cycle
rank. With the fractions still symbolic the [replay](marked_double.py)
checks 13,744 bare power vectors. Including the Jacobian, each
sums to more than $11h/2$ on this subset. Each area monomial is the
complement of a spanning tree and contributes at least $h$ powers there.
Thus the twelve area factors give a strict lower bound
$11h/2+12h=35h/2$ before the fractional integrals.

The two extra scaled areas increase the length degree from $49$
to $57$ and the pole from $31/2$ to $35/2$. For a monomial of
length powers $k_i$ the Jacobian gives
$$
 \alpha_i=k_i+1+\mathbf1_{i=e}+2\mathbf1_{i=f}+\mathbf1_{i=g},
 \qquad
 \sum_{\substack{i\\\mathrm{core\ edges}}}\alpha_i=70.
$$
In the off-edge sum the power of $T_g$ is included before collecting
placements. Separate the seven powers $8,\ldots,14$ of $T_f$
and recover the missing $T_e$ power by homogeneity. The
[angular collector](angular.md) evaluates both rational coordinates
at total power $70$.

The [paired replay](marked_pairs.py) and [off-edge replay](marked_double.py)
compare all ten explicit cubings in the thirteen-edge determinant
with the product rule for both orders on the three paired graphs
and all 27 nonvanishing off-edge positions. At fixed hard fractions
each signed sum over soft positions also agrees with the independent
[summed insertion](soft_sites.py). The full length expansion is
checked at fixed lengths against integration of the fraction polynomial
before splitting by $T_f$. Each scalar ordering is tested against
the [individual period](soft_core.py). The sign checks bound $\pi$
by the adjacent alternating truncations of
$16\arctan(1/5)-4\arctan(1/239)$ with 32 and 33 terms in the first
series and 11 and 12 in the second.

Use the [angular dependencies](angular.md#replay). The second command
reads the first receipt to assemble the four complete classes.
The seven expansions contain 405,218,714 nonzero terms in total.
The largest temporary scalar input uses 1,877,708,448 bytes.

~~~sh
python3 -IB marked_pairs.py | cmp - marked_pairs.log
python3 -IB marked_double.py | cmp - marked_double.log
~~~
