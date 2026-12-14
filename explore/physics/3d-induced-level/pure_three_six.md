# A sixth-order obstruction at every high count

Keep [the fourth-order conventions](pure_three_four_lift.md).
For real charges $u,v$ with $uv(u^2-v^2)\ne0$ write
$b=v/u$. The zero-level quantum answer in relative degree
three satisfies
$$
 E_7^{3,a}=E_\infty^{3,a}=0
 \qquad(a\ge10,\quad b\notin\{2,-2,1/2,-1/2\}).
 \tag{1}
$$
In fact the sixth differential removes the entire
$A_0c_3$ string also at $b=-2,-1/2$. The assertion is on
the count filtration. It leaves the lower counts and the
comparison of full dimensions open.

## A necessary condition on the first correction

Use the rational operator notation of
[the fourth-order tests](pure_three_four.md) and work in the
quotient on the count interval $[a-6,a]$. The double-pole
comparison is again a filtered isomorphism in degree three.
As for the lower maps, all operators to order six extend to the
localized columns by normal ordering, including their identities
through this order. This uses the finite number of root letters
consumed by each term. The sixth operator need not be evaluated
explicitly.

Write $X=A_0c_3$ at count $a$, with divided powers of $B$,
or take a total derivative. Recall that $A_0$ has numerator
$B^a\phi_{1,1}\phi_{2,1}/a!$ and denominator $p_1p_2$.
If the sixth differential vanishes on this class, take a lift
through the interval, with successive signs chosen so that
$$
 D Y=Q_2X,\quad
 D Z=Q_2Y-Q_4X,\quad
 D W=Q_2Z-Q_4Y+Q_6X .
 \tag{2}
$$
Indeed the incoming changes of representative on earlier
pages can be absorbed in full boundaries. There are no
incoming fourth or sixth maps from the degree-two row at
these counts. Odd count shifts are absent.

No quantum operator can remove the spectator ghost of $X$.
Thus the partner term of $Y$ is a $\delta$-cycle, and its
curl is independent of the marked variable by the ghost-free
part of the middle equation of (2). By the same simple-pole
reduction as for [the ghost lift](pure_three_four_lift.md#reducing-the-test-to-two-finite-systems),
represent it by terms with partner index one, simple poles
and overall derivatives. The last two equations of (2),
on their ghost-free components, are now exactly the pair of
equations used for the [fourth-order double-curl
test](pure_three_four.md#two-partner-slots), with $Y$ in place
of $X$ and $Z$ in place of the first correction. That calculation
only requires the indicated partner form of $Y$ and those
two components of the equations. In particular it does not
use gauge invariance of the curl. This distinction matters
here since $DY$ is prescribed and nonzero.

Consider the overall derivative order carried by $X$.
The equations at this order separate by the derivative-order
arguments of the two cited tests. Before overall differentiation
the count of $Y$ is $a-2$, its excess weight is seven, and
the curl is a functional $F$ of polynomial degree three.
Use dual variables
$$
 x=X_1+X_2,\quad p=X_1X_2,\quad
 w=Y_1+Y_2,\quad q=Y_1Y_2,
 \qquad h_j=X_1^j+X_2^j+b(Y_1^j+Y_2^j).
$$
There is no marked variable since the curl is independent of it.
Passing the first equation of (2) to the one-ghost gauge test
shows that $F$ annihilates multiples of $h_1,h_2$ and satisfies
$$
 F(h_3)\ne0.
 \tag{3}
$$
Indeed the ghost of $X$ has index three and the corresponding
one-ghost curl of $Q_2 X$ is $-(b^2-1)/3$ times the two
positive scalar jets multiplied into the numerator coefficient
of $A_0$. It is constant and nonzero in the polynomial chart.

Away from the four ratios in (1), both residues of the
double-curl test apply. They require divisibility by
$\phi_{1,1}$ and by $\phi_{2,1}$, hence
$$
 F(pw)=F(qw)=0 .
$$
But in the ring modulo $h_1,h_2$,
$$
 x=-bw,\quad p=b(b+1)w^2/2-bq,\qquad
 h_3=-3b(b+1)w\big(q-(b+2)w^2/6\big).
$$
Thus $pw,qw$ span the whole degree-three piece, contradicting
(3). The [fourth-order answer](pure_three_four_lift.md)
has only this string left outside those four ratios, proving
(1).

## Negative double ratio

At $b=-2$ the test still requires divisibility by
$\phi_{1,1}$. Check this directly on the first two equations
of (2) with the [same finite matrices](pure_three_four_lift.py),
using the opposite sign of the second correction if necessary.
Add the requirement on the first correction that every
$\psi_{1,1}$ coefficient lacking $\phi_{1,1}$ vanish.
Indeed its curl term is multiplied by $-\phi_{2,1}$ and the
other species gives only multiples of $\phi_{1,1}$. Each
forbidden coefficient therefore gives its own row with a
single unit entry. The same argument separates each overall
derivative order. The ranks before and after adjoining the
column for $X$ become

| $b$ | before | after |
|---|---:|---:|
| $-2$ | 394 | 395 |
| $2$ | 395 | 395 |

The first line excludes a lift, and exchanging species covers
$b=-1/2$. The second line shows why this particular test
alone gives no conclusion on the positive double ratio.
The [replay](pure_three_six.py) and [receipt](pure_three_six.json)
use exact rational elimination.

~~~sh
python3 -B pure_three_six.py | cmp - pure_three_six.json
~~~
