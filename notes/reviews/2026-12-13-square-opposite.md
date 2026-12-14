# Independent reversal and endpoint checks on the opposite square

The [finite word formula](../../explore/line-defects/4d-cs-crossing/chambers/square-opposite/README.md)
uses the signed density of graph 4. The [replay](2026-12-13-square-opposite.py)
starts at the eight-resistance numerator and checks all twelve rational
coefficient values in the three samples. It retains both pole families
until the final comparison and integrates the two transverse variables
in reverse order.

For a triple with pair sum of products $R$, the direct three by three
Jacobian determinant is $-R^{-3}$. The other triple has the same sign.
The transverse resistances stay fixed. The logarithmic scale derivative
of $A+B$ on its unit section is minus one. Thus on positive rays there
is no additional absolute scale factor. Substitution in the three
original determinants verifies (2) at two distinct inverse heights
per sample.

Integrate $c$ first. Write $z=D\sqrt{1+kd}$, $x=z^2$. The integrand
with measure $dz$, after taking out $2 k^{i-j}\mathrm B(i+1,5/2-i)$,
has denominator $x^2(1+x)^3$ and numerator
$$
 (1+x)^{2-i}\sum_{a=0}^j(-1)^{j-a}\binom ja
    D^{3-2(i+a)} x^{i+a}.
$$
Indeed the original bracket is affine in $c$ with coefficients
$1+kd$ and $1+W+D^2d=(1+z^2)/k$. Resolve the numerator in the basis
obtained by differentiating
$$
 z^{-1},\quad z^{-3},\quad z/(1+z^2),\quad
 z/(1+z^2)^2,\quad\arctan z
$$
and multiplying by the common denominator. The degree is at most
four. Exact linear solution and recombination give the rational
endpoint terms and the coefficient of $\arctan(1/D)$.

For each pair of pole powers in $A$, first move all negative
powers to the numerator and divide polynomials. After subtraction
of the quotient, multiply each candidate pole term through by the
denominator and solve the coefficient system for both families.
The replay checks the polynomial identity in every solve. The
interchange $(E,F)\leftrightarrow(G,T)$ swaps precisely the two
endpoint contributions and leaves the polynomial integral invariant.
The simultaneous interchange $(E,G)\leftrightarrow(F,T)$ with the
corresponding $k$ also passes. Folding gives all four claimed
coefficients at each sample with the normalization
$4\cdot192/2359296=1/3072$.

## Collision factors and limiting constants

In the notation of (5) let $B=(1+W)+2r+(1+Z)r^2$ be the magnitude
of the slope of $J/E$. The evaluations controlling collisions are
$$
\begin{aligned}
 (1+r)D^2-ZB&=(W-Zr)(1+kr),\\
 (1+r)^2D^2-(Z+W)B&=-(W-Zr)^2,\\
 r(1+r)D^2+(1+r)B&=(1+r)(1+kr)(1+W+r).
\end{aligned}
$$
There is no need to take a resultant between $N$ and
$1+r+rE$. The quotient terms and the pole terms use separate
lists of letters. With $\lambda=kr$ the three identities give the
listed rational factors. The sole quadratic slope equation is
$kB=(1+\lambda)^2+D^2$. In the next variable, differences of
$B_*$ with $-k,-Q,-1\pm iD$ have numerators
$(k-1)^2+D^2,k D^2,D^2\mp iD(k-1)$ over $k-1$. This reproduces the
claimed moving letters and yields only $0,\pm i$ at the last stage.

At $v=0$ the nonconstant roots give $1+\delta$ and
$1+\delta/(1+W)$ with $\delta=W/Z$. In particular both are above
the unit interval, and the integral of the absolute kernel difference
is
$$
 \log\frac{1+W+\delta}{1+\delta}\le W.
$$
For any fixed logarithmic endpoint power $m$, substitute
$1-y=\delta t$. The difference in absolute measures is bounded by
$2W\,dt/(1+t)^2$ for small $W$. The integral with
$|\log(1-y)|^m$ is therefore bounded by a constant times
$W(1+|\log\delta|^m)$, which tends to zero. This justifies the
constant-term replacement even inside words after extracting the
fixed endpoint letters. The split at $1-\sqrt\delta$ sends the
nearby pair to $0,-1$ on the final piece, as required.

The other starting logarithms follow from
$W=D^2u/k$ and $\delta=u/[k(1-u)]$. At $u=0$ the respective
constants of $-\log W$ and $\log\delta$ are
$\log Q-2\log D$ and $-\log Q$. Both use only the listed final
letters. Escaping unit-interval letters integrate to zero up to
fixed logarithmic powers by their reciprocal distance bounds.
At $D=0$ the remaining arctangent gives $\pi/2$. The last
Möbius substitution and a split at zero introduce no letter
outside level four. This checks the claimed weight bound six for
this contribution.

~~~sh
OPENBLAS_NUM_THREADS=1 python3 -B 2026-12-13-square-opposite.py | cmp - 2026-12-13-square-opposite.json
~~~
