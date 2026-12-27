# Two commutators resolve the angular spectrum of two defining lines

Take the defining branch $\epsilon_3=0$ with
$\beta=\epsilon_2=-K\epsilon_1$, $K\ge2$, $\epsilon_1=\hbar/(4\pi^2)\ne0$.
Use two defining lines in the
[GRZ polynomial representation](https://arxiv.org/pdf/2309.16929v3#page=13)
specified below. The unscaled $t_{a,b}$ implement the
[scalar transformations](outer-action.md) by commutators.
For odd $n$ take the rotation singlet
$$
 \sum_{\substack{0\le i\le n\\\mathrm{rotated\ modes}}}
 (-1)^i\binom ni [t_{n-i,i},t_{i,n-i}].                         \tag{1}
$$
It is invariant because its label tensor is $(z_1w_2-w_1z_2)^n$.
The adjoint of (1) measures precisely the failure of the
corresponding scalar transformations to commute in this combination.
Their [outer bracket](derivations.md) vanishes since the Moyal
bracket in this singlet is constant.

On the symmetric and antisymmetric colour channels write
$\tau=+1,-1$ respectively. Let $j$ be the homogeneous degree of
a harmonic polynomial for the two-site kinetic operator.
It starts at zero in the symmetric channel and one in the
antisymmetric channel. On the entire rotation multiplet generated
by that harmonic the eigenvalues of (1) are
$$
 \begin{aligned}
 n=3:\quad &12\beta-12\epsilon_1\frac{\tau K-1}{K},\\
 n=5:\quad &90\beta^3+
 10\epsilon_1^3\frac{\tau K-1}{K}
 \left(4K^2 j(j+2/K)-10K^2+3\tau K+1\right).
 \end{aligned}                                                   \tag{2}
$$
Thus the cubic singlet separates the exchange channels by
$-24\epsilon_1$ in symmetric-minus-antisymmetric order.
The degree-five singlet separates successive $j$ in a fixed channel by
$$
 40\epsilon_1^3(\tau K-1)\big(K(2j+1)+2\big).
$$
This is also the adjoint eigenvalue on a nonzero operator block
from $j$ to $j+1$ in that channel. Adjoint eigenvalues involve
differences, so constant shifts in (2) drop out. For comparison,
the two single-oscillator contributions are exactly
$2(n+1)!\beta^{n-2}/2^{n-1}$ by the Weyl product.
The other terms record the interaction of the lines.

**Every polynomial operator in the two-site Dunkl algebra invariant
under both rotations and constant colour is a polynomial in the two
singlets (2)** on the simultaneous permutation invariants. In particular
the higher singlets give no additional angular label. This refers to
algebraic multiplets of the line operators, without a Hilbert-space
completion.

## The two coordinates

In [GRZ (2.21)–(2.23)](https://arxiv.org/abs/2309.16929v3) take
$u=(x_1+x_2)/2$ and $r=(x_1-x_2)/2$. The coordinate reflection
$\tau$ sends $r$ to $-r$. It equals colour exchange on the simultaneous
invariants. In the momentum the product of simultaneous exchange
and colour exchange is exactly this coordinate reflection, even
before passing to invariants. On a separated chamber conjugate
the operator on its input by $(x_1-x_2)^{1/K}$. This shifts
$\partial_r$ by $1/(Kr)$. The centre and relative momenta are then
$$
 P=\frac\beta2\partial_u,\qquad Y=\frac\beta2 D_r,\qquad
 D_r=\partial_r+\frac1{Kr}(1-\tau).
$$
Indeed before the shift the first momentum is
$\beta(\partial_u+\partial_r)/2+\epsilon_1\tau/(2r)$.
This fixes the sign of the reflection term. After the shift these
operators preserve polynomials, since
$$
 D_r r^b=\left(b+\frac{1-(-1)^b}{K}\right)r^{b-1}
$$
on each monomial (zero for $b=0$). This specifies the polynomial
extension used here. It differs from the negative-power shift in
the [cluster quotient](collision/fusion.md).

For $\operatorname{Sym}$ the average over all orderings, the scalar action is
$$
 t_{a,b}=\frac1\beta
 \sum_{\substack{s\in\{1,-1\}\\\mathrm{sites}}}
 \operatorname{Sym}\big((P+sY)^a(u+sr)^b\big).
$$
Let $E=u\partial_u+r\partial_r$ count polynomial degree.
The rotation generators are
$$
 t_{2,0}=\frac\beta2(\partial_u^2+D_r^2),\qquad
 t_{0,2}=\frac2\beta(u^2+r^2),\qquad
 t_{1,1}=E+1+1/K .
$$

## Harmonics and the full invariant algebra

The angular operator $J=r\partial_u-uD_r$ reverses reflection
parity. It commutes with all three rotations since
$[D_r,r]=1+2\tau/K$, $[D_r^2,r]=2D_r$ and $[D_r,r^2]=2r$.
Expansion gives
$$
 J^2=(u^2+r^2)(\partial_u^2+D_r^2)-E(E+2/K).
$$
Consequently $-J^2$ has eigenvalue $j(j+2/K)$ on a degree-$j$
polynomial killed by $\partial_u^2+D_r^2$. Multiplication by
$u^2+r^2$ preserves the eigenvalue. In each parity the lowest
power of $r$ is $b=0$ or $1$. If $c_b$ denotes the coefficient of
$u^{j-b}r^b$, the harmonicity recursion is
$$
 \left(b+2+\frac{1-(-1)^b}{K}\right)
 \left(b+1+\frac{1+(-1)^b}{K}\right)c_{b+2}
 =-(j-b)(j-b-1)c_b.
$$
Every allowed parity has one solution up to scale. In a fixed
total degree, the resulting radial multiples have distinct
eigenvalues within each parity and their number equals the number
of monomials there. This proves completeness.

For the operator statement, constant colour invariance on two
defining colours leaves just the identity and colour exchange by
the symmetric and exterior decomposition. On simultaneous
invariants replace that exchange by $\tau$. Before restriction
one can average an invariant operator over the constant colour
group, then project to simultaneous invariants. The polynomial
operator algebra in $P,u,Y,r,\tau$ has ordered basis with reflection
at the right. Commuting momenta to the right gives spanning.
Independence follows on $r\ne0$ by taking highest differential
orders at the two distinct reflected points. The two jets there
can be prescribed independently, and the leading symbols of the
momenta are the ordinary derivatives times $\beta/2$.

Give the four coordinate and momentum letters degree one and the
reflection degree zero. In each reflection coefficient the top
rotation invariant is a polynomial in $Pr-uY$ for the commuting
symbols. Indeed the two columns $(P,u)$ and $(Y,r)$ rotate together
and the determinant classifies invertible two-column matrices
under left $SL_2$. Restriction to columns $(1,0),(0,t)$ gives
polynomial dependence on the determinant, which extends to
singular columns by density. Commuting with $\tau$ leaves only
even powers. Subtract the corresponding powers of $\beta J/2$
and descend in degree. This also works if one starts with a
projected operator, since the permutation projector commutes with
the rotations.

Thus the invariant algebra on these states is
$$
 \mathbb C[J^2,\tau]/(\tau^2-1).
$$
There is no further polynomial relation by the infinite spectrum
in both channels. The first line of (2) recovers $\tau$. In the
second, the coefficient of $-J^2$ is invertible in both parity
sectors since $K\ge2$. This proves the generation assertion.

## Exact verification and higher degrees

The [direct operator calculation](pair_spectrum.py) sums all
orderings in (1) by conditioning on the leftmost letter.
For the first site, after extracting $(-\epsilon_1/2)^a$, a
left momentum on $u^c r^d$ gives
$$
 Kc\,u^{c-1}r^d + \big(Kd+1-(-1)^d\big)u^c r^{d-1}.
$$
A left position multiplies by $u+r$. Add the reflected site by
keeping the input parity and doubling. Divide each sum of orders
by $\binom{a+b}{a}$. At odd $n$ interchanging $i$ with $n-i$
shows that the reversed products in (1) double the forward result.

After clearing $K^2$ the calculations are polynomial identities in
$K$. For each parity $\delta=0,1$ the [comparison](pair_spectrum.log)
uses all $u^a r^{2b+\delta}$ with $a+b\le n$. These are sufficient
for an operator proof. On $r\ne0$ the operator difference in that
parity has differential order at most $n$, and these inputs span
all order-$n$ jets there since $(u,r^2)$ are local coordinates
and $r^\delta$ is a unit. Equality extends to polynomials everywhere.

For example at $n=7$, put $-K^2J^2=K^2j(j+2/K)$ on a multiplet.
The eigenvalue is
$$
\begin{aligned}
 1260\beta^5
 -\frac{28\epsilon_1^5(\tau K-1)}{5K}
 \big(&15K^4j^2(j+2/K)^2\\
 &+(-75K^2+18\tau K+12)K^2j(j+2/K)\\
 &+285K^4-39\tau K^3-32K^2+10\tau K+1\big).
\end{aligned}
$$
The test includes $n=9$. The [all-order Weyl calculation](singlet-symbol.md)
gives the leading coefficient in ordinary powers of $J$ and the signs
of every interaction term in Weyl ordering. In particular after
subtracting the two free values the degree in $J$ is exactly $n-3$
for odd $n\ge3$. In (1) the power of $\epsilon_1$ is $n-2$.
The [doublet](line-response.md) has a different loop count.

~~~sh
python3 -IB pair_spectrum.py | cmp - pair_spectrum.log
~~~
