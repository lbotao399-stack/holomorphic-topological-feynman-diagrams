# Closed formulas and exact curl tests for the cubic primitive

Use the [three-vector initial condition](cubic_primitive.md)
and [ordered triangle tensors](sphere_triangle.md). There is a
short closed formula for the entire geometric cubic. The two
loops can even be treated separately, each with its own share
of the [quadratic correction](closed_pair.md). The check here
only uses the local tensors and polynomial algebra.

## Formula

First take the chart $Z_0=1$, so $p_0=0$ and
$p=\partial\log(1+|z|^2)$. On three weighted vector insertions
$U_1,U_2,U_3$ use $k_2,k_3$ for ordinary holomorphic coefficient
derivatives on slots two and three. All derivative symbols act
only on their designated slot, including its scalar factors.
Form the entries of
$$
 \begin{pmatrix}x&y&z\\ d&e&f\\ g&h&i\end{pmatrix}
 =
 \begin{pmatrix}p\\k_2\\k_3\end{pmatrix}
 \begin{pmatrix}U_1&U_2&U_3\end{pmatrix}.
$$
The letters $z,i$ in these entries denote scalar contractions.
Multiply the entries as ordinary symbols, restoring the three
odd exterior factors in slot order. Denote by $D$ the
holomorphic three-form $p\wedge k_2\wedge k_3$. Define
$$
 \begin{aligned}
 X&=D\big[x\big(4(yi+ze)-3ei\big)
           +(d+g)\big(-16yz+6(yi+ze)-3ei\big)\big],\\
 Y&=D\big[(x+d+g)(ei-2fh)
          -2d(yi-2zh+hi)-2g(ze-2yf+ef)\big].
 \end{aligned}                                                       \tag{1}
$$
These are written with the three-form first. With $\mathrm i$
the imaginary unit, the **polarization** of the normalized
geometric cubic is
$$
                 \boxed{\displaystyle
   \frac{\mathrm i\lambda^3}{192\pi^3}\int(X+2Y).}                     \tag{2}
$$
On equal total inputs divide by $3!$. In other projective
charts replace every $p$ in (1) by $p-p_0$ and use the pure
covariant derivatives on slots two and three for the connection
with Christoffel symbols
$-\delta^a_j(p_0)_l-\delta^a_l(p_0)_j$.
Indeed this is the flat connection of the chosen first chart.
The resulting expression is regular by the weight-six estimate
of the [local primitive](cubic_primitive.md#the-primitive).
No flat holomorphic cubic correction for the next equation
is included in (2).

## Which linear combinations close

For the calculation divide the polarized source by the
prefactor in (2). Write each summand with the coefficient
$\sum_r A_r\psi_r\wedge d^3z$ to the left as in
[(4) of the primitive construction](cubic_primitive.md#a-polynomial-differential-on-the-coefficients).
Here $\psi_r=\bar\partial p_r$. Transfer all holomorphic
derivatives off slot one. The following three lists refer
to the resulting coefficient triples.

* Let $F_0,F_1$ be the transfers of the respective $T_0,T_1$
  of the [triangle formula](sphere_triangle.md), paired with
  the derivative wedge by $\epsilon_{ijr}k_{2i}k_{3j}$
  in front of $\psi_r$. These derivatives are covariant for
  the **metric** connection, including those in $T_0,T_1$.
* Let $B$ be the transfer of the cubic variation of the full
  quadratic correction. In the first chart, before transferring,
  its coefficient at $\psi_r$ is
  $$
  -\epsilon_{ljr} p_j\operatorname{Alt}_{123}
     \left[U_1^a\,3H^\circ_{al}(U_2\cdot\partial U_3)
                -(U_1\cdot\partial U_2)^a\,3H^\circ_{al}(U_3)\right].  \tag{3}
  $$
  The alternating sum uses all six permutations without division,
  with odd exterior factors ordered as before. The operator
  $H^\circ$ is the one in (6) of the quadratic calculation.

Here are the constants. At a unitary centre,
$\psi_r\wedge d^3z$ against an odd auxiliary parameter on
the left of two antiholomorphic differentials of indices
$i,j$ gives $8\mathrm i\epsilon_{ijr}$ times that parameter
times $d\mu$. The same sign holds with other distributions
of the fixed combined degree. The general frame follows by
the metric cofactor identity. Multiplication by the marked
factor $\lambda^3/2$ and $1/(2\pi^3)$ then gives the conversion
factor $-6$ in units of (2). For (3),
$\Theta_0=-\mathrm i p\wedge\omega/2$ in this chart. Its
insertion in the quadratic action, with fixed forms first,
gives coefficient $-\mathrm i\lambda^2\epsilon_{ljr}p_j/(64\pi^3)$
multiplying $U^a H^\circ_{al}(U)$. Varying by
$-\lambda U\cdot\partial U$ yields (3).

Write $\partial_p$ for the triple of ordinary coefficient
derivatives in the independent entries of $p$. Suppress
$d^3z$ in (1) for the next identities. Then
$$
 \begin{aligned}
 \partial_p X &= 3F_0+B,&
 \partial_p Y &= 2F_1-F_0,\\
 \operatorname{curl}_p F_0
 &=2\operatorname{curl}_p F_1
   =-\tfrac13\operatorname{curl}_p B\ne0 .                              \tag{4}
 \end{aligned}
$$
Thus $aF_0+bF_1+cB$ is closed precisely when $a+b/2=3c$.
Since (1) vanishes at $p=0$, the normalized primitive is
$cX+(b/2)Y$ by the fundamental theorem of calculus along
the defining segment. Slot independence after integration
also follows from uniqueness. After transferring derivatives
in any other ordering back to the first slot the same source
is obtained, and the normalization persists since derivatives
preserve the ideal generated by $p$ here.

For clarity let $m,n$ count copies of the open trace without
colour and of the sphere trace respectively. Equations (1)
of the triangle and pair calculations give
$$
 a=\frac{m}{12}-\frac{4n}{3},\qquad
 b=\frac{2(m+2n)}{15},\qquad
 c=\frac{m-8n}{20}.
$$
This satisfies (4) identically. In particular the physical
combination $(m,n)=(28,1)$ has $(a,b,c)=(1,4,1)$, proving
(2). This separation is a local identity of the three-slot
sector only.

## Exact verification of (4)

The [finite computation](cubic_checks.py) takes each vector
direction independently from the three coordinate basis
vectors. Three independent covectors $k_1,k_2,k_3$ stand
for ordinary holomorphic coefficient derivatives, so testing
the polynomial identity tests every jet. For a direction
$a$ and covector $k$ the first two covariant derivatives used
in $F_0,F_1$ are
$$
 \begin{aligned}
 (\nabla_j U)^i &= \delta_a^i(k_j-p_j)-\delta_j^i p_a,\\
 (\nabla_t\nabla_j U)^i
 &=\delta_a^i k_t k_j
       -p_a\left[\delta_j^i(k_t-p_t)+\delta_t^i(k_j-p_j)\right].
 \end{aligned}
$$
These follow by the connection rule on the vector and its
derivative index. For the derivative of the product in (3)
use the sum of its two momenta.

For a coefficient triple $A$ of homogeneous $p$-degree $s$
the transfer removes one $k_{1j}$ by replacing
$k_{1j}\sum_r A_r\psi_r$ with
$$
 \big[-k_{2j}-k_{3j}+(s+1)p_j\big]\sum_r A_r\psi_r
                      +\left(\sum_r p_r A_r\right)\psi_j .
$$
This follows directly from the two coefficient derivatives
$\partial_j p_r=-p_jp_r$ and
$\partial_j\psi_r=-p_j\psi_r-p_r\psi_j$.
Iterate until no $k_1$ remains. Finally differentiate (1)
in each $p$ coordinate and compare the integer polynomials.
The [receipt](cubic_checks.json) counts nonzero terms, with
direction triples kept separate. The three transferred lists
have $2598,2790,2520$ terms. The curl of $F_0$ has $1698$
terms and is nonzero for every direction triple. The full
primitive has $1836$ terms in the expanded basis.

~~~sh
python3 -B cubic_checks.py | cmp - cubic_checks.json
~~~
