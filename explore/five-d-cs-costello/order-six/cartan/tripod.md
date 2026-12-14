# Integrating three incident core lengths

Each of the [33 six-loop core integrals](core.md) has an
**eleven-dimensional** formula. It integrates the lengths at any
one vertex of the cubic core. A single finite rule works for the
598 placements and all three rank powers. Its 1,742 scalar moments
need just one square root and three arctangents with rational
coefficients. These four functions are necessary for the full
moment family over rational functions of the terminal resistances.
The result places no lower bound on the integrated physical sums.

## Formula on the fourteen cores

Fix a vertex. Use a projective section fixing one of the twelve
other lengths at one, integrating the remaining eleven with ordinary
positive measure. Keep the finite part, common $1/(6\pi^3)$ and the
five-loop terms as in [the triangle formula](star.md#reading-the-result).
Write $x_i$, $1\le i\le3$, for the three lengths at the chosen
vertex. Remove it with those three edges. On the remaining network
let $U_0$ be the cycle metric determinant. Denote the three neighbouring
terminals by $1,2,3$ in incident edge order. Ground terminal 3 and let
$B$ be the two-by-two block at $1,2$ of the inverse grounded Laplacian
with conductances reciprocal to the remaining lengths. Put
$$
 (a_1,a_2,a_3)=(B_{11}-B_{12},B_{22}-B_{12},B_{12}),\qquad
 \xi_i=x_i+a_i,\qquad
 U=U_0(\xi_1\xi_2+\xi_2\xi_3+\xi_3\xi_1).
$$

In the box of [the core formula](core.md#the-scalar-densities)
denote the entire scalar coefficient by $f(x)$, including the three
subdivision factors, weights and graph divisors. Form
$$
 P(\xi)=U^{13}\big(\sqrt U\,f(x)\big).
$$
The quantity in parentheses uses the rational density with its common
square root removed. For $k=(k_1,k_2,k_3)$ write $|k|=\sum k_i$ and
$\xi^k=\prod \xi_i^{k_i}$. Use only
$$
 \mathcal I=\{k\in\mathbb Z_{\ge0}^3:\ k_i\le12,\ |k|\le23\}.
$$
In the eleven remaining variables the integrand is exactly
$$
 \boxed{\displaystyle
 U_0^{-27/2}\sum_{k\in\mathcal I} P_k I_k(a),\qquad
 P(\xi)=\sum_{k\in\mathcal I}P_k\xi^k,}
 \qquad
 I_k(a)=\int_{\xi_i>a_i}
 \frac{\xi^k\,d^3\xi}{(\xi_1\xi_2+\xi_2\xi_3+\xi_3\xi_1)^{27/2}} .
$$
The finite evaluation of $I_k$ is below. Equivalently, in
[tripod.py](tripod.py) call **moments(a)** and pass the resulting
table to **quadrature(a, table)**. Its row $j$ multiplies
$P(a+1+j)$, using incident lengths $x_i=1+j_i$ component by component.
Then sum the four-entry vectors and restore $U_0^{-27/2}$. This
second form needs no explicit polynomial expansion.

## Determinant, degree and convergence

All fourteen cores stay connected upon deletion of any two vertices
by the [finite check](tripod.json). Thus the three $a_i$ are positive.
For example $B_{12}$ is the potential at 1 for unit injection at 2
and withdrawal at 3. Harmonic averaging and the paths avoiding
each terminal put it strictly between zero and $B_{22}$. Symmetry
gives the other strict inequality.

For through currents $(r,s,-r-s)$ the minimum residual energy is
$(r,s)B(r,s)^{\mathsf T}=a_1r^2+a_2s^2+a_3(r+s)^2$.
Start with a lattice basis of residual cycles and complete it by
integral paths for $(r,s)=(1,0),(0,1)$ through the deleted vertex.
This is a full lattice basis since any circulation has integral
through coordinates when integral. Completing the square on the
residual cycles gives the determinant $U_0$ times the determinant
of the two-variable energy with $a_i$ replaced by $\xi_i$.
Thus $U$ above is precisely the full cycle determinant.

To see polynomiality, multiply each of the two six-row holomorphic
blocks by the negative metric. These determinants give the denominator
$U^2$. Among the twelve columns selected for them are the velocity,
three fraction columns, and eight ordinary length columns.
The velocity and the fraction columns are polynomial in the lengths.
Each ordinary column uses a current with denominator $U$ by the
[core solve](../../../../notes/reviews/2026-12-13-cartan-core.md#reconstruction-in-fifteen-lengths).
The Pfaffian contributes three inverse metrics and $1/\sqrt U$.
This gives $U^{2+8+3+1/2}=U^{27/2}$ as a common denominator.
The choice of fixed length away from the three integrated edges
makes the projective factor independent of $x$.

Absolute convergence holds before the suppression and fraction
integrations. Indeed the soft derivative of each four-point density
is a finite linear combination of that density at fixed momenta,
by polynomial interpolation. Each is absolutely integrable by
the [Gaussian count](../logarithmic/count.md). The change of
variables, exact fraction integration and finite sums preserve
absolute integrability. Thus for almost every setting of the other
lengths the three-length integral is absolutely convergent.

If the degree in one $\xi_i$ were at least 13, on an open set of
the other two lengths the absolute integrand would decay no faster
than $\xi_i^{-1/2}$ at infinity. If the highest total degree were
at least 24, restrict to an open angular patch where the top part
is bounded away from zero. The radial integral would dominate a
positive constant times $\int^\infty dr/r$. Both are impossible.
The coefficient identities extend to every positive residual
setting by continuity. Translation from $x$ to $\xi$ respects both
degree bounds.

## Four functions for all moments

Write
$$
 A_i=1/a_i,\quad S=A_1+A_2+A_3,\quad
 L=\sqrt{A_1 A_2 A_3/S},\qquad \alpha_i=\arctan(a_i L).
$$
The four entries returned are coefficients of
$(L,\alpha_1,\alpha_2,\alpha_3)$.
For each $k$ let $m_i=12-k_i$. Set $q_i=1/\sqrt{\xi_i}$. Then
$$
 I_k=8\int_{0<q_i<\sqrt{A_i}}
         q_1^{2m_1}q_2^{2m_2}q_3^{2m_3}
         (q_1^2+q_2^2+q_3^2)^{-27/2}\,d^3q.
$$
The degree plus three is $48-2|k|>0$, so the origin is integrable
and the flux of the radial vector times the integrand there vanishes.
For cyclic $(i,j,l)$ define the face and edge integrals
$$
\begin{aligned}
 F_i(m,n;p)&=\sqrt{A_i}\int_0^{\sqrt{A_j}}\int_0^{\sqrt{A_l}}
     \frac{s^{2m}t^{2n}\,dt\,ds}{(A_i+s^2+t^2)^{p+1/2}},\\
 E_l(n;p)&=\sqrt{A_i A_j}\int_0^{\sqrt{A_l}}
     \frac{t^{2n}\,dt}{(A_i+A_j+t^2)^{p+1/2}} .
\end{aligned}
$$
Euler's identity integrated on the box gives
$$
 I_k=\frac4{24-|k|}\sum_i A_i^{m_i}F_i(m_j,m_l;13).
$$

The following recurrences are valid for integer $p$. Reduce
positive exponents by integrating derivatives of
$s^{2m-1}(A_i+s^2+t^2)^{1/2-p}$ and its one-dimensional counterpart.
$$
\begin{aligned}
 (2p-1)F_i(m,n;p)
  &=(2m-1)F_i(m-1,n;p-1)-A_j^{m-1} E_l(n;p-1),\\
 (2p-1)E_l(n;p)
  &=(2n-1)E_l(n-1;p-1)-A_l^{n-1}S^{1-p}L .
\end{aligned}
$$
The first line also applies to the second exponent by exchanging
the two axes. At zero exponents use the radial vector on the
rectangle or interval, respectively, giving
$$
\begin{aligned}
 E_j(0;p)+E_l(0;p)
    &=(1-2p)F_i(0,0;p)+(2p+1)A_i F_i(0,0;p+1),\\
 S^{-p}L&=-2p E_l(0;p)+(2p+1)(S-A_l)E_l(0;p+1).
\end{aligned}
$$
Solve towards $F_i(0,0;1)=\alpha_i$ and
$E_l(0;0)=\sqrt{A_iA_j}\operatorname{arsinh}\sqrt{A_l/(S-A_l)}$.
For the face base case the mixed derivative of
$\arctan(st/\sqrt{A_i(A_i+s^2+t^2)})$ is
$\sqrt{A_i}(A_i+s^2+t^2)^{-3/2}$ and the function vanishes on both axes.

**Cancellation.** The last three inverse hyperbolic sines cancel
in each $I_k$. Fix the other two bounds and set $u=1/\sqrt{A_l}$.
At $u=0$ the integral is analytic. Indeed extending $q_l$ to infinity
gives a finite value, and the discarded tail after $v=1/q_l$ is an
integral from zero to $u$ of
$v^{25-2m_l}(1+v^2(q_i^2+q_j^2))^{-27/2}$ times a bounded polynomial
in $q_i,q_j$. The exponent is at least one and the Taylor series is
uniformly convergent for sufficiently small $u$. All terms of the
recurrence output are meromorphic near zero except the $l$-th
inverse hyperbolic sine, which contains $-\log u$. Its rational
coefficient must vanish identically. Repeat for each axis.

For an additional direct check the coefficient of $\alpha_i$ is
$$
 \frac{4(2m_j-1)!!(2m_l-1)!!(23-2m_j-2m_l)!!}
 {(24-|k|)\,25!!}\ a_i^{|k|-24}.
$$
Here $(-1)!!=1$ with the odd double factorial continued backwards by
$r!!=r(r-2)!!$. The formula follows from the first recurrence and
the coefficient $A_i^{1-p}/(2p-1)$ in $F_i(0,0;p)$.

## Sharpness for the moment family

Write $e_i$ for the three unit exponent vectors. In the angle
columns the rows for $I_{e_i}$ are
$\frac4{575}(2\delta_{ij}-1)A_j^{23}$, an invertible matrix at every
positive triple. The row for $I_0$ is $A_j^{24}/150$. Hence
$$
 150 I_0+\frac{575}{8}\sum_i(S-A_i)I_{e_i}
$$
has no angle term, and is strictly positive by its integral.
The four coefficient rows therefore have rank four at every
positive triple. This statement about coefficient rows requires no
arithmetic independence of values at fixed terminals.

As functions of three independent positive variables the four
functions themselves are independent over the rational functions.
Indeed $L^{-2}=a_1a_2+a_2a_3+a_3a_1$. Continue a putative relation
to a generic point of $a_i=-a_j$, off the square-root branch locus.
The logarithm formula
$2\mathrm i\alpha_i=\log((1+\mathrm i a_i L)/(1-\mathrm i a_i L))$
shows opposite simple logarithmic terms in $\alpha_i,\alpha_j$,
since $L^{-2}+a_i^2=(a_i+a_j)(a_i+a_l)$. The other two functions
are regular there. Continuation around the divisor forces equality
of the two rational coefficients, also if they have poles there,
by taking the difference at nearby regular points. Thus all three
coefficients agree. But $\sum_i\alpha_i=\pi/2$ since the three
tangents are positive and the sum of their pairwise products is
one. The square root $L$ is not rational even over the real constants,
by the simple zero of its inverse square. This proves independence.

## Finite rule and tests

The index set $\mathcal I$ has 1,742 elements and is closed under
lowering exponents. Expand $P$ in the products
$\prod_i\binom{\xi_i-a_i-1}{k_i}$. Their coefficients are the mixed
forward differences at $x=(1,1,1)$ by the triangular binomial
identity. Evaluate each product by its moments and transpose the
differences onto these values. This gives precisely the weights
of the rule above.

The [replay](tripod.py) checks all 140 vertex deletions at residual
lengths $T_e=e+1$ for zero-based edges, testing the determinant
identity at all eight settings from $\{1,2\}^3$. It computes cycle
determinants by multiplying a grounded Laplacian determinant by
the product of edge lengths. Indeed determinant expansion selects
spanning trees in the grounded incidence matrix and their complements
in an integral cycle basis, with squared minors one in both cases.
For $(2,3,5)$ and for each vertex-zero deletion it tests all 1,742
moments, all three angle coefficients, the cancellation above and
the four-column minor, then checks every moment by direct tensor
evaluation of the resulting rule. The [receipt](tripod.json)
hashes rows ordered lexicographically by $k$ within each control,
starting with $(2,3,5)$ then using increasing core numbers.

~~~sh
python3 -B tripod.py | cmp - tripod.json
~~~
