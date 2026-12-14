# Finite Horn evaluations at every Wilson order

Consider **one specified ordered graph** with arbitrarily
many trivalent bulk vertices, on either two straight transverse
Wilson lines or one straight Wilson line with the two Ward
tests. Keep all geometric hypotheses, signs, normalization
and heat prescription of the [chamber](README.md) and
[link](links.md) calculations. The following evaluation
includes independently variable holomorphic derivatives
at every Wilson slot, and all transverse angles.

* Each of the two [joint generating functions](joint.md#endpoint-variables)
  is a finite sum of absolutely convergent Horn functions
  (generalized Lauricella series with integer parameters).
  All parameters, arguments and prefactors follow by
  finite rational operations on the input. The same finite
  list gives **every** Taylor coefficient in the slot
  variables. There is no continuation prescription at the
  physical point.
* Equivalently one ordinary linear differential equation
  with polynomial coefficients suffices for the joint answer
  on each graph. The initial values needed for this equation
  are explicit rational functions. In particular no original
  integrals at a reference angle, or unknown lower derivatives
  on the same graph, are needed. Section 4 gives an order
  bound independent of the assigned derivative counts.
* The [connected order-five example](fifth.md) also gives
  a short evaluation of a whole family within this result.
  Section 5 below applies the general series to that
  example, before evaluating its hyperlogarithms.

This is an evaluation in specified special functions.
The number of variables and the orders of the scalar
equations can be large. The result does not assert
reduction of all diagrams to multiple zeta values.

## 1. Polynomial chambers

For two lines write $c=\cos\theta$ with $|c|<1$. For
one line write $z$ for the variable recording the first
test power. Use slot variables $w_i$ and the normalization
of [the endpoint formulas](joint.md#endpoint-variables).
Thus we evaluate $\mathcal C(w,c)$ for $|w_i|<1$ on
two lines and $\mathcal B(w,z)$ for $|w_i|(1+|z|)<1$
on one. The angle variable may also be complex on
this disk. The coefficient of $w^j$ in $\mathcal C$
is multiplied by
$$
 (-1)^{J_A}(h+J-1)!\,Z^{-h-J}
                    (\sin\theta/(2\pi))^E
$$
to restore the original scalar. On a link multiply
the coefficient of $w^j z^p$ by $p!q!$ for
$p+q=h+J$. Here $h=E-v$, $E$ counts edges, $v$ bulk
vertices, $J$ is total derivative order, $J_A$ its
part on line A, and $Z$ is the spectral separation.
Remove the stated elementary constants from the
joint functions during the rational calculations,
including the fixed $(2\pi)^{-E}$ for a Ward link.
Apply the original exterior zero tests first.

Use conductances $t_e$ and ordered positive horizontal
gaps. By the [two-scale integration](README.md#2-two-independent-scales)
and [one-line derivation](links.md#joint-decay-estimate),
each term at zero derivative orders has a polynomial
numerator and denominator
$$
       U T^h H(c)^E\quad\text{or}\quad U^{1+h} H(0)^E ,
   \qquad H(c)=\sum_e t_e(X_e^2+Y_e^2+2c X_eY_e).
                                                               \tag{1}
$$
$X_e,Y_e$ are horizontal differences, $U,T$ the
appropriate forest and tree polynomials in conductances.
On one line use the original gap section for each
largest gap, with $U$ the grounded tree polynomial.
Keep the polynomial in the two test source weights
$1,z$ instead of extracting its coefficients. The
[endpoint rule](joint.md#endpoint-variables) inserts
$$
                         \prod_i\frac{1}{1-w_i x_i} .
$$
For two lines $x_i=T_i/T$ where $T_i$ is the sum of
the trees on which the terminal path uses slot $i$.
On a link $x_i=(U_{iY}+z U_{iX})/U$, with each
$U_{iY},U_{iX}$ a sub-sum of the grounded trees.
Indeed the unique path from the grounded point to
the specified test uses one first spoke. Consequently
all these resolvent denominators, after clearing,
are of the form $A+B$ where $A$ has nonnegative
coefficients and
$$
                        |[m]B|\le\eta [m]A,\qquad \eta<1        \tag{2}
$$
on each monomial $m$. Use $\eta=|w_i|$ or
$\eta=|w_i|(1+|z|)$, respectively.

For two lines, establish (2) also for the angular
denominator with $\eta=|c|$. Before fixing the horizontal
maximum, divide the positive gap orthant by the signs
of $X_e+Y_e$ and $X_e-Y_e$ on **every** edge.
Triangulate the resulting rational cones. For instance
intersect with the simplex of sum one, triangulate
by adjoining face barycenters in increasing dimension,
then clear denominators on the rays. Discard pieces of
lower dimension. If $F$ has the resulting integral
generators as columns, substitute gaps $F g$ with $g$
positive. Include $|\det F|$ from ordinary measures
and take the maximum of the **new** coordinates as
the horizontal scale. This is permitted by the original
homogeneity of that scale integral. All entries of $F$
are nonnegative. On a piece, each $X_e\pm Y_e$ has
coefficients of one sign in the new gaps. Thus
$$
  H(c)=\tfrac12\sum_e t_e\left(
        (1+c)(X_e+Y_e)^2+(1-c)(X_e-Y_e)^2\right)
$$
has (2) with $A=H(0)$. For one line the original
ordered gaps already give nonnegative coefficients
in $H(0)$ and there is no angular perturbation.

Having fixed a maximum in each group, write the remaining
coordinates on the unit cube as $x$. The measures are
ordinary in these coordinates. Each numerator monomial
before adding resolvents still integrates absolutely
against the denominators at zero angle parameter.
Indeed the original bounds hold for **each** monomial
with absolute forest and gap coefficients. On two lines
the cone substitution expands positive gap powers with
nonnegative coefficients and preserves the integral on
that cone before choosing the scale. Hence the refined
statement holds termwise too.

## 2. Replacing every boundary zero by a monomial

Write $d$ for the dimension of the cube. In the
nonnegative variables $-\log x_i$, subdivide by which
monomial of each of $U,T,H(0)$ attains minimum linear
depth. Omit $T$ for a link. Triangulate these rational
cones in the same manner. For the integral ray matrix
$V$ of one full-dimensional piece set
$$
            x_i=\prod_{\nu=1}^d y_\nu^{V_{i\nu}},
                         \qquad 0<y_\nu<1 .
$$
The absolute Jacobian in logarithmic measures is
$|\det V|$. For each polynomial the minimizing monomial
on this cone divides every term after the substitution.
Indeed the exponent differences pair nonnegatively with
every column of $V$. Remove this monomial. The resulting
polynomial has a positive constant term and nonnegative
coefficients. Condition (2) persists on collecting terms,
so the same monomial divides the perturbed polynomial.
For each resolvent it cancels exactly between numerator
and denominator.

For the undeformed density include $\prod x_i$ to
convert to logarithmic measures before performing
this substitution. The exponents left in its numerator
are **strictly positive integers**. A zero or negative
one would give a divergent integral of that monomial
at the corresponding face, since the remaining
denominators are bounded above. This contradicts
the absolute statement of Section 1. Expanding the
new resolvent numerators cannot decrease the exponents.
After restoring ordinary measure every term is now a
known scalar times
$$
     \int_{[0,1]^d}
       \prod_\nu y_\nu^{a_\nu-1}\,
       \prod_{j=1}^l Q_j(y)^{-r_j}\,dy .                       \tag{3}
$$
Here $a_\nu,r_j$ are positive integers,
$Q_j=A_j+B_j$ satisfies (2), and $A_j(0)>0$.
The undeformed $A_j$ have rational coefficients
and all $B_j$ are polynomial in the parameters.
The number $l$ here counts denominator factors.
Each transformation and monomial expansion was finite.

## 3. One Horn value per term

For a polynomial $Q_j$ use the individual degrees
$m_{j\nu}$ of $A_j$ and the normalization
$M_j=A_j(\mathbf1)$. For a multi-index $0\le b\le m_j$
put
$$
 \begin{aligned}
  q_{jb}&=\sum_{e\le b}[y^e]Q_j
                 \prod_\nu\binom{b_\nu}{e_\nu}
                            \Big/\binom{m_{j\nu}}{e_\nu},\\
  L_{jb}&=1-q_{jb}/M_j,\qquad
  X_{jb}=L_{jb}\prod_\nu\binom{m_{j\nu}}{b_\nu}.
 \end{aligned}
$$
The product in $q_{jb}$ is over the binomial **ratios**.
The Bernstein expansion is
$$
      1-Q_j/M_j
            =\sum_b X_{jb}\, y^b(1-y)^{m_j-b} .
$$
This follows by expanding a monomial against the
binomial theorem in each variable. At $B_j=0$ the
coefficient $q_{jb}$ lies between $A_j(0)$ and $M_j$.
With the perturbation it moves by at most $\eta_j$
times this undeformed coefficient. In particular
$$
       |L_{jb}|\le \rho_j
             =1-(1-\eta_j)A_j(0)/M_j <1 .                     \tag{4}
$$
Use $\rho=\max_j\rho_j$, $R=\sum_j r_j$.

Define the following generalized Lauricella function
in the variables $X_{jb}$. For nonnegative summation
indices $n_{jb}$ set
$$
 N_j=\sum_b n_{jb},\quad
 u_\nu=\sum_{jb} b_\nu n_{jb},\quad
 v_\nu=\sum_{jb}(m_{j\nu}-b_\nu)n_{jb}.
$$
With $(k)_s=k(k+1)\cdots(k+s-1)$ and $(k)_0=1$, take
$$
 \Phi(X)=
     \sum_{n\ge0}
       \prod_j(r_j)_{N_j}
       \prod_\nu
          \frac{(a_\nu)_{u_\nu}(1)_{v_\nu}}
               {(a_\nu+1)_{u_\nu+v_\nu}}
       \prod_{jb}\frac{X_{jb}^{n_{jb}}}{n_{jb}!}.              \tag{5}
$$
This is the generalized Lauricella series of
Srivastava and Daoust in the convention allowing zero
entries of the weight vectors. In particular the ratios
between adjacent coefficients in any variable are
rational in the indices, the Horn property. Formula
(3) has the finite evaluation
$$
           \boxed{\displaystyle
            \left(\prod_\nu a_\nu^{-1}\right)
            \left(\prod_j M_j^{-r_j}\right)\Phi(X).}           \tag{6}
$$
For the proof expand each negative power by the
multinomial theorem and use
$\mathrm B(a_\nu+u_\nu,1+v_\nu)$ for the resulting
one-coordinate integral. The sum of absolute terms
in the Bernstein expansion is at most $\rho_j$ by
partition of unity. Thus all terms of total degree
$N$ in (5), in absolute value before summing, have
sum at most
$$
                         \binom{R+N-1}{N}\rho^N .               \tag{7}
$$
This proves absolute convergence, including termwise
integration and holomorphy on compact parameter
subsets. An explicit error after degree $K$ follows
by subtracting the first $K+1$ terms of the majorant
from $(1-\rho)^{-R}$. For a specified finite derivative
word one can also apply the formula to the original
monomial with its shifted powers in (1), omitting the
resolvents.


## 4. One scalar equation with rational initial values

This supplies another finite representation, with no
multivariate special-function evaluator required.
Multiply all arguments in (5) by a single variable
$s$. At $s=1$ recover (6). The series has radius at
least $1/\rho>1$ (infinite if $\rho=0$). Every coefficient
of $s^n$ is a finite rational polynomial in the parameters
apart from the common elementary normalization. This
includes any prescribed, finite collection of initial
coefficients. We give a terminating algorithm to find
how many suffice.

Combine the monomials in (3) with the same denominators
into a polynomial $P(y)$. With the $M_j$ powers taken
outside, the denominator is
$$
           Q(s,y)=\prod_j(1-s(1-Q_j(y)/M_j))^{r_j}.
$$
Choose an integer $D\ge2$ strictly larger than its
total degree **in $y$**. For the next calculation work
over rational functions of $s$, all parameters, and
a new indeterminate $\epsilon$. Use
$$
             Q_* = Q +\epsilon s \sum_{\nu=1}^d y_\nu^D .
$$
The perturbation is removed at the end. On every coordinate
face, including the whole cube, its leading part in the
free variables is unchanged except for deleting the fixed
variables. Let $f$ be the number of free variables.

### Reduction on the cube and its faces

For each free coordinate the leading monomial of
$\partial_i Q_*/s$ in degree order is
$\epsilon D y_i^{D-1}$. Reduce by these derivatives
until all exponents are at most $D-2$. The monomials
are pairwise coprime at the leading position. In detail,
when two leading powers divide a term, replacing both
powers in either order gives the same product of their
lower-degree replacements. Reducing the intermediate
differences by induction on total degree proves that
the final remainder is unique. Thus the quotient by
the derivatives has basis the monomials in this box.
The reduction is regular at $s=0$ because $Q(0,y)=1$.
Multiplication by $Q_*$ on the quotient is invertible
over the rational function field, since its matrix
specializes to the identity at $s=0$.

For any polynomial $F$ solve by this finite matrix,
then divide by the derivatives to obtain
$$
            F=A Q_*+\sum_i B_i\partial_i Q_* ,
 \qquad
 \deg A\le f(D-2),\qquad
 \deg B_i\le\max\{\deg F-D+1,\ f(D-2)+1\}.                    \tag{8}
$$
Indeed the first solution uses the basis just given.
Dividing $F-AQ_*$ removes a leading power of degree
$D-1$ at every step. In dimension zero just divide
by the nonzero scalar $Q_*$. For $r\ge2$ integrate
$F/Q_*^r$ by parts using (8). The new interior
numerator at power $r-1$ is
$A+\sum_i\partial_i B_i/(r-1)$. The boundary terms
are the lower minus upper face restrictions of
$B_i/(r-1)$ at that same power. All integrations are
valid near generic $s=0$ with small $\epsilon$, where
the denominators are uniformly nonzero. Rational
function identities follow by clearing denominators.

The $m$th derivative in $s$ of $P/Q_*$ has denominator
$Q_*^{m+1}$ and numerator degree at most $\deg P+mD$.
Each reduction lowers degree by $D$ in the interior
until reaching the floor $f(D-2)$. Each move to a face
can cost one extra degree, and there are at most $d$
such moves along any reduction. More explicitly, at
remaining pole $r$ the degree is bounded by
$\max(\deg P,d(D-2))+(r-1)D+d-f$, by induction using
(8). At pole one take
$$
 B=\max(\deg P,d(D-2))+d,\qquad
 N=\sum_{f=0}^d\binom df\,2^{d-f}\binom{B+f}f .               \tag{9}
$$
Each derivative is represented by a vector of length
$N$ in the same monomial integrals of pole one over all
faces. We only need spanning here.

### Removing the perturbation and initializing

Use the direct sum of these vectors across charts,
adding the bounds (9). Among the function and its
first $\sum N$ derivatives find a nontrivial row
dependence by rational elimination. Clear denominators
and remove any common power of $\epsilon$. Specialize
to $\epsilon=0$. The dependence still gives a **nonzero
operator**, and holds on the original analytic integrals
because all derivatives under consideration are continuous
in $\epsilon$ in a neighbourhood of $s=0$. Thus the
order is bounded by $\sum N$, independently of the
endpoint jet orders when using the generating functions.
There is no need to specialize the individual reduction
vectors at this singular value.

Write the operator as $\sum p_{ij}s^j\partial_s^i$
with polynomial coefficients in the parameters.
Set $\delta=\min_{p_{ij}\ne0}(j-i)$. At power
$s^{n+\delta}$ the coefficient multiplying the unknown
$n$th Taylor coefficient is
$$
          \sum_{j-i=\delta}p_{ij}\, n(n-1)\cdots(n-i+1).
$$
It is nonzero as a polynomial in $n$ by the distinct
degrees. All other contributions involve earlier
coefficients. Take as initial data the coefficients
through the largest nonnegative integer root and
any earlier orders needed to have $n+\delta\ge0$.
The finite root test can be made over the integers
by taking any nonzero parameter coefficient of this
polynomial and testing its nonnegative integer roots.
Formula (5) or polynomial integration at $s=0$ gives
every initial value by rational arithmetic. This
initializes the recurrence for the **joint** series.
The coefficients extend polynomially over exceptional
parameter values, by (5). One may instead specialize
the input first and repeat the finite construction
over the resulting effective field.

Consequently a single finite scalar equation with
rational initial data evaluates the original period
by its convergent solution at 1. Apparent singularities
in the scalar equation away from zero do not affect
this prescription. The cost of this bound can exceed
the cost of the Horn expression substantially.


## 5. Finite checks

[Replay](horn.py) · [Output](horn.json)

For a single direct exchange the sign-cone operation
sorts the two absolute horizontal coordinates. Use
the difference and the smaller magnitude as new
coordinates. The two choices of maximum give
$A+B y+C y^2$ with $(A,B,C)=(1,2(1+\eta),2(1+\eta))$
or its reversal. Here $\eta=\pm c$ according to the
two horizontal signs. In both cases $M=5$ using the
unperturbed polynomial. For $c=1/2,3/5$, both signs
and both maximum choices, the replay checks the first
twelve coefficients of (5) against ordinary monomial
integration. It also checks a smaller scalar equation
directly. For $P=1-s+s(A+B y+C y^2)/5$ take
$\Delta$ to be four times the product of its constant
and quadratic coefficients minus the square of its
linear coefficient. Solve the coefficient identity
$$
     \partial_s P^{-1}=
       -\frac{\partial_s\Delta}{2\Delta}\,P^{-1}
               +\partial_y((U+Vy)P^{-1}).
$$
The integrated boundary is rational. All eight sets
of coefficients satisfy this equation with the identity
verified before integration.

For the [order-five two-square interaction](fifth.md#1-resistance-density)
at zero jet orders use its seven grouped resistances
$a,b,c,d,e,x,y$ and simplex sum one. Denote the seven
variables collectively by $t$. The numerator is
$D\prod t_i$, the denominator factors are $T,U_A,U_B$
of powers $r=(1,2,2)$, and the normalizations $M$
are $21,13,13$. All $7!$ orders of these resistances
give cones as in Section 2. Indeed in each ordering
a single monomial of each polynomial realizes all
prefix minima, by the greedy basis property or by
the replay. Thus (6) gives a finite sum at $s=1$
with $\rho=20/21$.

For details of the simultaneous chart sum, let $F_i$
denote these three polynomials. For a triple $k$ form
the moment $\mu_k$ of the monomials $t^\alpha$ of
$D\prod F_i^{k_i}$ with their coefficients. For each
nonempty proper subset $S$ of the seven variables put
$$
  e(S)=\sum_{j\in S}(\alpha_j+2)-
          \sum_i (r_i+k_i)\min_{m\in\operatorname{supp} F_i}
                                            \sum_{j\in S}m_j .
$$
The least resistance first, the logarithmic exponents
are exactly these numbers on successive prefixes.
The exponent of the full set is zero by projective
invariance. Starting with $Z(\emptyset)=1$, use
$Z(S)=\sum_{i\in S}Z(S\setminus\{i\})/e(S)$,
replacing $e$ by one at the full set. This sums
the integrated chart monomials by last entry of
a prefix. Multiply the answer by the monomial
coefficient and $\prod M_i^{-r_i-k_i}$, then sum
to give $\mu_k$.

Expanding the same deformation as
$(1-s+sF_i/M_i)^{-r_i}$ **after** removing the
minimizing monomial gives the coefficient
$$
 \sum_{|k|\le n}(-1)^{|k|}\binom{n+4}{n-|k|}
                \prod_i\binom{k_i+r_i-1}{k_i}\,\mu_k .
$$
Across the 5,040 orders the first three coefficients
use 2,306 polynomial monomials before assigning
orders. All prefix exponents are positive. The totals
are
$$
     \frac{191929}{2331948528},\qquad
     \frac{559368287}{2350604116224},\qquad
     \frac{44729753027840807}{104278675105987200000}.
$$
These are checks on the convergent deformation.
The full value at one is independently evaluated
in [equation (3) of the fifth-order proof](fifth.md).

~~~sh
python3 -B horn.py | cmp - horn.json
~~~
