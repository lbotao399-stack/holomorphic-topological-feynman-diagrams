# Exhaustion of the fourth maps out of relative degree two

Consider the [relative two-species complex](fourth.md) with
nonzero charges $u,v$, both flavour charges of the operator zero,
zero bare level and zero superpotential. Write $a$ for the number
of $B,\psi$ letters, $R$ for the number of $c,\psi$ letters, and
$J$ for spin, equal to $a$ plus total jet order. Use ordinary jets
$F_j=\partial^j F$. Work in characteristic zero.

**Theorem.** For every $a\ge3$ the classical groups in $R<2$ vanish,
and in $R=2$ the spin series is
$$
 \sum_J \dim H^2(Q_0)_{a,J}\,t^J=
 \begin{cases}
 t^{a+2}(1+t)/(1-t), & u+v\ne0,\\
 t^{a+2}/(1-t)^2, & u+v=0 .
 \end{cases}                                                  \tag{1}
$$
At $u^2\ne v^2$ the two-loop map is injective from this row for
every $a\ge5$.

For nonzero **real** charges of unequal magnitudes, the entire
relative $R=2$ row with $a\ge4$ after two loops consists of
**one line** in $a=4$ at each integer spin $J\ge6$.
In units of $N_2^2$ all its arrows are
$$
 \begin{aligned}
 d_4[\partial^{J-6}X]&=-\frac{(v^4-u^4)(v^3+u^3)}{6uv}
                            [\partial^{J-6}Y],\\
 X&=B^2U_1U_2+B^3(U_2-U_1)c_1/3,\qquad
 U_i=(\partial\phi_i)\psi_i,\qquad Y=c_1c_2c_3 .
 \end{aligned}                                                  \tag{2}
$$
No later relative differential reaches the pure three-ghost
sector. Its final series is
$$
 \frac{t^6}{(1-t)(1-t^2)(1-t^3)}-\frac{t^6}{1-t}.
$$
The independent right $c_0$ copy gives the corresponding absolute
summand. These statements leave open the higher arrows with
relative source $R\ge3$.

## Localizing the two scalar constants

We use an algebraic complex, with finite polynomials in jets
throughout. Let $V_a$ be the zero-flavour, positive-ghost complex
of degree $a$ with differential $D=Q_0$. Set $p_i=\phi_{i,0}$.
Adjoin the indicated inverses in the whole jet algebra **before**
taking the zero-flavour part. Use the three columns
$$
 V_a \longrightarrow V_a[1/p_1]\oplus V_a[1/p_2]
       \longrightarrow V_a[1/(p_1p_2)]                        \tag{3}
$$
with diagonal and difference as horizontal maps. In column $s$
count total degree $R+s$, and use vertical differential $(-1)^sD$.
The only horizontal cohomology is in column two. It is the quotient
$L_a$ spanned by Laurent monomials containing both $p_i$ to
strictly negative powers. Monomials losing either pole are zero
there. This follows by separating the four possible signs of
the two exponents. Thus the total cohomology at degree $l$ equals
$H^{l-2}(L_a,D)$.

On any column with an inverse, filter by positive ghost count.
The first differential replaces $B_j$ by
$$
 -\sum_{i=1}^2 q_i\sum_{d=0}^j\binom jd\phi_{i,d}\psi_{i,j-d},
 \qquad (q_1,q_2)=(u,v),                                    \tag{4}
$$
and kills all other letters. If $p_i$ is invertible, the right
side for varying $j$ can serve as a new set of odd variables in
place of all $\psi_{i,j}$, by triangularity with nonzero diagonal
$-q_i p_i$. Each $B_j$ and its image form a contractible pair.
The homotopy replacing each new odd variable by its $B_j$ has
anticommutator the number of such pairs' letters. This respects
flavour, $a$ and spin. In cohomology only the other species of
partner letters can carry $a$. Thus $R\ge a$ on this page.
The filtration is finite at fixed spin, since a positive ghost
costs at least one derivative. All statements persist for the
whole polynomial complex by graded sums.

The kernel of the map from the total complex to its zeroth
column therefore has cohomology only from degree $a+1$ onwards.
By the long exact sequence the resulting map
$$
 H^{l-2}(L_a,D)\longrightarrow H^l(V_a,D)                     \tag{5}
$$
is an isomorphism for $l<a$ and injective at $l=a$.
In particular for $a\ge3$ the group in degree two is exactly
the kernel of $D$ on the degree-zero double poles, and degrees
zero and one vanish.

Both $\partial$ and $\widehat Q_2$ act through this comparison.
Indeed a jet derivative is a derivation and the two-loop action
is a sum of normal-ordered operators differentiating at most
three input letters. Extend each such operator by ordinary
differentiation of fractions. The identities
$\{D,\widehat Q_2\}=0$ and $[\partial,\widehat Q_2]=0$ extend
from the absolute polynomial algebra. On any finite list of
input jet variables a composition is a finite-order operator,
with only finitely many matching terms, determined by its values
on polynomials in those variables. Its coefficients in normal
order can be recovered successively on monomials of increasing
degree, so an identity holds also on fractions. Restrict to
flavour zero and omit $c_0$ again. The constant classical gauge
action cancels there, every emitted ghost has positive order and
no ghost is contracted in the abelian theory. All maps commute
with localization inclusions. On the total complex use
$(-1)^s\widehat Q_2$ in column $s$, giving the same sign in
columns zero and two.

## The double-pole kernel

A degree-zero element of $L_a$ uses only $B$ jets and scalar
jets. Replace each $p_i^{-1-b}$ by $x_i^b/b!$ for $b\ge0$.
Multiplication by $p_i$ is then $\partial_{x_i}$. Write the
product of $a$ jets of $B$ as a symmetric polynomial in
$z_1,\ldots,z_a$ by sending $\prod_j B_{k_j}$ to the average of
the monomial $\prod_j z_j^{k_j}$ over permutations. Call the
resulting symbol $F$. In the output of (4) single out the
momentum slot for the new $\psi_i$, using the same powers for
its jets. Equation (4) is exactly the system
$$
 (\partial_{x_i}+P_i(\partial_{z_j}))F=0,\qquad
 P_i(d)=\sum_{r\ge1}\phi_{i,r}d^r/r!,\qquad
 i=1,2,\quad 1\le j\le a .                                  \tag{6}
$$
The common factor $-a q_i$ is nonzero. The factorial reproduces
the binomial in (4).

Subtract the equations for two different slots. The operator
$P_i(\partial_{z_j})-P_i(\partial_{z_k})$ factors as
$\partial_{z_j}-\partial_{z_k}$ times $\phi_{i,1}$ plus higher
derivatives in the second factor. The second factor is invertible
on each bounded polynomial degree after adjoining
$\phi_{i,1}^{-1}$, by a finite geometric sum. The symbol space
is torsion free over the positive scalar jets, so the first
factor kills $F$ already. Thus $F$ depends on these momenta
only through $Z=\sum_j z_j$.

Let $Z^d$ be the highest power with nonzero coefficient.
Equation (6) forces that coefficient to be independent of
$x_1,x_2$. In the original notation it has both simple poles.
Hence it is linear in one positive scalar jet of each species,
by flavour. Write $\phi_{1,r}\phi_{2,s}$ in this coefficient as
$r s\,t_1^{r-1}t_2^{s-1}$. The coefficient of $c_n$ in its
classical differential at the highest $Z$ degree becomes
$$
 \frac{1}{n!}(u\partial_{t_1}^n+v\partial_{t_2}^n),\qquad n\ge1 .
$$
Indeed $r\binom{r-1}{n}=(r-n)\binom rn$, and a term
$\phi_{i,0}$ removes a simple pole and hence vanishes.
The first operator forces dependence on $v t_1-u t_2$ only.
The second then acts by $uv(u+v)/2$ times the second derivative
in that variable. For $u+v\ne0$ the coefficient has degree at
most one. For $v=-u$ every polynomial in $t_1+t_2$ is allowed
by all the operators.

For each allowed homogeneous power of degree $m$, let $W_m$ be
the corresponding bilinear expression in the scalar jets.
The degree-zero double pole
$$
 A_m=B^a W_m/(p_1p_2)
$$
is $D$-closed by the preceding gauge calculation and (6).
We may take $W_0=\phi_{1,1}\phi_{2,1}$ and
$W_1=v\phi_{1,2}\phi_{2,1}-u\phi_{1,1}\phi_{2,2}$.
In a jet derivative the contribution differentiating all
$B$ positions by the product rule multiplies the symbol by
$Z$. Contributions differentiating the scalar coefficients have
unchanged $Z$ degree. Consequently $\partial^d A_m$ supplies
the chosen top coefficient at spin $J=a+2+m+d$. Subtract and
descend in $d$. Distinct choices of $m$ at fixed $J$ have
different highest powers of $Z$. This proves (1) with the indicated
basis in (5).

## Detecting every source with at least five counted letters

Assume $u^2\ne v^2$ and $a\ge5$. In the target put $b=a-2\ge3$.
By (5), $H^1(L_b,D)$ injects into $H^3(V_b,D)$, including
the endpoint $b=3$. It suffices to detect non-exactness in the
double-pole complex.

Only the three-$B$ fan can give a term with no ghost on input
$A_m$. Its value in $\widehat Q_2 A_m$ is
$$
 -\frac{a(a-1)(a-2)}{3}\,
 \frac{B^{a-3} W_m}{p_1p_2}
 \sum_i q_i^3\,\phi_{i,1}\psi_{i,1}.                          \tag{7}
$$
Indeed the cycle emits a ghost, as does a fan consuming any
scalar. In the remaining fan the ordered assignments number
$a(a-1)(a-2)$. The end letters are a partner and a scalar,
each differentiated once with bare weight $1/3$ and sign minus
in that order by the [ordered contraction](derivatives.md#the-relevant-two-loop-calculations).
The other orientation cancels the reflection divisor.

At fixed spin write a nonzero combination of the basis above
with largest derivative exponent $d$ occurring on $A_m$, and
normalize its coefficient to one. For the target term with one
partner use $b$ momentum variables, symmetric in the $b-1$ slots
of $B$ and with slot $j$ distinguished for that partner. Again
put $Z=\sum_{j=1}^b z_j$. On applying $\partial^d$ to (7) the
top momentum degree is exactly $d+1$, with polynomial
$z_j Z^d$. Any derivative on a scalar instead has lower momentum
degree. Lower source exponents do not affect this term.

If the output were $D F$ for a degree-zero double-pole symbol
in $b$ slots, compare the two choices of distinguished slot
$j,k$. The $\partial_{x_i}$ terms of (6) cancel. Dividing by
$-bq_i$ forces
$$
 (P_i(\partial_{z_j})-P_i(\partial_{z_k}))F
   = \frac{a(a-1)}{3}q_i^2\phi_{i,1} W_m
       (z_j-z_k) Z^d +\text{terms of degree at most }d.
$$
As in (6), the left side is an operator with constant term
$\phi_{i,1}$ and lower-degree corrections applied to
$(\partial_{z_j}-\partial_{z_k})F$. Thus the latter polynomial
has highest homogeneous term
$a(a-1)q_i^2 W_m (z_j-z_k) Z^d/3$. This is forced for both
species on the **same** polynomial, impossible since
$u^2\ne v^2$. This proves injectivity on the full row.

## The count-four endpoint and the final three-ghost series

In (5) the target of $d_2$ from $a=4$ has count two, so the
preceding detection argument does not apply. Instead, at $u+v\ne0$
the classical row at $a=4$ is free under $\partial$ on the two
generators at spins six and seven in (1). There is no incoming
$d_2$ by the vanishing at $R=1,a=6$. Differentiation is injective
on all positive-spin classical cohomology. To see this, use weights
$$
 (h_B,h_c,h_\phi,h_\psi)=(1,0,1/4,3/4)
$$
and the derivation $L(F_j)=j(2h_F+j-1)F_{j-1}$, zero on values
at $j=0$. It preserves the relative complex because $L c_1=0$.
The classical differential commutes with $L$ on undifferentiated
letters. The commutator $[L,\partial]$ acts by twice the spin
and the classical differential preserves spin, proving commutation
on all jets by induction. If $\partial V=0$ on a nonzero class
of positive spin $J$, then
$$
 \partial L^k V=-k(2J-k+1)L^{k-1}V .
$$
Taking the first $k$ with $L^kV=0$ is impossible since
$1\le k\le J+1$. This proves injectivity.

For unequal nonzero real charge magnitudes the
[spin-six computation](fourth.md) gives the first generator $X$
with exact two-loop image. At spin seven the
[lower-page calculation](derivatives.md#uniform-rank-and-survival-tests)
gives rank one for $d_2$ from $R=2,a=4$. Hence the second
generator has nonzero two-loop image. This remains true after
any number of derivatives by injectivity and current conservation.
Thus $\partial^{J-6}X$ spans the entire surviving source and (2)
follows from the [all-spin three-ghost calculation](pure_ghost.md).

The targets have no earlier boundaries by that calculation.
Every higher graph order decreases the count by its order and
increases $R$ by one. Odd orders vanish by the three-dimensional
graph rule. Since there are no more $R=2$ sources with $a\ge5$,
there are no more incoming maps to three ghosts. Pure ghosts
have zero outgoing maps. Subtracting the line (2) at each spin
from the three-ghost exterior series proves the stated formula.

**Complex charges.** For $z=v/u$ with $z^4\ne1$ and $uv\ne0$
the same argument applies, including the spin-seven rank by the
localized polynomial elimination there. At $z^2-z+1=0$ the scalar
in (2) vanishes, so the entire three-ghost exterior series survives.
At $z^2+1=0$ the three-ghost series also survives in full. Indeed
$a\ge5$ is still excluded. At $a=4$ every classically closed
source is generated by differentiating classes of spins six and
seven. The kernel of $d_2$ from spin seven maps onto each higher
kernel by differentiation, since it maps onto the full higher
classical source before taking kernels and differentiation is
injective on the classical target. The [exceptional calculation](special_fourth.md)
sets $d_4=0$ at spin seven, and (2) gives zero at spin six,
hence at all spins. At $z=1$ this last argument likewise gives
$d_4=0$ from $a=4,R=2$, but the count-five-and-higher
injectivity argument is unavailable. For $z=-1$, (1) gives a new
generator at each spin and the propagation argument does not apply.

## Returning to ordinary jets

The [replay](pure_bound.py) constructs the actual connecting map
in (5) for $A_m$. Apply $D$ to $B^a W_m$ and split the terms
containing $p_1$ from those containing $p_2$. Each has just one
such factor. Divide the latter part by $p_2$, apply the
positive-ghost differential and divide by $p_1$. Both divisions
are exact. The first part with the two roles exchanged gives
the negative answer. At $m=0$ the result is
$$
 a(a-1)uv
 \left(B^{a-2}U_1U_2+\frac{B^{a-1}}{a-1}(U_2-U_1)c_1\right).
$$
In particular the spin-six symbol represents $12uv X$.

The [receipt](pure_bound.json) uses unreduced relative monomials
and the [independent Wick operators](../../../notes/reviews/2026-12-13-d4lift.py).
It checks the classical rank, basis and induced two-loop rank
for every combination
$$
 a\in\{4,5,6,8\},\quad J-a\in\{2,3,4\},\quad
 (u,v)\in\{(1,2),(1,1),(1,-1)\}.
$$
The three classical blocks out of $(1,a),(2,a),(2,a-2)$
have $16\,320$ columns in total over these tests. The induced
two-loop ranks at $(1,2)$ for the three successive spin shifts
are $(0,1,1)$ for $a=4$ and $(1,2,2)$ for each larger tested $a$.
At $(1,\pm1)$ all tested induced ranks are zero.

~~~sh
python3 -B pure_bound.py | cmp - pure_bound.json
~~~
