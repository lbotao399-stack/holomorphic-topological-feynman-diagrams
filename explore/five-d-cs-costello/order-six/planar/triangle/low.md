# The finite terms in the planar recursion through order six

Use the signs, measure and normalized $T_h$ of the
[three-point recursion](README.md). The calculation yields
$$
\begin{aligned}
T_2(1)&=-1/20,&T_2(S_2)&=-95/4536,\\
T_2(S_4)&=-6287/900900,&T_2(S_{22})&=-1681/1247400,\\
T_4(1)&=\frac{760321}{13608000}-\frac{130727}{23224320}\pi^2,\\
T_4(S_2)&=\frac{494769851900713}{6178761388800000}
             -\frac{2325967248413}{286941118464000}\pi^2 .
\end{aligned}
$$
These are direct triangle computations. No value of a higher
coefficient enters them.

## Enumeration and signs

[tri.py](tri.py) builds simple triangulations by flipping internal
edges when the replacement diagonal is absent. An ordered traversal
from $01$ numbers the interior vertices canonically. Completeness
at the sizes used here follows from a separate count. Let $N(p,n)$
count triangulations of a rooted $p$-gon with $n$ interior vertices,
with $N(2,n)=\mathbf 1_{n=0}$. A root triangle with boundary apex
leaves two independent polygons, contributing
$$
\sum_{j=2}^{p-1}\sum_{d=0}^n N(j,d)N(p+1-j,n-d).
$$
An interior apex adds, for $n>0$,
$$
N(p+1,n-1)-\sum_{d=0}^{n-1}N(3,d)N(p,n-1-d).
$$
Here the subtraction forbids a second edge between the original
endpoints when we restore the root edge. Thus $N(3,n)$ starts with
$1,1,3,13,68,399,2530$. Each triangle is listed counterclockwise,
the internal edges in lexicographic order. The smaller endpoint
first specifies the tail slot. The sign of the flattened slot
permutation times the sign of the incidence and face determinant
gives $\sigma$.

## Two interior vertices

Call the outer corners $A,B,C$ in order and the interior positions
$u=(x,y),v=(r,s)$. The three disks arise by first inserting $u$,
then inserting $v$ into one of the three triangles. For the symmetric
weights under consideration the sum with $D$ equals half the sum
with dilation of $B,C$ about $A$, by symmetry. Normalize the sum of
the three weights incident to $v$ to one and write $\kappa=t_{uv}$.
With $\tau$ the Schur complement at $u$,
$$
M=\begin{pmatrix}\tau+\kappa^2&-\kappa\\-\kappa&1\end{pmatrix},
\qquad \rho_2=\frac{d\tau\wedge d\kappa}{2\tau^{3/2}}.
$$
For insertion into $ABu$ the equation $s=\kappa y$ holds also under
the dilation. For $ACu$ it is $r=\kappa x$. In either case the
holomorphic block repeats $d\kappa$ and the integrand vanishes.

For $BCu$ use the coordinates
$$
\begin{aligned}
 t_{Bv}&=(1-\kappa)t,&t_{Cv}&=(1-\kappa)(1-t),\\
 t_{Au}&=\tau(1-x-y),&
 t_{Bu}&=\tau x-\kappa(1-\kappa)t,\qquad
 t_{Cu}=\tau y-\kappa(1-\kappa)(1-t).
\end{aligned}
$$
Then $v=\kappa u+(1-\kappa)(t,1-t)$. In edge order
$Au,Bu,Bv,Cu,Cv,uv$ the determinant with the radial column first,
followed by $\tau,\kappa,x,t,y$ derivatives, is
$\tau^2(\kappa-1)$. This gives orientation $-1$, cancelling
$\sigma=-1$. The contraction of $dx\wedge dr\wedge dy\wedge ds$
by dilation is $-(1-\kappa)^2dx\wedge dt\wedge dy$ modulo $d\kappa$.

With $z=1-x-y$ the five areas in some order are
$$
 x,\quad y,\quad \kappa z,\quad (1-\kappa)tz,\quad
 (1-\kappa)(1-t)z .
$$
The lower limit of $\tau$ is $\kappa(1-\kappa)/\min(x/t,y/(1-t))$.
Integration to infinity gives a factor
$\sqrt{\min(x/t,y/(1-t))}$ and changes the $\kappa$ weight to
$\kappa^{-1/2}(1-\kappa)^{3/2}$. Write the square root as
the integral of $d\ell/(2\sqrt{\ell})$ from zero to the minimum.
Then put
$$
 x=\ell t+(1-\ell)X,\quad
 y=\ell(1-t)+(1-\ell)Y,\quad z=(1-\ell)(1-X-Y).
$$
The independent normalized laws are now uniform for $t$ on $(0,1)$
and $(X,Y)$ on the unit triangle, beta with parameters $(1/2,5/2)$
for $\kappa$ and $(1/2,3)$ for $\ell$. The $\kappa$ mass is $3\pi/8$
and the remaining mass is $\int_0^1(1-\ell)^2d\ell/(4\sqrt\ell)=4/15$.
Including the half-dilation and $1/\pi$ gives
$$
 T_2(W)=-\frac{1}{20}\mathbb E W .
$$
[low.py](low.py) uses the binomial expansions of $x,y$ and the
moments $\mathbb E[X^iY^j(1-X-Y)^k]=2i!j!k!/(2+i+j+k)!$,
together with the ordinary beta integrals, to give the four
rational values above.

## Four interior vertices

Ground all three corners at a common vertex **in the metric**,
retaining the individual corner values in the mean equations.
Group parallel edges and sort the resulting $m$ edges by endpoints.
Index groups from zero. Write $R_g$ for the group total and
$b_g+1$ for its multiplicity. The last $b_g$ shares in the original
order inside each group are free simplex coordinates, the first
share being one minus their sum. Let $c_g=e_j-e_i$ on a group
$ij$ with the ground vector zero. Let $o_g$ be the share average
of the attached corner positions, zero for an interior edge. Then
$$
\begin{aligned}
 M&=\sum_g R_g c_g c_g^t,\qquad U=\det M,\qquad
 MY=\sum_g R_g c_g o_g,\\
 M\,dY&=\sum_g c_g[(o_g-c_g^tY)dR_g+R_g\,do_g].
\end{aligned}
$$
Here the positions in the matrix $Y$ are rows. Split the $D$ column
into a sum over groups $p$ containing $B$. Each gives
$R_p f_{pB} c_p B$, where $f_{pB}$ is that share. If $A$ is in
the same group, the share direction from $A$ to $B$ already gives
the column, so the determinant vanishes.

For the summand at $p$, fix $R_p=1$. Order the other totals first,
then the shares group by group. The additional sign is the
permutation from the original edge order to grouped order times
$$
 (-1)^{p+\sum_g b_g(m-1-g)} .
$$
Indeed moving each share past the later totals gives the sum in the
exponent, and deleting the radial pivot gives $p$. The share columns
in $M\,dY$ supply the factor $\prod R_g^{b_g}$ directly. They already
implement the change of variables in the differential form.

For four increasing nonpivot indices $J=(i,j,k,l)$ let
$D_{ij}=c_i^t\operatorname{adj}(M)c_j$. The coefficient of $dR_J$
in $\sqrt U\rho_4$ is
$$
 \frac{\det(c_i,c_j,c_k,c_l)}{4U^2}
 (D_{ij}D_{kl}+D_{ik}D_{jl}+D_{il}D_{jk}).
$$
In the Pfaffian expansion each pairing sign is cancelled by the
permutation of its four differentials. Wedge with the holomorphic
determinant in column order $D$, remaining totals, shares. The
shuffle sign puts $J$ before those remaining totals. Both
holomorphic blocks use $M^{-1}$ and together contribute $U^{-2}$.
Take the numerator $U(o_g-c_g^tY)$ at each of the $m-5$
remaining totals. Thus, if $F$ is the signed sum of products of
the displayed cofactor pairs, incidence determinants and these
holomorphic determinants, with $1/4$, the shares' total factors and
$f_{pB}$ stripped off, the density is
$$
 \frac{f_{pB}\prod_g R_g^{b_g}}{4U^{11/2}} P,\qquad
 P=\frac{F}{U^{m-6}} .
$$
As a homogeneous polynomial to be proved next, $P$ has degree ten
by $6+4(m-5)-4(m-6)=10$.

### Exact grid bound

We give the pole argument so the three values used per nonpivot
variable suffice identically. For each pivot contribution one can
vary just the $B$ attachment at $p$, before contracting the form.
The variable external data do not affect $M$. The polynomial $U$
is multiaffine and squarefree. At the generic point of any factor
it has a simple zero, hence $M$ has corank one by the cofactor
derivative. In a constant basis use
$$
 M=\begin{pmatrix}H&Hz\\ z^tH&w+z^tHz\end{pmatrix},\qquad
 U=w\det H ,
$$
up to a constant basis determinant, with $H$ invertible there.
At each point use the determinant-one shear diagonalizing $M$,
applied to the already differentiated tensors. This replaces $dM$
by the blocks $dH,Hdz,dz^tH,dw$. The last position in either
component is $a/w$, the upper three positions $\lambda-za/w$,
with $a,\lambda$ regular. The sheared differential rows are
$d\lambda-(a/w)dz$ and $d(a/w)$. Each last row costs at most one
pole plus another if it uses $dw$. Each upper singular term
consumes a $dz$ component. In the Pfaffian any pole uses two of
the four forms $dz_1,dz_2,dz_3,dw$. The pairing involving the last
index either uses one $dz$ without a pole or $dz\wedge dw$ with one
pole. Thus at least one of these four differential slots is spent
without gaining a pole. The total order before $1/\sqrt U$ is at
most $2+4-1=5$. This proves the polynomial division in $P$.
The argument works before setting $R_p=1$ by retaining the same
nonpivot differentials and factoring out $R_p$ from the varying
attachment. No $R_g$ divides $U$ since deleting any group leaves
a connected graph, as checked by [numerator.py](numerator.py).

Next fix positive values of the other totals and send a nonpivot
$R_g$ to infinity. The inverse of a rank-one update of the deletion
matrix gives $M^{-1}c_g=O(R_g^{-1})$. The positions and their
other derivatives are bounded and
$c_g^tY=o_g+O(R_g^{-1})$, with this last expansion differentiable
in the remaining variables. The $R_g$ column of $dY$ is
$O(R_g^{-2})$. Put the two $c_g^t dY$ rows first by constant
basis changes. Their limiting rank is at most $b_g$, since the
velocity acts only at $p$. If $dR_g$ occurs in the Pfaffian, its
coefficient is $O(R_g^{-1})$ and those two rows force another
$2-b_g$ inverse powers. If it occurs in the holomorphic block,
the $R_g$ column costs two inverse powers and at least one of the
two rows must still supply another when $b_g=0$. In both cases the
coefficient before $1/\sqrt U$ is $O(R_g^{b_g-3})$. Multiplying by
$U^5$ and removing $R_g^{b_g}$ proves $\deg_{R_g}P\le 2$.
These degree bounds hold as polynomial identities since the other
variables vary on an open set.

[numerator.cpp](numerator.cpp) computes on $\{1,2,3\}^{m-1}$ by
Cauchy–Binet, including the mixed cofactor identity
$$
 D_{ij}=\sum_{|L|=3}R_L\det(c_L,c_i)\det(c_L,c_j),
 \qquad R_L=\prod_{\ell\in L} R_\ell .
$$
It checks exact integer divisions, traps signed arithmetic overflow,
interpolates quadratics in each variable and restores the pivot by
homogeneity. For ordinary weights the integral over one share simplex
of a monomial with free exponents $a_i$ is $\prod_i a_i!/(b_g+\sum_i a_i)!$.
The code scales the product of these moments by $10!$, checking
integrality. The [replay](numerator.json) gives 69 pivot calculations,
2,399 terms after the share integrals and 2,264 surviving scalar
settings after collecting by grounded graph and exponents.
[Their evaluation](periods.md) gives the stated $T_4(1)$ after the
common division by $\pi^2$.

### One quadratic insertion

[square.py](square.py) keeps the share variables symbolic through
the same grid calculation. For each oriented face $v$ the polynomial
$U\Delta_v$ is a bordered determinant. Use top block
$[M\mid \sum R_g c_g o_g]$ and two bottom rows encoding the
two differences of corners, with minus the interior difference
coefficients on the left and the fixed boundary contributions on
the right. The Schur complement gives precisely $\Delta_v$.
Each summand in the top block has rank one. Thus the determinant
is multiaffine of degree four in the totals, supported on trees
since the selected four $c_g$ must be independent. At the indicator
of such a tree $U=1$, and a position is the attachment mean at the
first grounded edge on its tree path. This gives every coefficient
without division.

Multiply $f_{pB}P$ by $\sum_v(U\Delta_v)^2$ before taking the share
moments. This raises the denominator exponent to $15/2$.
The calculation checks all moment divisions using common multiple
$12!$, and with the decoration omitted reproduces the full ordinary
[table](polys.jsonl). There are eight nonzero pivot polynomials
on six disks. The [support and digest](square.json) describe 171,227
weighted scalar integrals. The [second period calculation](periods2.md)
regenerates every one and checks the same digest.

## Returning to the physical coefficient

Equation (1) gives
$$
 A_2=-1/40,\qquad
 A_4=\frac{383723}{27216000}-\frac{130727}{92897280}\pi^2 .
$$
Restoring the exponential gives
$k_2^{\rm top}=-3/20$ and
$k_4^{\rm top}=4216/212625-130727\pi^2/92897280$,
in agreement with the [single-word convention](../README.md).
At order six the exponential contributes
$-A_4/8+A_2/384-1/46080$ in addition to $A_6$.
Hence
$$
 \boxed{\displaystyle k_6^{\rm top}=\frac{T_6(1)}6
 -\frac{3261482016059593}{1482902733312000000}
 +\frac{101866583257931}{482061079019520000}\pi^2 .}
$$
The difference $k_6^{\rm top}-T_6(1)/6$ lies strictly between
$-113799/10^9$ and $-113798/10^9$, by the 20- and 21-term alternating
bounds on $4(\arctan(1/2)+\arctan(1/3))$. The [sweep bound](envelope.md) then gives a strict interval
from $-1/202$ to $1/211$ for the **full** coefficient.
Its sign remains open. The [independent replay](../../../../../notes/reviews/2026-12-13-envelope.md)
checks the sweep and the arithmetic of the endpoints.

Replay from this directory with Python, python-flint and a C++17 compiler.

~~~sh
for i in numerator square periods periods2 low
do
  python3 -B "$i.py" | cmp - "$i.json" || exit 1
done
~~~
