# Degree three at nonzero level, independent calculation

I checked [the two rows and the stable range](../../explore/physics/3d-induced-level/level_three.md)
and [the low generator lifts](../../explore/physics/3d-induced-level/level_three_lift.md).
This calculation uses a different linear section for the curl ring.
For spins 15 and 16 it gives explicit dual certificates over
$\mathbb Q[b]$ for the vanishing of the obstruction. The
[script](2026-12-13-level-three.py) does not import the original
rank or lift programs. The [receipt](2026-12-13-level-three.json)
includes all eight certificates.

## Pole comparison and the stable range

Use the count filtration and the relative complex, with charges
$1,b$ and $b(b^2-1)\ne0$, and a nonzero classical level $k$.
In a column where a scalar constant is invertible, first take the
graded pieces by count. The partner replacement there has the
contractible pairs of the [localization calculation](../../explore/physics/3d-induced-level/pure_bound.md#localizing-the-two-scalar-constants).
The remaining letters carrying count are partners. Thus on any interval
with lower endpoint four or higher the kernel of the map from the
three-column total complex to the ordinary column has cohomology only
in total degrees at least five. This proves both directions of the
comparison in degree three, including compatibility with upper count
bounds. At fixed spin all filtrations here are finite.

For the two resulting rows the divided powers are important.
On the unmarked row the level term takes a positive power of $B$
to the preceding divided power and puts $c_1$ on the left. On the
partner row the exponent is one lower but the same coefficient one
occurs, with the ghost also on the left. The
[one-partner curl calculation](../../explore/physics/3d-induced-level/pure_three.md#the-five-variable-quotient)
therefore adjoins $ks$ to the first dual gauge polynomial, where
$s$ records count above four. Eliminating it leaves gauge indices
at least two. On the unmarked row the first two remaining polynomials
are coprime. The quotient $A$ has graded dimensions $1,2,2,1$.
For example, with differentiation pairing, its dual has basis
$$
 1,\quad X,\quad Y,\quad XY,\quad bX^2-Y^2,\quad
 -bX^3-3bX^2Y+3XY^2+Y^3.
$$
Applying $\partial_X+b\partial_Y$ kills just the span of $1,bX-Y$,
and its fourth power is zero.

On the marked row use the ring $N$ of equation (2) in
[the stable computation](../../explore/physics/3d-induced-level/level_three.md#the-two-rows-on-the-quotient).
For each of the two product families the operator dual to $h_1$
acts on the displayed six labels alone. It kills both
$X_1+Y_1+z$ and $Y_1-bX_1$. At $b=-2$ the additional two bottom
labels, up to nonzero scalars and averaging, are
$$
 (X_1+X_2+Y_1)^m,\qquad
 (z+Y_2)(X_1+X_2+Y_1)^{m-1}.
$$
The linear sum inside the powers has derivative zero, and
$z+Y_2$ has derivative $-1$. These give one additional kernel
label. In particular the coefficient $k/2$ in the second lift
has the required sign. The level term on the partner in the
higher count is $-k\psi_{1,1}c_1$, and the gauge action on
$\psi_{1,2}$ contributes $2\psi_{1,1}c_1$.

For $m\ge9$ a dependence among the labels would descend by at most
three applications to a dependence among kernel labels in degree
$n\ge6$. The monomial $X_1^2X_2^{n-2}$ detects only the extra label.
For the two labels containing $bX_2-Y_2$ the ratios at
$X_1^jX_2z^{n-j-1}$ are $-bj/(n-1)$ for $j=2,3$. The remaining
two are distinguished by $z^n$ and $X_1z^{n-1}$.
All statements are after pairwise symmetrization. This gives the
lower bound and actual cycles. The rank calculation below proves
they fill the dual. Consequently $h_1^4 N_{m-4}=0$ for every
$m\ge9$, in particular $h_1^9=0$, without an augmented rank
calculation in degree nine.

## A different linear section

Retain $x=X_1+X_2$, $y=Y_1+Y_2$, $z$ and $q=Y_1Y_2$, eliminating
only $p=X_1X_2$ via
$$
 2p=x^2-z^2+b(y^2-2q-z^2).
$$
Use all monomial multiples of $4h_3,4h_4,4h_5,4M$ in the chosen
degree. The script tests minors by interpolation at consecutive
integers straddling zero. A determinant degree bound is the sum
of the row maxima of the entry degrees. For the upper bounds it
suffices to sum the largest such maxima for the first forbidden
size and check one more integer than this bound. For the lower
bounds the script chooses row and column orders independently
of the original calculation and takes polynomial greatest common
divisors of nonzero minors. The variable in the printed factors
is the charge ratio $b$.

| Degree | Columns | Generic rank | Rank at $b=-2$ |
|---:|---:|---:|---:|
| 3 | 13 | 1 | 1 |
| 4 | 22 | 5 | 5 |
| 5 | 34 | 14 | 14 |
| 6 | 50 | 30 | 30 |
| 7 | 70 | 53 | 53 |
| 8 | 95 | 82 | 81 |
| 9 | 125 | 113 | 111 |

The only possible extra roots beyond $0,\pm1$ are $-2,-1/2$.
Species interchange takes one to the other. In degree ten on
the section **$x+y=0$** the rank is 36 on 36 columns, since
the common factor of the selected minors is a constant times
$b^{12}(b-1)^3(b+1)^{10}$. Every monomial of larger weight
has a factor of weight ten because the generators have weights
one and two. Thus multiplication by $x+y$ surjects from degree
nine onwards. This proves the stable upper bound.

In degree seven augmenting by $h_1^7$ gives rank 54 everywhere
under consideration. In degree eight augmenting by $h_1^8$ gives
generic rank 83. The two selected minors of order 83 have common
factor, up to a constant,
$$
 b^{43}(b-1)^8(b+1)^{14}(b-2)(2b-1)(b+2)^2(2b+1)^2.
$$
Direct ranks at $2,-2$ are respectively $82,81$, unchanged by
augmentation. Therefore the exact nilpotence index is eight
at $b=\pm2,\pm1/2$ and nine otherwise.

## Dual certificates for the two-ghost equations

Use $n=11,12$ and equations (3)–(5) of
[the simple-pole lift](../../explore/physics/3d-induced-level/level_three_lift.md#a-lift-with-no-first-ghost).
The recurrence uses the full $G_1$ on poles. In particular the term
$-g_1K_{l-1,j}$ comes from acting with $kC$ on the positive $B$ jet
one count higher. The term differentiating $L_{i,j}$ comes from
a scalar losing a pole. The remaining two-ghost component is closed
under the partner replacement. If a positive $B_r$ is present, its
largest index $r\ge2$ supplies a unique partner jet of order $r-1$
with a first scalar jet, forcing that coefficient to vanish. With
only undifferentiated $B$ the extra poles must then vanish as well.

Write the partner equations as $\mathcal F(F,K)=0$, and the
antisymmetric equations as
$\mathcal R(F,K)+\mathcal H(H)=0$.
To prove solvability for all such $F,K$ it suffices to prove
$$
 \mathcal R^* A \in \operatorname{im}\mathcal F^*
 \quad\text{for every } A\in\ker\mathcal H^* .
 \tag{1}
$$

Use the following factorial pairing. A scalar jet of order $d\ge1$
pairs with exponent $d-1$ with factor $d!$. A marked partner of order
$d$ pairs with exponent $d$ with factor $d!/q_i$, where $q_1=1,q_2=b$.
Ghost and positive $B$ indices pair at their own exponents with
factorial weights. For two identical species use symmetric polynomials
and evaluate the coefficient at any ordering of the indices.
Use the sum of the two permutations as basis even for coinciding
exponents. A two-ghost test is an antisymmetric polynomial
$A(T,U)=\sum_{l,j\ge2}A_{lj}(X,Y)T^l U^j$.

The kernel in (1) consists of the cycles of contraction against
$X^j+bY^j$ for $j\ge2$, in total weight $n-2$. In the exterior basis
$e_j$, put
$$
 f_j=e_j-(X+Y)e_{j-1}+XY e_{j-2}\quad (j\ge4).
$$
This triangular change kills all contractions beyond the first two,
which form the regular sequence already checked. In weight nine
the cycles have basis $f_4\wedge f_5$ and the Koszul boundary of
$e_2\wedge e_3\wedge e_4$. In weight ten multiply those two cycles
by $X,Y$, and add $f_4\wedge f_6$ and the boundary of
$e_2\wedge e_3\wedge e_5$. Indeed the regular quotient supplies
the stated homology, while the third exterior power has no homology
or incoming boundary at these weights. The script uses this order,
taking the two $X$ multiples before the two $Y$ multiples.

Here are the polynomial maps tested in the replay. For species $i$
write $a,a'$ for the two identical scalar variables of that species
and $c$ for the other. Put $X_1=X,X_2=Y$ in the following formulas
for a **single** pair. For a polynomial $P_{ij}(a,a',c,z)$ testing
the $c_j$ partner equation, the corresponding marked component of
$\mathcal F^*P$ sums over $j$ the terms
$$
 [q_i(a^j+(a')^j-z^j)+q_{3-i}c^j]P_{ij}.
$$
Its $K$ component at ghost index $j$, in the positive $B$ variable
$t$, is
$$
 t\sum_i P_{ij}(X_i,t,X_{3-i},t).
$$
These follow directly from the factorial pairing with the binomial
coefficients of the partner equations.

On the right of (1) the marked component is
$$
 q_i^2\sum_{l,j} z^j
 \operatorname{Sym}_{a,a'}\!\left[
 a^{l-1} A_{lj}(X,Y)\big|_{X_i=a',\ X_{3-i}=c}
 \right],
$$
where $\operatorname{Sym}$ sums both orders. The $K$ component at
index $j$ retains powers $t^{\ge2}$ of
$$
 -\sum_{l,i} q_i
 \left[
 t^l A_{lj}
 + t X_i^{l-1} A_{lj}\big|_{X_i=t}
 + l X_i t^{l-1}A_{lj}
 \right].
$$
The first two summands distinguish differentiation of the scalar
adjoined in (3) and differentiation of the old scalar.
The last summand includes the factorial ratio $l!/(l-1)!$.

The receipt gives $P$ solving $\mathcal F^*P=\mathcal R^*A$ in
each case. A tuple $[i,d,j,x,y,z,r,c]$ with zero-based species $i$
records coefficient $c$ divided by the listed common denominator
on the symmetrized pair of powers $(x,y)$, other scalar power $z$,
partner power $d$, ghost index $j$ and charge power $b^r$.
All eight solutions have degree at most two in $b$.
The program substitutes every solution after clearing constants
and compares integer coefficients including the powers of $b$.
This proves (1) uniformly, including both resonances.

## Counts and the comparison

The generator count on the quotient is consequently $18+2\epsilon$
per spin from 17 onwards. The derivative splitting used here is exact
on positive spin pieces. The lowering derivation preserves both count
bounds and its commutator with the derivative is twice the spin.
On the derivative of any vector killed by lowering, the usual
successive factors $(r+1)(2s+r)$ are nonzero for lowest spin $s>0$.
This gives both existence and uniqueness of the splitting, and
preserves the count-seven bound on representatives of new generators.

At spins at most 16, classical leading degree three at count $a\ge4$
requires spin at least $a+4$. At spin 16 and count twelve the only
possible leading summand is the constant partner curl. It evaluates
on $(-h_1/k)^8$ at bottom count four. A total derivative of a lower
spin cannot contribute there. This proves the sharp quotient bound
of eleven at the four ratios of index eight and twelve otherwise, since
the preceding power is nonzero and the two-ghost lifts exist.
The corresponding upper bounds pass to the full complex by restricting
to counts at least four and subtracting lifted boundaries.

For the lower bounds in the full complex, differentiating four times
in $B_0$ commutes with the pole differential and annihilates every
discarded count. It therefore takes cycles on the quotient to genuine
full pole cycles. A nonzero leading partner curl on a divided power
survives this lowering when its resulting count is at least four.
Projection back to the count quotient detects it because a boundary
on poles cannot change that curl. Hence for $4\le a\le7$, and also
$a=8$ away from $b=\pm2,\pm1/2$, the nonzero-level full complex has
one leading class at spin $a+4$ and count $a$. In the quantum theory
the corresponding classical line is hit by the injective two-loop
map at count $a+2$. This checks the stated filtered distinction
without asserting an unfiltered dimension comparison.

~~~sh
python3 -B 2026-12-13-level-three.py | cmp - 2026-12-13-level-three.json
~~~
