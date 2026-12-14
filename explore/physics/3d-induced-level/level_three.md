# Degree three at nonzero level has a finite count bound

Take the relative two-flavour complex of [the level comparison](level_all.md),
with $uv(u^2-v^2)\ne0$ and classical nonzero level. Divide the
differential by $u$ so the charges are $(1,b)=(1,v/u)$, and use
$k\ne0$ for the rescaled level. Write $D+kC$ for the differential
with $CB=c_1$. Let $V_{\ge4}$ be the **quotient complex** obtained
by dropping terms of count $a<4$, and put
$\epsilon=\mathbf1_{(b+2)(2b+1)=0}$. Then

* In the full complex every degree-three cohomology class at every
  spin has a representative of count at most **twelve**.
* In the quotient the number of new generators under total
  differentiation at each spin $J\ge17$ is exactly
  $18+2\epsilon$. These generators have representatives of count
  at most **seven**. In the full complex the same count bound
  holds modulo derivatives at these spins.

The quotient statement counts classes before testing the further
equations at counts zero through three. One cannot infer equality
with the zero-level quantum theory from this bound.

## The two rows on the quotient

By the [two-pole comparison](pure_bound.md#localizing-the-two-scalar-constants),
applied with count filtration as in [the interval argument](level_all.md#nonzero-level-at-high-count),
$H^3(V_{\ge4})=H^1(L_{\ge4})$. Everything is finite at fixed spin.
This identification respects filtration by count at most $a$ as
well, by the same argument on each interval $[4,a]$. Put
$D=\delta+G$, separating the replacement of $B$ by a partner
from creation of a positive ghost. Filter first by ghost count.
The first cohomology on the poles has only two possible sources.

1. One ghost in the cohomology of $G+kC$ on $H^0_\delta$.
   This part always survives.
2. The kernel of $G+kC$ on $H^1_\delta$ without ghosts. The only
   possible further obstruction goes to two ghosts on $H^0_\delta$.

Use the [classical curl computation](pure_three.md) including its
convention for positive scalar jets and spectator ghosts. In both
rows total derivatives form independent copies. Use $B^h/h!$ at
count $h$ on the first row and $B^{h-1}/(h-1)!$ multiplying
the marked word on the second. Then $C$ inserts $c_1$ on the
left and decreases $h$ by one with coefficient one. With the
ghost on the left this has the same sign convention as the
gauge coefficient on a marked word. It commutes with total
differentiation. Thus on the dual we adjoin a polynomial variable
$s$ recording $h-4$. It has degree one, and the first gauge
polynomial acquires the summand $ks$. There is no upper cutoff
in the graded sum. All dualizations are spin by spin.

On the first row the dual Koszul sequence is
$$
 X+bY+ks,\quad X^2+bY^2,\quad X^3+bY^3,\quad X^j+bY^j\quad(j\ge4).
$$
The first three form a regular sequence by solving for $s$ and
then using coprimality. Their quotient is
$$
 A=\mathbb C[X,Y]/(X^2+bY^2,X^3+bY^3),\qquad
 \operatorname{Hilb}(A)=(1+t)(1+t+t^2).
$$
The other generators lie in the ideal of the second and third by
degree. Subtract their expressions there. The dual homology of
the row is $A$ times the exterior algebra on the corrected
generators of degrees $j\ge4$. Including the shift $4+2$ for
bottom count and two positive scalar jets, its one-ghost part
contributes
$$
 \frac{t^{10}(1+t)(1+t+t^2)}{(1-t)^2}.
 \tag{1}
$$

Here are actual representatives. For $P$ in the degree-$d$ graded
dual of $A$, write it as a polynomial with pairing by differentiation
at zero. At any bottom count $l\ge3$ put
$$
 U_l(P)=\sum_{r=0}^d\frac{B^{l+r}}{(l+r)!p_1p_2}\,
 W\left(\frac{(-1)^r}{k^r}(\partial_X+b\partial_Y)^r P\right),
 \qquad W(X^iY^j)=\frac{\phi_{1,i+1}\phi_{2,j+1}}{(i+1)(j+1)} .
$$
These solve the closedness equations on $L_{\ge l}$ by
[the simple-pole recurrence](level_all.md#nonzero-level-at-high-count).
They have spin $l+2+d$. The words $U_4(P)c_j$ for $j\ge4$ give
(1), with derivatives. Indeed their bottom coefficients pair with
the corrected generators just as with the original ones because
the corrections only use indices two and three. Their counts are
at most seven.

On the second row put $z$ on the marked slot, $X_1,X_2,Y_1,Y_2$
on the scalar slots. Use separate symmetry within each scalar pair.
Write
$$
 M=\prod_{i=1}^2(z-X_i)(z-Y_i),\qquad
 h_j=\sum_{i=1}^2(X_i^j+bY_i^j)-(1+b)z^j .
$$
By the [curl test](pure_three.md#the-five-variable-quotient)
the graded dual of this kernel, before overall derivatives and
with the spin shift $4+4$ removed, is
$$
 N=\mathbb C[X_1,X_2,Y_1,Y_2,z]^{S_2\times S_2}/(M,h_2,h_3,h_4,h_5).
 \tag{2}
$$
Indeed $h_1+ks$ eliminates $s$, so $h_1$ itself is unrestricted.
The monic quartic with the four scalar roots also has $z$ as
a root modulo $M$. Its recurrence gives all $h_j$ for $j\ge6$.
In particular a functional on $N_m$ specifies the bottom curl and
its values on $(-h_1/k)^r$ times degree $m-r$ specify the higher
counts. We next prove
$$
 \dim N_m=12+2\epsilon\qquad(m\ge9),
 \qquad h_1^9=0\text{ in }N .
 \tag{3}
$$
Moreover every functional in these degrees lifts to an actual
cycle of count at most seven.

## Finite polynomial bounds

Here is a determinantal proof using only rational arithmetic. Use
$T=h_1$, $w=Y_1+Y_2-z$, $q=Y_1Y_2$. Then with $x=X_1+X_2$,
$y=Y_1+Y_2$ and $p=X_1X_2$ the first two equations give
$$
 x=T+z-bw,\qquad y=z+w,\qquad
 2p=x^2+b(y^2-2q)-(1+b)z^2.
$$
In the polynomial ring on $q,w,z,T$ with weights $2,1,1,1$
use all degree-nine monomial multiples of $4h_3,4h_4,4h_5,4M$.
These give 140 rows on 125 monomials. The [replay](level_three.py)
and [exact receipt](level_three.json) verify the following.

* With the extra row $T^9$ the rank is at most 113 identically.
  To bound minor degrees, assign column weight $i+j$ to
  $q^iw^jz^rT^s$ and assign each row the largest entry degree
  in $b$ minus its own column weight, taking this maximum over
  nonzero entries. Each minor degree is bounded by the sum of
  the selected weights. For order 114 the sum of the 114 largest
  row and column weights is 231. The augmented matrix has rank
  at most 113 at every integer $b=0,\ldots,231$.
* Without that extra row a minor of order 113 has degree bound
  178. Interpolation at $0,\ldots,178$ gives a nonzero constant
  times
  $$
   b^{65}(b-1)^{10}(b+1)^{36}(b+2)^4(2b+1)^4(15b^2+41b+15).
  $$
  The last quadratic is irreducible and at $b=2$ equals the
  prime 157. At this specialization modulo 157 the rank is 113.
  Thus some minor is indivisible by the quadratic, excluding
  rank loss at either root. At $b=-2$ the original and augmented
  ranks are both 111. Interchanging species covers $b=-1/2$.
  This proves (3) in degree nine. The nilpotence bound is sharp
  at $b=3$, where adjoining $T^8$ in degree eight increases the
  rank from 82 to 83.
* Set $z=-w$ and take degree ten in the resulting ring.
  The 64 by 36 relation matrix has two maximal minors with
  degree bounds 130 and 122 whose polynomial greatest common
  divisor is a nonzero constant times $b^{11}(b-1)(b+1)^2$.
  Each minor is again checked by interpolation through its
  bound. Hence $N/(z+w)$ vanishes in degree ten. It vanishes in
  all larger degrees too. In odd degree every monomial has a
  degree-one factor, and in every degree at least two, a
  monomial has a degree-two factor. Thus multiplication by
  $z+w$ surjects in all steps from degree nine onwards.

This proves the upper bound in (3).

## Products and the extra two lifts

For each $P$ as above use the ordinary cycles
$$
 M_1=\phi_1\psi_1,\qquad
 H=\phi_{1,1}\psi_1+\phi_{2,1}\psi_2-Bc_1.
$$
They remain closed at nonzero level since $c_1^2=0$. Multiplication
by either or its derivatives takes poles with bottom count three to
bottom count four. For each $m\ge9$ form the twelve lifts
$$
 U_3(P)\partial^{m+2-d}M_1,\qquad
 U_3(P)\partial^{m+1-d}H ,
 \qquad d=0,1,2,3 ,
 \tag{4}
$$
using a basis of the indicated dual of $A$ at each $d$.
At bottom count four their curls span, with
$S=X_1+Y_1+z$, $V=Y_1-bX_1$, the two families
$$
 \operatorname{Av}\big[P(X_2,Y_2)S^{m-d}\big],\qquad
 \operatorname{Av}\big[P(X_2,Y_2)V S^{m-d-1}\big].
 \tag{5}
$$
Here $\operatorname{Av}$ averages within the two scalar pairs.
Indeed the [exponential calculation](pure_three.md#constructing-the-lifts-in-all-higher-degrees)
gives factors $-r^2e^{rS}$ and $r(1-b+rV)e^{rS}/b$
for the two ordinary series in a variable $r$. The other
scalar slots contribute $P$. Thus the change of spanning
expressions is invertible.

At $b=-2$ put $F(r)=\phi_1(r)^2\phi_2(r)$ with full Taylor
series and define
$$
 Z(h,j)=\frac{B^{h-1}F(r)\psi_{1,j}}{(h-1)!p_1p_2}
        +\frac{B^h F(r)c_j}{h!p_1^2p_2}.
$$
Use the coefficients
$$
 [r^{m+3}]Z(4,1),\qquad
 [r^{m+2}]\left(Z(5,1)+\frac{k}{2}Z(4,2)\right).
 \tag{6}
$$
The series $F$ is gauge invariant. In $DZ(h,j)$ the
$\psi_{1,0}c_j$ terms cancel, and replacing any further $B$
loses a pole. Thus $DZ(h,1)=0$ and $DZ(4,2)$ has only
$2B^3 F(r)\psi_{1,1}c_1/(3!p_1p_2)$. This cancels the
$C$ contribution from $Z(5,1)$ with the indicated coefficient.
The other level terms fall below the cutoff or contain $c_1^2$.
Exchanging species covers the other resonance.

To see independence consider the formal space of coefficients
of the two families (5), with the coefficient labels $P$ in
the graded dual of $A$, and append the two labels of (6) at
resonance. Applying the differential operator dual to $h_1$
to the bottom curls decreases $m$ by one. On the labels (5)
it acts by $\partial_X+b\partial_Y$ on $P$, since it kills
$S$ and $V$. On (6) it sends the second to a nonzero multiple
of the first at $m-1$ and kills the first, by the count
recurrence following (2). This operator has fourth power zero.
If there were a nonzero relation, apply the largest power leaving
its formal coefficient list nonzero. At the new degree
$n\ge m-3\ge6$ it would be a relation among the kernel labels.
For each family the kernel labels are exactly $1,bX-Y$ by
$A/(X+bY)$ and its dual. At resonance add the first label
of (6), whose curl is a nonzero multiple of
$\operatorname{Av}[(X_1+X_2+Y_1)^n]$.

These four or five curls are independent. The monomial
$X_1^2 X_2^{n-2}$ isolates the extra one. In the remaining
four, $X_1^j X_2 z^{n-j-1}$ for $j=2,3$ isolate the two
with $P=bX-Y$, with distinct second-to-first coefficient
ratios $-bj/(n-1)$. Finally $z^n$ and $X_1z^{n-1}$
separate the two with $P=1$. This proves (3) and the claimed
lifting. All counts in (4) and (6) are at most seven.

## Passage to all spins

Here we justify that no extra generators appear from derivatives
of the lower-weight obstructions. On the quotient and the pole
complex use the [lowering derivation](pure_bound.md#the-count-four-endpoint-and-the-final-three-ghost-series)
$L(F_j)=j(2h_F+j-1)F_{j-1}$ with weights
$(1,0,1/4,3/4)$ on $B,c,\phi,\psi$. It kills the scalar
constants, so descends to double poles. It commutes with
$\delta,G,C$ separately, preserves both filtrations, and
$[L,\partial]=2J$. All spaces here have strictly positive spin
bounded below and finite spin pieces. They split into derivative
strings on vectors killed by $L$. Indeed, by induction on spin,
$L\partial$ is invertible on the preceding spin, with eigenvalue
$(r+1)(2s+r)$ on the $r$th derivative of a vector killed by
$L$ of spin $s$. Subtracting a derivative therefore reduces to
the kernel of $L$. This argument also shows that taking the
quotient by derivatives is exact on such spaces with intertwining
maps, since any lift of a vector killed by $L$ can be corrected
by derivatives from the kernel of the map.

On the no-ghost row, modulo derivatives at $J\ge17$, all
$12+2\epsilon$ generators have actual lifts by (4) and (6).
The kernel of the possible obstruction injects modulo derivatives
into that row by the preceding splitting. Thus this is the exact
number on this row. Equation (1) contributes six more. This
proves the claim on $V_{\ge4}$, including the count bound on
the representatives modulo derivatives. The same splitting for
the count filtration shows that any such generators of the
full cohomology can be represented in counts at most seven.
Explicitly, take a full class killed by $L$. Its image in the
quotient is killed by $L$, and its expression modulo derivatives
there lifts in counts at most seven. Correct the expression
within that filtration to be killed by $L$. It now equals the
image exactly, by uniqueness of the splitting. Lift any boundary
used for this equality to the full complex and subtract its
differential. The discarded terms have count at most three.

Finally at spins $J\le16$ every degree-three class has count
at most twelve after removing leading classical boundaries,
because [the classical formula](pure_three.md) requires $J-a\ge4$
for $a\ge4$. Derivatives preserve count. This proves the stated
all-spin bound. The obstruction at the two remaining low
generator spins 15 and 16 and the low-count extension problem
are separate from this result.

~~~sh
python3 -B level_three.py | cmp - level_three.json
~~~
