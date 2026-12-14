# Exact degree-three series on the nonzero-level count quotient

Keep the [degree-three conventions and notation](level_three.md).
The two possible low-spin obstructions there both vanish.
On the quotient dropping counts below four the complete series is
$$
 \sum_J t^J \dim H^3(V_{\ge4})_J
 =\frac{t^{10}(1+t)(1+t+t^2)}{(1-t)^2}
 +\frac{t^8}{1-t}\left(
 1+3t+7t^2+12t^3+17t^4+20t^5+20t^6+17t^7
 +(13+\epsilon)t^8+\frac{(12+2\epsilon)t^9}{1-t}
 \right).
 \tag{1}
$$
In the **full** complex this gives an obstruction to extending
[the associated-graded comparison](level_all.md) to degree three.
At counts $a=4,5,6,7$ and spin $J=a+4$, the count-graded
dimension is one at nonzero classical level and zero in the
zero-level quantum answer. The same holds at $a=8$ unless the
charge ratio belongs to $\{2,-2,1/2,-1/2\}$. The discrepancy
at spin eight coexists with [equality of the total
dimensions](level_eight.md). The computation leaves open the
all-spin comparison of total dimensions in degree three.

## Remaining dimensions of the curl ring

The polynomial in parentheses through degree eight records
$\dim N_m$. The first three values count monomials in the four
variables of weights $2,1,1,1$ after eliminating $h_2$. Here are
the remaining finite relation matrices from [the same polynomial
construction](level_three.md#finite-polynomial-bounds).

| $m$ | rows | columns | rank |
|---|---:|---:|---:|
| 3 | 1 | 13 | 1 |
| 4 | 5 | 22 | 5 |
| 5 | 14 | 34 | 14 |
| 6 | 30 | 50 | 30 |
| 7 | 55 | 70 | 53 |
| 8 | 91 | 95 | $82-\epsilon$ |

The [replay](level_three_lift.py) interpolates a nonzero minor of
the claimed generic rank at each step. Apart from the excluded
ratios and resonances, the only additional root occurs at
$b=-5/4$ for degree six, checked by substitution. The resonant
test uses $b=-2$ and species exchange. Where the rank is smaller
than the number of rows, every larger minor vanishes by checking
the matrix rank through the polynomial degree bound for minors
of order one larger. See the [receipt](level_three_lift.json).

By [the preceding calculation](level_three.md#the-two-rows-on-the-quotient)
the one-ghost contribution to (1) already survives. On the other
row only $m=7,8$ remain for the two-ghost obstruction. Indeed
the two-ghost target has first spin $4+2+4+5=15$ and the
undifferentiated partner generators have spin $8+m$. Lower
generators and their derivatives lift, as do the product
generators for $m\ge9$.

## A lift with no first ghost

Use $n=m+4$, $q_1=1,q_2=b$ and $\lambda_{i,d}=\phi_{i,d}$
for $d\ge1$. Denote the gauge coefficient of $c_j$ by $G_j$
with the ghost placed on the left. On a scalar jet and a partner
jet its values are
$$
 q_i\binom dj\phi_{i,d-j},\qquad
 -q_i\binom dj\psi_{i,d-j},
$$
respectively, taking a negative index as zero. On scalar
polynomials write $g_j$ for the corresponding derivation omitting
the term with $d=j$, which would give $p_i$.

Start at count $h=4$ with the following expression on double poles,
using only positive scalar jets in all coefficients.
$$
 \frac{1}{p_1p_2}\left[
 \frac{B^{h-1}}{(h-1)!}\left(
    \sum_{i,d\ge1}\psi_{i,d} F_{i,d}
       +\sum_{r,j\ge2} c_j B_r K_{r,j}\right)
 +\frac{B^h}{h!}\sum_{j\ge2} c_j
       \left(H_j+\sum_{i=1}^2\frac{L_{i,j}}{p_i}\right)
 \right].
 \tag{2}
$$
Each $F_{i,d}$ uses two scalar jets of species $i$ and one of
the other species, with total weight $n-d$. Each $K_{r,j}$ and
$H_j$ uses one of each, of weight $n-r-j$ and $n-j$ respectively.
Set
$$
 L_{i,j}=F_{i,j}-\sum_{r\ge2}\lambda_{i,r}K_{r,j}.
 \tag{3}
$$
Zero or forbidden indices on $K$ stand for zero.

Extend to each next count by increasing the divided power
of $B$ by one and applying $-G_1/k$ to the coefficient, including
the partners and all poles. This terminates by weight. Use the
full $G_1$ here, so that partner zero jets and loss of an extra
pole are retained. The $c_1$ terms of the differential cancel
by this recurrence since $CB=c_1$. All the other terms repeat
from the bottom by the same rule. Indeed $G_1$ commutes with
the other gauge coefficients, the partner replacement and the
level terms. The partner replacement of a divided power lowers
its index by one without a coefficient. This commutes with
increasing the index throughout the calculation at $h\ge4$,
where the exponents are positive.

At bottom count the equations on $c_j\psi_{i,d}$, $j\ge2$,
$d\ge1$ become
$$
 g_j F_{i,d}-q_i\binom{d+j}{j} F_{i,d+j}
 +q_i\sum_{r>d}\binom rd\lambda_{i,r-d}K_{r,j}=0 .
 \tag{4}
$$
The sign of the last term follows by moving the differential
past $c_j$. The equations at $d=0$ are precisely (3).
The two-partner terms lose a pole.

For two ghosts the required equations are vanishing of the
antisymmetrization in $l,j\ge2$ of
$$
 \sum_i q_i\partial_{\lambda_{i,l}}L_{i,j}
       -g_1 K_{l-1,j} +g_l H_j .
 \tag{5}
$$
These are the coefficients of $c_l c_j$ on simple poles with
only divided powers of the undifferentiated $B$. The first term
uses the lost extra pole, and the second is $kC$ on $B_{l-1}$
at the next count, where the coefficient already contains
$-G_1/k$. No other equations remain. Indeed after (4) the
two-ghost output is $\delta$-closed by squaring the differential.
A nonzero term with largest positive $B$ index $r\ge2$ would
produce a nonzero $\lambda_{i,1}\psi_{i,r-1}$ term by replacing
that $B_r$. Its poles are simple, and it cannot be canceled by
lower-index terms. Thus no positive $B$ remains. With only
$B^h/h!$, closure under $\delta$ then forces both poles simple.

## Exact solvability

We give the rank argument ensuring **every** allowed curl
has a lift. In weight $m$ the simple marked expressions using
$F$ alone span the curls before gauge conditions. This is
[the curl computation](pure_three.md#the-five-variable-quotient)
since a constant partner jet gives zero curl. The kernel at
this stage is exactly the positive partner coefficients of
gradients from $B_r$ with $r\ge2$ and a bilinear scalar
coefficient. Indeed they have zero curl and are independent by
the largest-index test just used. Subtracting the Hilbert series
of the curl ring before gauge conditions from that of the $F$
gives
$$
 \frac{2}{(1-t)^3(1-t^2)}
 -\frac{1-t^4}{(1-t)^3(1-t^2)^2}
 =\frac{1}{(1-t)^3},
$$
the gradient series. This also accounts for all symmetries of
the two identical scalar jets.

Consequently (4) imposes exactly the gauge conditions of indices
$j\ge2$ on the curls, and determines each $K$ uniquely.
Its solution space on $F,K$ has dimension
$\binom{m+2}{2}+\dim N_m$. The last term of (5), considered
alone on $H$, is the simple bilinear Koszul coboundary on
$X^j+bY^j$ for $j\ge2$. The two first polynomials form a
regular sequence with quotient $A$, and the remaining generators
reduce to zero as in [the preceding calculation](level_three.md).
Thus the kernel on one ghost is the sum in dimension of the
degree-zero coboundaries and the one-ghost cohomology. At the
two weights these have dimensions $n-1$ and six respectively.
Indeed the degree-zero input has dimension $n-1$ with no
invariants there, and the classes in the corrected ghost
indices $j\ge4$ use all six dimensions of $A$.

The resulting ranks are as follows. The two-ghost row uses
only unordered distinct indices. The last column gives the
rank on all unknowns $F,K,H$.

| $n$ | number of $F,K$ | rank (4) | number of $H$ | rank on $H$ | combined rank |
|---|---:|---:|---:|---:|---:|
| 11 | 196 | 143 | 36 | 20 | 163 |
| 12 | 274 | $216-\epsilon$ | 45 | 28 | $244-\epsilon$ |

For the last column the first two ranks already give the lower
bound by block form. All entries are affine in $b$. The replay
checks the upper bounds 163 and 244 at respectively 165 and
246 distinct integers. Every minor of the next larger order
therefore vanishes identically. At $b=-2$ the second combined rank
is checked directly, and exchanging species covers $b=-1/2$.
Zero columns need no storage in the replay. Thus (5) can be
solved on $H$ for every solution of (4). This proves (1).

## Sharp nilpotence and the highest count in the quotient

In $N$ the first vanishing power of $h_1$ has exponent
$$
 e=\begin{cases}
 8,&b\in\{2,-2,1/2,-1/2\},\\
 9,&\text{otherwise}.
 \end{cases}
$$
Indeed the ninth power vanishes by [the preceding
test](level_three.md#finite-polynomial-bounds). Append the row
$T^8$ to the degree-eight matrix of the table. An order-83
minor, determined by interpolation through the bound 122, is a
nonzero constant times
$$
 b^{44}(b-2)(2b-1)(2b+1)^2(b+2)^2(b-1)^9(b+1)^{22}.
$$
Thus the eighth power is nonzero away from the indicated
exceptions among the admissible charges. At $b=2,-2$ the
[direct rank tests](level_three.json) show that the eighth
power vanishes while the seventh survives. Species exchange
covers the other two ratios.

In the quotient $V_{\ge4}$ the sharp upper count is $e+3$.
For $e=8$, the only possible undifferentiated generator of
count twelve occurs at spin sixteen by [the preceding
bound](level_three.md#passage-to-all-spins). At that spin
a leading count-twelve class needs a nonzero partner curl,
since the one-ghost generators require $J-a\ge5$. This curl is
zero by the count recurrence on $N$ and $h_1^8=0$.
For both values of $e$, sharpness follows from the construction
below before lowering by four.

## A difference between the count filtrations

Construction (2) for $m=7,8$ also works with **bottom count
zero**, dropping the first bracket multiplied by $B^{h-1}/(h-1)!$
at $h=0$ but keeping its higher-count extensions. To verify this,
take the solution at bottom four and lower every divided-power
index by four, discarding negative indices. This is
$\partial_{B_0}^4$ on the expressions. It commutes with the
differential, which has no coefficient containing $B_0$, and
kills every term at counts below four. Hence it maps from the
quotient to the full pole complex. By naturality of the
[two-pole map](pure_bound.md#localizing-the-two-scalar-constants)
these give ordinary degree-three classes.

Fix $4\le a<e$. Choose a functional in degree $a$ of $N$
nonzero on $h_1^a$. By (1) and its proof it lifts to a pole
cycle on counts at least four, of spin $a+8$. Its partner
curl at count $a+4$ is nonzero by [the count
recurrence](level_three.md#the-two-rows-on-the-quotient)
since at this count it pairs with $(-h_1/k)^a$. Remove leading
classical boundaries in counts above $a+4$, using
[the classical vanishing](pure_three.md) there. This preserves
the partner curl at every count, since the partner component
of a degree-one boundary on poles is a $\delta$-boundary.
Thus the class has leading count $a+4$ in the quotient.

Apply $\partial_{B_0}^4$. The resulting full pole cycle has
spin $a+4$ and leading count $a$. Its simple marked component
retains its nonzero curl, since lowering takes
$B^{a+3}/(a+3)!$ to $B^{a-1}/(a-1)!$. This also holds for any
representative differing by a $\delta$-boundary, because the
lowering commutes with $\delta$. After mapping to ordinary
cochains the class still has leading count $a$. Indeed any
reduction to smaller count could be restricted to the quotient
of counts at least four, where the comparison is a filtered
isomorphism and no boundary changes the partner curl. Since
the classical leading group has dimension one, the full
nonzero-level count-graded dimension is exactly one.

For the quantum complex the same unique leading class is hit
by the [injective two-loop map](pure_bound.md#detecting-every-source-with-at-least-five-counted-letters)
from degree two at count $a+2$, which at spin $a+4$ also has
dimension one. This establishes the stated distinction.

~~~sh
python3 -B level_three_lift.py | cmp - level_three_lift.json
~~~
