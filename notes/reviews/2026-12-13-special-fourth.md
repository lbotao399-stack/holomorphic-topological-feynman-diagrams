# Independent check of the exceptional arrows at spins seven and eight

The [exceptional calculation](../../explore/physics/3d-induced-level/special_fourth.md)
passes the following direct tests in the two-species neutral relative space.
The [replay](2026-12-13-special-fourth.py) uses the original
[contraction engine](../../explore/physics/3dN2-supercharge/ht3d.py),
the [independent two-loop operators](2026-12-13-d4lift.py)
and the [integrated five-cycle moments](../../explore/taxonomy/higher-order-completion/tadpole_moments.json).
It imports neither the higher-arrow implementation nor the lower-page eliminator.
The [receipt](2026-12-13-special-fourth.json) orders letters as
$B,\phi_0,\phi_1,\psi_0,\psi_1,c$, with derivative orders attached
as subscripts and the coefficient variable $x=z$.

## Wick and normalization tests

At $n=4,6$ use the [endpoint resistance variables](2026-12-13-d4fan.md#direct-endpoint-integral).
Let $P_i=a\prod_{j=1}^i u_j$ be the left source after reducing the
first $i$ path edges and $\Psi_i=\Phi_i/S_i$ the potential divided
by the effective resistance to ground on that prefix. With right
source $b$, nodal elimination gives
$$
 \Psi_{n-1}=(1-u_n)P_{n-1}+v_n b,\qquad
 \Psi_{i-1}=(1-u_i)P_{i-1}+(1-v_i)\Psi_i\quad (i<n).
$$
Indeed node $i-1$ sees the current $P_{i-1}$, the shunt $S_{i-1}$
and the link $A_i$ to potential $\Phi_i$. Thus
$\Psi_{i-1}=(1-u_i)P_{i-1}+\Phi_i/(S_{i-1}+A_i)$.
At the last node $\Phi_n/B_n=u_nP_{n-1}+(1-v_n)b$ in the scale
$S_{n-1}+A_n+B_n=1$, giving the first displayed equality.
Consequently the spoke currents are
$$
 \Psi_0,\quad v_i\Psi_i\quad (1\le i<n),\quad P_n+(1-v_n)b.
$$
They sum to $a+b$. For each assignment of the root derivatives,
expand the product of the indicated powers of these currents.
For the last triangle the moment of $u_n^jv_n^k$ is the product
of the $j$th beta moment with parameters $(1/2,n/2+1)$ and
the $k$th beta moment with parameters $(n/2,3/2+j)$.
This follows by cancellation of the intermediate rising factorials.
The other independent beta laws are those of the endpoint calculation.
The common factor is
$2^n(ab)^{n/2}/((n+1)(n!)^2)$.

For each orientation the program assigns the internal matter slots
first, tests each remaining interaction slot against each eligible
root position and passes the complete list of pairs to the engine.
It divides the joint sum by two. Pulling just the selected root letters
to the front for caching adds their crossing sign against the skipped
odd letters. On the five-cycle this uses all fifteen spoke moments
through degree two. On the fourth-order square tests alone a higher
degree can occur at $R=1$. Discarding those terms preserves the
anticommutator since every such term is a ghost times a constant
operator differentiating only $B$ jets, and $Q_0$ has no $B$ in
its coefficients. At $R=2,a=6$ and $J\le8$ the cycle with six
spokes would require two distinct positive ghost jets and six $B$
letters, of spin at least nine. Thus only the fan is needed there.

The input $B^5(\partial\phi_0)\psi_0 c_1$ gives seven terms at order
four, including $2B^2 c_1c_2c_3/15$ and
$4(1+z^5) B(\partial\phi_0)\psi_0 c_1c_4/21$.
At order six it gives $c_1c_3c_4/1470$. On every
$R=1,a=6$ column the two intermediate orders satisfy
$$
 (\widehat Q_2\widehat Q_4+\widehat Q_4\widehat Q_2)
   =-\widehat Q_6 Q_0.
$$
Exactly six columns are nonzero on either side. For either species
of charge $q$ they have input
$B^5(\partial^i\phi)(\partial^{2-i}\psi)$ with $i=0,1,2$.
The right side is $(-1)^i q^8 c_1 c_3 c_4/735$.
The opposite classical composition vanishes because the output at
$a=0$ is a pure ghost. The nonzero coefficients therefore fix
$N_6/N_2^3=1$ under nilpotency and $N_4/N_2^2=1$.
This is a relative normalization test, with the common normalization
of the order-two kernel supplied separately. The fourth-order square
also vanishes on each of the 290 and 806 tested columns at the two spins.

## One elimination per field

Sweep input columns by increasing count $a$ in each grading $R$.
When reducing a column, pivot on a surviving word of *largest*
output count. Record both the entering count $i$ and the pivot
count $j$. A completed column with $j<B$ vanishes on restriction
to counts at least $B$. Those with $j\ge B$ keep distinct leading
words. The column operations preserve every initial segment of
the input filtration. Hence the exact interval rank $\rho(A,B)$
equals the number of pivots with $i\le A,j\ge B$ of the chosen
parity. The mixed finite difference in the source calculation
counts precisely the pair $(A,B)$. At $R=2$ a lead at $j$ with
drop $i-j$ is the first uncancelled output after adding corrections
of lower count. At a given drop the prior pivot columns with
smaller entering count remove earlier differential images.
Nilpotency ensures that these images are closed to the required
order. This identifies the count with the corresponding filtered
differential rank.

In every grading a drop zero or two can be read using only the
first two operators. Higher terms in the primary column are below
both tested counts, and on any earlier column of the same parity
they cannot enter those counts either. The check recovers the full
third page this way. Every surviving source of count at least four
then has $R=2$ and $a\le6$. The calculation only uses higher
terms for the rank test within that grading and bound. The separate
nonzero-level elimination adds $B_j\mapsto c_{j+1}$ to the classical
operator on the original 1,160 and 2,412 words.

All 120 interval tests agree, including the two quadratic field
extensions and the control $z=2$. At $1,-1$, the roots of $z^2+1$,
and the roots of $z^2-z+1$, respectively, the higher ranks are
all zero. The exact defects in that order are $(4,3,3,1)$ and
$(6,6,3,1)$. At $2$ only the order-four arrow from count four
has rank one, and both defects vanish.

~~~sh
python3 -B 2026-12-13-special-fourth.py | cmp - 2026-12-13-special-fourth.json
~~~
