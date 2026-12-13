# Arbitrary unsplit depths at the two ends

The determinant power persists when either end is replaced by any
number of nested parallel pairs. This calculation also includes the
one-square case, whose terminal graph is a tetrahedron. It deals with
*unsplit* markings, with the two sources at each end on the same
innermost path.

## Ordered graph and formula

Use $s\ge1$ squares with the [same vertices and links](README.md).
The left endpoint pair is $a_1,b_1$. The right pair is $a_s,b_s$
for $s>1$ and $c_1,d_1$ for $s=1$. Attach arms of depths $m,l\ge0$
on the left and right respectively, with $m+l$ odd.
At an arm of depth $d$, begin with its ordered endpoints $a,b$.
For each $j=0,\ldots,d-1$ add two fresh vertices $u_j,v_j$ and
edges $a u_j,u_j v_j,v_j b$. Use $u_j,v_j$ as the next $a,b$.
At the end add a three-edge path from $a$ to $b$ through the two
source vertices on that side. Order vertices by squares first, then
all new pairs on the left, all new pairs on the right, then
$X_0,X_1,X_2,X_3$. Order edges left arm, right arm, squares, links.
The [graph constructor](arms.py) uses exactly these orders.

In either arm call the direct lengths $a_j$ on $u_j v_j$ and denote
the middle length of its final path by $t_*$. Write $T_L,T_R$ for
$t_*\prod_{j<d} a_j$ on the two arms. Keep the balanced sources,
determinants $\delta,\epsilon,L_i$ and polynomial $U$ of the chain.
Set
$$
 h=s+(m+l-1)/2,\qquad n=2h+2,\qquad q=h+7/2 .
$$
There are $n$ loops and $3n+1$ lengths. The original geometric density
with positive cycle orientation is
$$
 \boxed{\displaystyle
 (-1)^{h(s+1)}\frac{(2h+1)!!}{2^{h+1}}
 (\delta\epsilon)^{h+1}
 \frac{(T_L T_R\prod_i L_i)^h}{U^q}.}
$$
The order of the first six edges at $(m,l)=(1,0)$ differs from the
[short-arm list](README.md) by a permutation. The geometric density
is invariant under such permutations in this convention. Here $h=s$
so the sign is positive.

## Metric directions and oriented determinants

Use the [kernel and Pfaffian derivation](density.md), with the
following replacements. In each arm use the currents $W_0,\ldots,W_d$
on successive incoming leads and finally on the first edge of the
terminal path. On the right denote these by $V_j$. The cycle rows
are these two lists followed by $r_i$ and $Y_i$ in the previous
order. On the left put $\alpha_j=[W_j,P]$ and on the right put
$\gamma_j=[V_j,-P]$. For a square use its earlier local variables,
calling the incoming determinant $A_i$ to distinguish it from the
arm determinants. Thus $A_1=\alpha_0$, $A_s=\gamma_0$ for $s>1$
and $A_i=-\beta_{i-1}$ for $1<i<s$. For $s=1$ the outgoing variable
is $Z_1=V_0$ and $\beta_1=-\gamma_0$. In either case put
$\beta=\beta_s$ and $\Delta=\prod_i\Delta_i$.

For the left arm take the following columns in order with their
metric coefficients, and do the same on the right with
$W,\alpha,\delta$ replaced by $V,\gamma,\epsilon$:
$$
 \begin{aligned}
 v_j&=E_{W_j}-\frac{\alpha_j}{\alpha_{j+1}} E_{W_{j+1}},
 & x_j&=a_j\frac{\alpha_{j+1}}{\alpha_j}\quad(0\le j<m),\\
 v_m&=E_{W_m},
 & x_m&=-\delta t_*/\alpha_m.
 \end{aligned}
$$
Here $E$ denotes the unit column of the indicated cycle.
Append each square's two columns as before.
The direct current is $W_j-W_{j+1}$. Its off-diagonal metric entry
is exactly $-a_j$. The diagonal entries on the kernel are forced by
taking every arm voltage equation against $P$. In fact the direct
columns annihilate the list of transverse currents $\alpha_j$,
the terminal column supplies $-\delta t_*$ in the final equation,
and the outer columns already satisfy their own equations. The same
argument works on the right and also when one depth is zero.
Thus these columns give the entire kernel metric, including at $s=1$.

Let $\mathcal V$ collect all columns and $\eta$ be its alternating
maximal minors, indexed starting at zero. Interleave the two
holomorphic components by cycle and append $dx$ as in the shorter
calculation. For an arm layer the three local columns of the voltage
row pair are the currents $W_j,W_j-W_{j+1},W_j+P$ up to the
preceding direct edge's already determined contribution. The third
row $dx_j$ gives block determinant $-\alpha_{j+1}$. The final
path block gives $\delta$. The right arm gives the corresponding
$\gamma,\epsilon$ factors. Each square gives $-A_i/\Delta_i$,
each link gives $-\beta_i$, and the interleaving sign is
$(-1)^{h+1}$. Therefore
$$
 \begin{aligned}
 J_*&=\det[H;dx]=(-1)^{h+s-1}
 \frac{\delta\epsilon\,(\prod_j\alpha_j)(\prod_j\gamma_j)
              (\prod_i\beta_i)^2}{\beta^3\Delta},\\
 \prod x&=
 \frac{(-1)^{s-2}\delta\epsilon T_L T_R\prod_i L_i}{\beta^2\Delta^2}.
 \end{aligned}
$$
In the first line $H$ denotes the stack of holomorphic rows.
The second identity uses telescoping on each arm, giving
$-\delta T_L/\alpha_0$ and $-\epsilon T_R/\gamma_0$ respectively.

Put $c=(-1)^{\binom{s+1}2}\beta\Delta$. Then the two lists of
arm cofactors and the square pairs are
$$
 \frac{c}{\alpha_j},\qquad \frac{c}{\gamma_j},\qquad
 \left(\frac{c}{\beta_i\Delta_i},-\frac{c}{\beta_i\Delta_i}\right).
$$
Indeed these solve $\mathcal V\eta=0$. Delete the right terminal
column, whose zero-based index $m+l+1$ is even. The first $m+1$
left rows and $l$ right rows have unit triangular pivots. The
remaining right row receives the $V_0$ coefficients multiplied by
$\gamma_0/\gamma_l$. The [square determinant](density.md#pfaffian-and-orientation)
then gives $c/\gamma_l$. For $s=1$ the residual two rows are
$-z_{1j}\gamma_0/\gamma_l,1$ in column $j$, giving the same result.
Consequently $J_*(\prod x)^h\prod\eta$ has the claimed monomial
with sign $(-1)^{h(s+1)+1+\binom{s+1}2}$.

To fix the remaining orientation, let $g=m+l+2$. The chords are the
first edge of each three-edge arm group, then the first edge of each
square, then the first edge of each link pair. Moving them to the
end in cycle order has sign $(-1)^{s+1}$. Indeed the sum of their
zero-based slots has parity $\binom g2+1$, and one subtracts
$\binom n2$ since the edge count is odd. Root at $X_3$.
The left children in tree order are the left new pairs followed by
$X_0,X_1$. The right children are the pairs
$(u_j,b_{\rm old})$ followed by $(X_2,b_{\rm last})$, where the
old endpoint is initially $b_s$ or, at $s=1$, $d_1$, and then
the preceding $v_j$. In the remaining square and link rows the
children are exactly the [short-arm list](density.md#pfaffian-and-orientation)
for $s>1$. For $s=1$ they are $a_1,c_1,b_1$.

For $s>1$ the child list has permutation parity
$l+\binom{s+1}2$. To count, the initial high labels cross $4s-1$
square labels in the remaining rows, giving odd parity since their
number is $2g-1$. The first right old endpoint crosses $4s-3$
smaller labels after the arms and an odd number of high labels before
it. Reordering the remaining right children contributes $l$.
The square and link list contributes $s-1+3\binom s2$.
The edges pointing away from the root number $l+1+s+1$.
For $s=1$ the child parity is $l$ and the count of reversed edges
is $l+2$. In both cases the grounded tree determinant thus has sign
$(-1)^{s+\binom{s+1}2}$. Including the chord permutation gives
$(-1)^{1+\binom{s+1}2}$, as needed for the claimed density.

The same nonsingular test as in the shorter case works at all
depths. Take $P=(0,1)$, $p_0=(1,0)$, $p_2=(-1,0)$ and every
$W_j,V_j,Y_i=(1,0)$. Use $r_i=-(\beta_i/A_i)P_i$.
The square roots are $-1,1$. The nonzero $J_*$ permits choosing
all $x$ equal to one, and the nonzero cofactors imply $U>0$.
Clearing denominators after multiplication by $\sqrt U$ extends
the identity to every positive length and balanced source.

## Exact scalar, first nonzero coefficient and arbitrary insertions

Remove the common factor $(\delta\epsilon)^{h+1}$. When $h$ is
even the bare integral is positive by its density. When $h$ is odd
the end reflection exchanges the two square rows at the left,
flipping the density while preserving $U$ and all central factors.
The right reflection acts on the opposite end. The bare integral
vanishes. The terminal incoming currents $W_m,V_l$ integrate to
strictly negative scalar multiples of $(p_2-p_3)/2,(p_0-p_1)/2$
respectively. In fact the opposite reflection leaves these edges
fixed and eliminates the other linear terms. Eliminating the $r_i$
as in the [corner calculation](README.md#reflection-and-the-opposite-end-responses)
extends the tridiagonal list by direct off-diagonal entries $-a_j$
on either side. Its corner inverse is
$$
 (-1)^{s+1}\frac{(\prod_{\rm both\ arms} a_j)\prod_i L_i}{U}.
$$
For $W_m$ the forcing is minus the right middle length at $V_l$.
For $V_l$ it is minus the left middle length at $W_m$.
Including the density gives sign $-1$ and even square powers in
both cases. This proves nonvanishing on nondegenerate real sources.

Here is the evaluation using the [beta and completion rules](transfer.md).
For the bare integral set $e=h$. For either transverse insertion set
$e=h+1$. Each square determinant and each direct length has exponent
$e$, with denominator power $Q=e+7/2$. At both terminal middle
lengths the exponent is $e$, except on the inserted arm where it
is $e-1$. Write $a=0$ for the usual terminal and $a=1$ for that
exception. The three-edge terminal path has indices $(1,e+1-a,1)$.
Starting at the inside, a layer with incoming index $b$ merges it
in parallel with $e+1$ then adds the two unit leads, giving index
$b-1/2$. After $d$ layers the index is $e+3-a-d/2$.
All parallel beta arguments are positive. The layer numbered $j$
from the inside, starting at 1, gives parallel beta arguments
$5/2,j/2+a$. Consequently the two arms give exactly
$(m+l+1)/2$ factors of $\pi$, with rational remaining multipliers.

For the left arm let $a$ be its exception as above. At square $i$
the incoming and outgoing closing indices are
$$
 g_i=Q-\frac{m+1}2-a-i+1,\qquad f_i=3Q-g_i-2e-4 .
$$
They progress by $-1,+1$ respectively and $f_s$ is exactly the
right index. Each is between zero and $Q$, and each exceeds $3/2$.
The latter follows from their minima at the ends, using $s\ge1$
and $m+l$ odd. Each triangle adds $e+2$, so the strict convergence
tests hold. Exactly one closing index in every tetrahedron is
half-integral. All link factors are rational.
For an arbitrary finite current product the same [tree expansion](transfer.md#integer-shifts-from-currents)
preserves convergence termwise. The shifts are integral at each
step. Every required positive beta argument and intermediate index
follows also from the positive substitutions applied to a convergent
shifted monomial. Thus all coefficients belong to
$$
 \pi^{h+1}\operatorname{span}_{\mathbb Q}\{1,\pi^2,\ldots,\pi^{2s}\}.
$$

At $(s,m,l)=(3,1,2)$ the ten-loop geometric coefficient is exactly
$$
 (\delta\epsilon)^5\pi^5\left(
 -\frac{150071}{5663864606400000}
 +\frac{489763319}{60759781834752000000}\pi^2
 -\frac{84089}{102873704693760000}\pi^4
 +\frac{7}{253349383372800}\pi^6\right).
$$
The [replay](arms.py) verifies all rank-one and orientation identities
at the rational test frame and calculates the first nonzero order for
all 60 choices $1\le s\le5$, $m+l\in\{1,3,5\}$. It checks the short
case against [the first-current evaluator](chain.py) and records
[five nested examples](arms.json), including the two eight-loop
transverse moments for $(2,1,2)$.

~~~sh
python3 -B arms.py > /tmp/chain-arms.json
cmp /tmp/chain-arms.json arms.json
~~~
