# The first correction from five tails to four

Let $L$ be the formal Hamiltonians on the symplectic plane including translations, modulo constants. Work relative to $E=-pq$ at weight 74. The [bound of 7338](../plane-thirteen-bound/) improves to
$$
                   \dim H^{13}(L,E)_{74}\le7077 .
$$
The new condition uses the bracket of a Witt field and an active horizontal derivative. At six transverse arguments it converts the active derivative given by a five-root polynomial into a sixth-root multiple. The four existing tails then become five. On cochains this tests the reverse passage, from five tails to four. The calculation includes the competing map from five transverse arguments.

## Coupled equations

Use the [tail filtration](../plane-thirteen-tail/) and first work in $F_5/F_3$. The other associated complexes have zero degree-thirteen cohomology, so an upper bound here is sufficient. Write $C_{m,s}$ for the complex preserving the number $m$ of transverse inputs and the number $s$ of tails. Use $d$ for its differential, $d_\perp$ for the part increasing $m$ by one at fixed $s$, and $\delta$ for the part preserving $m$ and decreasing $s$ by one.

Use the [previous table](../plane-thirteen-bound/#singleton-maps-at-four-and-five-tails). We first account for at most $23+792$ dimensions at five tails in transverse degrees four and five. After passing to the kernel of these successive projections, representatives may be chosen with no terms at five tails below six transverse arguments. Indeed primitives used at five tails lift as cochains to the two-tail-count complex; the changes at four tails are allowed. The term at six arguments, denoted $Y$, is a class on the full collision $T_6$. There is no preceding system in this degree on more positions, and the representative uses at most one active argument before the translations.

At four tails we may now account for the four-argument term and then the two-center projections at five arguments, with bounds $14$ and $96+203$. The outgoing tests into three-center splits at six arguments remain valid: the only new term is $\delta Y$, which uses at most two active arguments. In fact an off-diagonal Witt action changes only one active argument to a tail on chains. Thus the three-center projections are unchanged. Removing the two-center classes from the incoming four-label collision affects only the four-tail terms.

The remaining five-argument term at four tails comes from $T_5$; denote the representative by $X$. In the ordinary system at six arguments restrict to the split $5+1$, keeping the full collision of the five labels. Denote the unknown projected primitive by $H$. We need the following equations:
$$
 dX=0,\qquad dY=0,\qquad
                 dH+\alpha X+\delta Y=0,\qquad [d_\perp Y]=0 .
 \tag{1}
$$
Here $\alpha$ is the [singleton insertion](../plane-thirteen-tail/#insertion-ranks), and in the third equation $\delta$ includes the projection. Common nonzero scalar factors on $X$ or $Y$ are immaterial. In the last equation use the 26 [two-transverse tests](../plane-thirteen-bound/#the-two-transverse-bracket).

For the third equation both images have active degree at most two. Their top terms restrict to the collision of the five labels with the sixth position independent. The map into the split complex detects exactness there: its refinements start at three centers and have zero degree-thirteen cohomology. Equivalently, evaluate the top active cochains on the sixth slot of vertical degree two and the extra active derivative
$$
                  P(v)=\prod_{i=1}^5(v-x_i).
$$
Indeed on that slot $u_6=0$, and the six-label moment equations become the five-label equations. In the active determinant take the basis $1,v,\ldots,v^4,P(v)$. Contracting with the last argument leaves the ordinary five-label determinant. The position of the last slot stays free. The Čech degree of that slot adds one to the old active degree. This gives the split projection by the [Koszul comparison](../plane-witt.md#the-preserving-differential). Both $X$ and $Y$ use the first active degree, so only the first active degree of the parent is needed on this projection. This also explains why the two-transverse term from $X$ drops out.

## The horizontal bracket

Use the [two translations and centered coefficients](../plane-thirteen-bound/#six-transverse-arguments-and-five-tails). In the split system center the first five positions and write $x$ for the sixth position relative to their mean. Put $P_h=\sum_{i=1}^5 x_i^h$. For the positive field $e_j=v^{j+1}\partial_v$, the action on the active derivative, including the motion of its roots, gives
$$
   \partial_v\big(v^{j+1}P(v)\big)+
            \sum_i x_i^{j+1}\partial_{x_i}P(v)
       =P(v)U_j(v),\qquad
   U_j(v)=(j+6)v^j+\sum_{h=1}^j P_hv^{j-h}.
$$
Centering adds no term on $P(v)$, which depends only on differences. Divide by $P(v)(v-x)$:
$$
 P(v)U_j(v)=P(v)U_j(x)+
           P(v)(v-x)\frac{U_j(v)-U_j(x)}{v-x}.
$$
The first summand enters $dH$. The second enters $\delta Y$. Keeping only $j=1,2$ in this equation inserts the respective tail quotients
$$
                              7,\qquad 8(v+x).
$$
Place this tail first. Shift all five tail powers by substituting $v=z+x/6$, where $z$ is relative to the six-label mean.

For comparison, the term from $X$ inserts the following field first among the positive Witt fields, with $a$ the singleton exponent and $v_\nu$ the four existing tail arguments:
$$
                 w^a P(w)\prod_{\nu=1}^4(v_\nu-w)\,\partial_w .
$$
Expand before insertion. The translation is already present and the Euler slot is omitted. The coefficients of $P(w)$ follow by the elementary symmetric recursion from the $P_j$.

## Active coordinates and Witt equations

For $m=5,6$ use the [active matrices](../plane-thirteen-bound/active.py) in vertical degree 37. Let $\ell$ denote the degree in the dual centered variables $X_i$ of that calculation. In this paragraph $X_i$ denotes the derivative on position $x_i$, distinct from the whole cochain $X$. The active equations are
$$
 \sum_i\partial_{X_i}F=0,\qquad
 \sum_i u_i\partial_{X_i}^jF=0\pmod{\sum_i u_i}
                      \quad(1\le j<m).
$$
Take alternating transverse coefficients. The [kernel calculation](kernel.cpp) gives the following dimensions at 251, in increasing order from $\ell=0$:
$$
\begin{array}{c|rrrrrrr}
 m&0&1&2&3&4&5&6\\\hline
 5&53&208&348&411&324&152&50\\
 6&60&357&909&1569&2085&&
\end{array}
$$
For five labels $\ell\le6$ by the [normal order bound](../plane-witt-mark.md#the-first-active-degree); the six-label system here has $\ell\le4$ by the tail powers. To evaluate $Y$ on singleton power $x^a$ set $u_6=0$ and substitute
$$
                 X_6=\frac{6Z+\sum_{i=1}^5 X_i}{5}.
$$
Take $a!$ times the coefficient of $Z^a$. Indeed in the chain coordinates relative to the first five labels, the six-label derivatives on the parent are $X_i-\sum_{l=1}^5 X_l/5-Z/5$ and the last derivative is $Z$. Translation invariance in the six dual variables gives the stated substitution.

In the [replay](check.py) the three systems have the following positive Witt degrees and required total exponents, counting all Witt indices, singleton powers when present, and tail powers:
$$
 \begin{array}{c|rr}
       &q_0&D\\\hline
 X&2&23-\ell\\
 Y&0&14-\ell\\
 H&0&15-\ell .
 \end{array}
$$
Use the [centered single-field action](../plane-thirteen-bound/#the-two-transverse-bracket) on $Y$. For $H$ put $m=5$ in the internal centered operators. On the parent keep $5P_j$ from the four tails and $U_j(x)$. The shift of a tail exponent $t$ by $j$ still has coefficient $t+j+7$. The centering correction shifts it by $-1$ with coefficient $-tP_{j+1}/5$. For $j=2$ add the shift by one with coefficient $x$, since $P_1=0$. The singleton power $a$ is raised by $j$ with coefficient
$$
          a-2(j+1)+(j+6)+4=a+8-j,
$$
and lowered by one with coefficient $-aP_{j+1}/5$.

For $X$ there are five positions, four tails and no singleton. Use $4P_j$, tail coefficient $t+j+6$, the intermediate shifts by $j-h$ with coefficient $P_h$ for $1\le h<j$, and the same centering correction as for $H$. Use all positive fields. In addition to the usual bracket, when field $e_j$ acts on another transported field $e_a$ it contributes
$$
                      -\frac{a+1}{5}P_{j+1}e_{a-1}
                      \qquad(a\ge2).
$$
This is differentiation of the center in the translated power $(v-\bar x)^{a+1}$. The horizontal corrections on the other fields have an extra active argument and disappear on the first active row. The [chain signs](../plane-witt.md#translation-and-the-small-witt-calculation) alternate the removed field and use the bracket first.

## Elimination

For $Y$ prescribe the 2085 coefficients of the minimum tail tuple and solve the four invertible tail systems. For $X$ proceed from $\ell=6$ downwards. At each order clear independent incoming boundary coordinates, keeping the resulting changes at smaller orders. Solve a maximal invertible minor of the outgoing equations, allowing the remaining coordinates to vary freely. Their multiplicities per copy at $\ell=6,\ldots,0$ are $0,0,1,1,2,2,3$. This leaves at most
$$
                       324+411+2(348+208)+3\cdot53=2006
$$
variables. For $H$ solve a maximal minor at each order and keep all remaining equations. The only free coordinates are one per copy in orders six and five, giving $50+152=202$ variables. The third equation of (1) now has 7549 rows. The [rank transcript](check.log) gives
$$
 \begin{array}{c|r}
 \text{columns and tests used}&\text{rank at least}\\\hline
 H&202\\
 H,X&1682\\
 H,Y&1265\\
 H,X,Y&1943\\
 H,X,Y\ \text{with the last equation of (1)}&1969 .
 \end{array}
$$
The same residual columns for $H$ are obtained in both eliminations. In particular the homogeneous primitive on this split vanishes in degree thirteen. At fixed transverse count the $Y$ test after allowing for $H$ imposes at least $1265-202=1063$ dimensions of constraints. In the coupled problem the number to use is the last row of the table.

All pivot choices are made at 251. Use the corresponding nonzero minors over the rationals, allowing only their rows when solving for coordinates. This gives superspaces containing the true solutions even if other rational ranks increase. In particular the active coordinates are retained by solving those independent active equations, and an internal operator on a genuine solution is read off on the free rows. The [code](check.py) checks every active kernel column and every internal operator on the full active matrix coordinates modulo 251. Products evaluated in binary64 have integer summands with absolute total below $2^{53}$. The other products use modular integer arithmetic or integer arrays with reduction after each matrix product. The two-step Witt test is an auxiliary probe. The bound uses only necessary equations and the displayed rank minors.

The remaining dimension from (1) is at most $2085+2006+202-1969=2324$. To see that this suffices for the total complex, choose the normalized representatives linearly. In the kernel of their free-coordinate map the $Y,X$ classes vanish. The higher five-tail terms can be removed since there is no degree-thirteen contribution above six arguments. The homogeneous four-tail term at six arguments then has zero $5+1$ projection by the first rank. Its other projections and its marked collision satisfy the [previous bounds](../plane-thirteen-bound/#singleton-maps-at-four-and-five-tails). Higher transverse terms again have no degree-thirteen contribution. Consequently
$$
                 (23+792)+(14+96+203)+2324+(582+399+2644)
                       =7077 .
$$
This is an upper bound on the plane factor. The full connecting map out of the 2874-dimensional five-tail group is still undetermined.

Run with Python, NumPy, python-flint and a C++20 compiler.
~~~sh
python3 -IB check.py | cmp - check.log
~~~
