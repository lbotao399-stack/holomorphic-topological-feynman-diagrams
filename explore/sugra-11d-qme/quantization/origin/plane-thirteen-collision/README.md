# The six-label collision at four tails

In the [six-transverse complex](../plane-thirteen-six/), take plane weight 74 and four tails. Let $T_6$ denote the full collision submodule in moment degree 41. On its Witt complex the map $J$ restricting the new transverse argument to a quadratic and retaining five marked tails has
$$
                     \ker(H^{13}(T_6)\xrightarrow{J}H^{14}(T_6\text{ with mark}))=0 .
$$
Here $H$ includes the active and transverse shifts, the translation and the indicated tails. This removes the remaining bound of 2644 on the full collision. For Hamiltonians $L$ on the formal plane modulo constants with translations included and $E=-pq$, it gives
$$
                         \dim H^{13}(L,E)_{74}\le4259 .
$$

## The two equations

By the [support comparison at four tails](../plane-thirteen-bound/#singleton-maps-at-four-and-five-tails), in the kernel of the two-center projections we may use a representative on $T_6$. The marked target in degree fourteen has positive Witt degree zero on the collision. An exact image must vanish there. The higher support terms have negative preceding degree after the common center and translation are removed. Thus the equations on a representative $V$ after translation reduction are
$$
                           dV=0,\qquad JV=0 .
$$
Only the direct term contributes to $J$ on $T_6$. At a generic collision all the weights $u_i$ are nonzero and $u_i\prod_{k\ne i}(x_i-x_k)=0$ by the moments, so the [exchange term](../plane-thirteen-six/#insertion-and-marking) is zero even on the nonreduced ring.

Write $x_i$ for the six positions relative to their mean, so $\sum_i x_i=0$. For internal position degree $d$ the parameters in the three ordinary degrees twelve, thirteen and fourteen are
$$
                q_0=0,1,2,\qquad D=10+d .
$$
For the marked target they are $q_0=0$, $D=5+d$. The sum of the positive Witt indices and the tail exponents, including the additional mark exponent when present, equals $D$. Both the Witt and the tail tuples alternate. The [normal order bound](../plane-witt-mark.md#the-first-active-degree) gives $0\le d\le10$.

## Centered differential

Set $P_j=\sum_i x_i^j$ and
$$
 D_j=\sum_i\left[\left(x_i^{j+1}-\frac{P_{j+1}}6\right)\partial_{x_i}
                         +(j+1)x_i^j u_i\partial_{u_i}\right].
$$
This derivation preserves the trace and higher moment ideal as a whole. On the moment of order $r$ it gives $r+j+1$ times the moment of order $r+j$ minus $rP_{j+1}/6$ times the moment of order $r-1$. The moments of order at least six reduce by the monic position polynomial. The diagonal ideal and hence its torsion submodule $T_6$ are stable as well.

Use the [chain signs](../plane-witt.md#translation-and-the-small-witt-calculation) with the usual Witt bracket. For an entry $e_j=w^{j+1}\partial_w$ remove it with sign $(-1)^i$ for its zero-based index $i$. Keep the following terms, sorting both exterior tuples with signs:
* On the internal coefficient use
$$
           -D_j+\left(10-\frac{5(j+1)}2\right)P_j+
                      \frac12\sum_{r=1}^{j-1}P_rP_{j-r}.
$$
* Raise any tail exponent $t$ by $j$ with coefficient $t+j+7$, or by $j-r$ with coefficient $P_r$ for $1\le r<j$.
* Lower $t$ by one with coefficient $-tP_{j+1}/6$. Lower another Witt entry $b\ge2$ by one with coefficient $-(b+1)P_{j+1}/6$.

The first two terms follow from the [divided differences](../plane-thirteen-jet/#the-closed-pair) with four tails. For the last terms write $c$ for the mean before quotienting by translation. On a component with one translation argument retain the simple center pole $c^{-1}$. The translation differential from components without translation acts by $\partial_c$ minus the sum of $(b+1)$ times lowering a positive index $b\ge2$. It is injective by the highest pole. In its cokernel a double pole becomes the negative sum of these lowering terms times a simple pole. In chain signs the action on the center pole from the removed field $e_j$ gives
$$
                 \frac{P_{j+1}}6 c^{-2}+\frac{j+1}6 P_j c^{-1}.
$$
On eliminating the double pole, lowering that same field cancels the second term, and $P_1=0$ for the omitted Euler slot. Lowering every other field gives the stated correction. Differentiation of the relative tail positions gives the correction on $t$. This reduction is equivariant under all six permutations, since the chosen mean is invariant.

For $J$, let $a$ be the mark exponent and choose a tail $t$ in the five-tail tuple, with its deletion sign. Insert the field
$$
       w^{a+t}\prod_{i=1}^6(w-x_i)\,\partial_w
       =\sum_{r=0}^6 c_r e_{a+t+5-r},\qquad
       c_0=1,\qquad c_r=-\frac1r\sum_{j=1}^r P_j c_{r-j}.
$$
The translation argument is already present, so the translation component of this field gives zero. Drop the Euler component by relativity. In the original expression the remaining terms with a positive power of the mean kill the simple pole.

One can also check $Jd=0$ directly. Inserting $f(w)=w^{a+t}\prod_i(w-x_i)$ in the single-field equation gives $f(x_i)=0$ and $f'(x_i)T_6=0$ by the generic collision calculation above. Internal divided differences vanish since $f$ contains both factors corresponding to each pair. The omitted constant and linear fields give zero by centering and the Euler equation. The terms acting on another tail of exponent $l$ reduce to
$$
       (a+t+l)w^{a+t+l-1}\prod_i(w-x_i)+
               2w^{a+t+l}\,\partial_w\prod_i(w-x_i).
$$
They cancel by alternation in $t,l$. In particular compositions starting in order five may use the actual moment relations. The [operator calculation](jet.py) checks ordinary $d^2$ through order ten and $Jd$ through order four before using those relations.

## Four compatibility equations

At each internal degree use the increment-zero matrix from the preceding degree to clear independent boundary coordinates. Lift the boundaries with all their higher increments retained. On the remaining columns solve a square invertible minor of the two equations. The numbers of boundary coordinates, solved coordinates and free coordinates at each step are
$$
\begin{array}{c|rrrrrrrrrrr}
 d&0&1&2&3&4&5&6&7&8&9&10\\\hline
 \text{boundary}&5&6&9&11&15&18&23&27&34&39&47\\
 \text{solved}&2&5&8&15&22&35&48&67&87&116&147\\
 \text{free}&0&1&1&1&1&0&0&0&0&0&0 .
\end{array}
$$
The free coefficients are in the invariant part of $T_6$ at internal degrees one through four. Substitute the solved coordinates and keep only four remaining rows:
$$
\begin{array}{c|c|c|c}
 d&\text{ordinary Witt indices}&\text{mark exponent}&\text{tails}\\\hline
 7&-&0&(0,1,2,3,6)\\
 8&-&0&(0,1,2,3,7)\\
 9&(2,5)&-&(1,2,3,6)\\
 9&-&0&(0,1,2,3,8)
\end{array}
$$
All maps on internal coefficients are words in $P_j,D_j$, acting from right to left. To order them use
$$
\begin{aligned}
 [D_i,P_j]&=jP_{i+j}-\frac j6 P_{i+1}P_{j-1},\\
 [D_i,D_j]&=(j-i)D_{i+j}-\frac{j+1}6 P_{i+1}D_{j-1}
                                  +\frac{i+1}6 P_{j+1}D_{i-1}.
\end{aligned}
$$
These identities follow on the generators $x_k,u_k$. On a coefficient of internal degree $d$, $D_0=41+d$. The four rows have respectively 60, 100, 164 and 165 nonzero ordered words modulo 251.

## Testing the free coefficients

First enlarge each free coefficient to the invariant centered moment ring in its degree. The [cycle-index dimensions](../plane-witt-blocks.md#the-symmetric-moment-quotient) sum to
$$
                       1159+2439+3951+5349=12898.
$$
Use the same [invariant columns and two-block tests](../plane-thirteen-bound/#collision-multiplicities) as before in each degree. These tests give 24670 rows and vanish on collision coefficients. In the same column order append the four equations, using trace-zero weights $u_i$ with no proper nonempty subset summing to zero. Before specialization apply Leibniz and the identity
$$
 D_j\sum_i x_i^r u_i^b=(r+(j+1)b)\sum_i x_i^{r+j}u_i^b
                             -\frac r6 P_{j+1}\sum_i x_i^{r-1}u_i^b.
$$
At each specialization remove translation and the linear moment. This leaves four variables with moment equations of degrees two through five, a regular sequence by interpolation. In degree $d$ evaluate on $(1,\alpha_1,\alpha_2,\alpha_3)$ with $\alpha_i\ge0$ integers summing to at most $d$. This is invertible by the falling-factorial basis. Reduce by all multiples of the four remaining moments. The retained dimensions in degrees seven, eight and nine are the corresponding coefficients of
$$
                          \prod_{j=2}^5(1+z+\cdots+z^{j-1}),
$$
namely 15, 9 and 4. Use 120, 102 and 90 specializations respectively. The [joint rank](check.log) over the field of 251 elements is
$$
   24670+120\cdot15+102\cdot9+90\cdot8=28108
   \quad\text{rows},\qquad 29637\quad\text{columns},\qquad
                   \operatorname{rank}=12898 .
$$
In the [evaluation](check.py) integer products for the divided Leibniz sums in 32-bit arrays have total at most $2^9\cdot250^2$. Contractions use at most 286 terms between reduced arrays. Other power products use 64-bit arrays with reduction between derivatives. The [sparse compression](../plane-thirteen-74/rank.cpp) only takes linear combinations of actual columns.

Each selected invertible minor lifts over the rationals with denominators prime to 251. The moment quotient reductions lift as well, since the weights lift with the prescribed traces and the regular sequence dimensions persist. Thus the map from the enlarged coefficient space is injective. No spanning assumption on the chosen invariant columns is needed. All four free coefficients vanish and the normalized representative is zero.

The [four-plus-two projection bound](../plane-thirteen-pair/) and [coupled tail comparison](../plane-thirteen-descent/) now give
$$
                 (23+792)+(14+96+203)+2324+(408+399)=4259 .
$$
This estimate still allows two-center terms and classes at five tails. It gives no nonzero lower bound on plane cohomology.

Run with Python, NumPy, python-flint and a C++20 compiler.
~~~sh
python3 -IB check.py | cmp - check.log
~~~
