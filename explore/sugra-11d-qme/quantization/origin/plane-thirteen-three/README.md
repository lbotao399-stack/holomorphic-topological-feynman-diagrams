# Descent from four tails onto three centers

Let $L$ be the Hamiltonians on the formal plane modulo constants, including translations. Work relative to $E=-pq$ at weight 74. The [bound of 4259](../plane-thirteen-collision/) improves to
$$
                        \dim H^{13}(L,E)_{74}\le3986 .
$$
In the last six-transverse term at four tails, the bounds on the four-plus-two and three-plus-three projections drop from $408,399$ to $294,240$. The new condition comes from the equation with **three** tails. On both split systems it forces extra divisibility in the transverse weights.

## The equation below four tails

Use the [coupled comparison](../plane-thirteen-descent/) through the last homogeneous six-transverse term. In the kernel of the preceding projections the five-tail terms and all four-tail terms below six arguments may be set to zero by boundaries. Changes of representatives lift to the full cochain complex, allowing changes at lower tail counts. Write $Z$ for the remaining four-tail term at six arguments. It comes from the [support step through two centers](../plane-thirteen-bound/#singleton-maps-at-four-and-five-tails) and has zero $5+1$ projection. Use representatives through active degree two.

At three tails the equations through five transverse arguments are unchanged. At six arguments the added term is $\delta Z$, where $\delta$ converts one active horizontal derivative into a tail on chains. Thus it has active degree at most three on cochains. The [four-argument elimination](../plane-thirteen-tail/#four-transverse-arguments) still works: its last test projects onto a triple and three singletons, of minimum active degree four. Likewise the [five-argument projections](../plane-thirteen-tail/#removing-the-five-argument-projections) on three or more centers can be removed, since the necessary outgoing tests are on four or more centers. We retain the three-tail term at five arguments on at most two centers.

Choose one label with position $y$ and project at six arguments onto the split $3+2+1$ with this singleton. Denote the three-tail projection on $3+2$ at five arguments by $X$. It is closed. Write $H$ for a primitive in the $3+2+1$ test. The equation on this split is
$$
                       dH+\alpha X+\delta Z=0 .                 \tag{1}
$$
As in [singleton insertion](../plane-thirteen-tail/#insertion-ranks), only selection of this singleton contributes to $\alpha$ on the top active degree. The split test detects exactness there because refinements have zero preceding cohomology. In (1) we allow arbitrary $H$.

## Restricting the active coefficient

Write $P_5(t)$ for the monic polynomial on the five labels other than $y$. In the active arguments at six labels take the basis
$$
                        1,t,t^2,t^3,t^4,P_5(t).
$$
Set $u_y=0$ in the top active component of $Z$. The last argument now has zero Koszul action and the other five see the five-label moments. The component containing $P_5$ represents the projection on $5+1$. This is zero on first active cohomology of the five-label parent by the choice of $Z$. Indeed its positive Witt degree is zero, so there is no preceding positive Witt cochain. We may remove this component by an active boundary in the restricted complex. The component without $P_5$ is an active class in degree two on the five remaining labels, with $y$ an independent Laurent variable.

Project that class on $3+2$ and denote the result by $U$. It is closed in positive Witt degree zero. To see the induced action, observe that the line of $P_5$ is stable under the simultaneous Witt action modulo $P_5(t)(t-y)$. After the component with that argument is removed, the other arguments transform by ordinary remainder modulo $P_5$. The variable $y$ has derivative coefficient three, since $u_y$ is zero. It interacts with each of the four tails with multiplicity one. There are no divided differences between $y$ and the other five labels. All restrictions commute with simultaneous translation. One may take the mean of the triple as translation center throughout, projecting the degree-zero positive Witt components by the simple pole.

Here is the determinant comparison used in these projections. For an ordered split of the labels, let $A$ send a polynomial remainder to the tuple of its remainders on the blocks. In active degree $r$ the cochain map is
$$
                         (\det A)\,\Lambda^r(A^{-T}).
$$
This is polynomial by complementary minors. The moment covector on the original space is the pullback of the split moment covector, so the displayed map commutes with the active differential, first at distinct roots and hence everywhere. In top degree it is the identity on determinant coordinates. Thus in the [Čech comparison](../plane-witt.md#the-preserving-differential) it induces ordinary ring restriction. The $5+1$ assertion follows since the last column of $A$ then has only the singleton entry $P_5(y)$, canceled by the determinant on components containing that argument.

For the projection in (1) the same cancellation leaves exactly the degree-two projection on $3+2$. In $\delta Z$ the active argument converted into a tail must be $P_5$, since otherwise the remaining arguments contain $P_5$. The terms involving the active boundary removed above do not contribute: tail conversion anticommutes with the active differential, as the corresponding component of the square of the differential. With $x$ the pair center relative to the triple, the [divided difference for the converted argument](../plane-thirteen-descent/#the-horizontal-bracket) therefore inserts as the first tail
$$
                      7\quad (j=1),\qquad
                      8(t+y)+2x\quad (j=2).                       \tag{2}
$$
Indeed the sum of the five relative positions is $2x$.

## The three-center rank

Let $v$ be the positive even pair moment degree. The triple has moment degree $40-v$, and internal degree $d=0,1$. Its multiplicities are the [triple counts](../plane-witt-blocks.md#images-with-at-least-two-positions), leaving $v=2,4,\ldots,34$. The parameters of the ordinary positive Witt complexes are
$$
\begin{array}{c|rrr}
      &q_0&D&\text{tails}\\\hline
 X&2&21+d&3\\
 H&0&14+d&3\\
 U&0&13+d&4 .
\end{array}
$$
Use the associated internal degrees, starting at $d=0$. Write $a,b$ for the exponents of $x,y$ respectively. In $X$ omit $y$. For clarity the single-variable shifts by $j$ on the input of the cochain have the following coefficients, with $t$ now denoting a tail exponent:
$$
\begin{array}{c|ccc}
      &a&b&t\\\hline
 X&a+12-(j+1)(2+v)&-&t+j+6\\
 H&a+14-(j+1)(2+v)&b+8-2(j+1)&t+j+7\\
 U&a+14-(j+1)(2+v)&b+4-2(j+1)&t+j+7 .
\end{array}
$$
For the mixed shifts of total increment $j$ with both increments positive, the multiplicities are two for a pair position with a tail, one for the singleton with a tail, and two for the pair with the singleton in $H$ only. These are the [positive Witt actions](../plane-witt.md#translation-and-the-small-witt-calculation). Use the ordinary bracket on Witt entries, with exterior signs. The map $\alpha$ inserts the field
$$
                w^{3+b}(w-x)^2\prod_{i=1}^3(z_i-w)\,\partial_w
$$
first in $X$, where $z_i$ are the remaining tail variables.

At $d=0$ solve $dX=0$ after clearing independent boundary coordinates, keeping all positive Witt entries. Changes by boundaries only change $H$ in (1). The middle dimension is 2130. Of these coordinates 1052 are cleared and 1069 solved, leaving nine. For $U$ the equations of $e_1,e_2$ leave two of 109 coordinates. In (1) keep the same two fields, using (2) on $U$. For every $v$ the [matrix](check.py) has
$$
               445\text{ rows},\qquad
               339+9+2=350\text{ columns},\qquad
               \operatorname{rank}_{251}=350 .
$$
The normalized kernels are taken by solving independent rows via invertible minors. The corresponding minors lift over the rationals, so these matrices give necessary conditions even if the individual rational kernels shrink. It follows that $U$ vanishes at $d=0$. At $d=1$ its own positive Witt equations already have full column rank 162. Hence $U=0$ on the triple-pair split.

## Consequence on the two remaining projections

There are two ways to join $y$ to one of these blocks. For the resulting four-plus-two projection, use the active basis ending in the triple polynomial on the four-label side. For the three-plus-three projection, use the basis ending in the pair polynomial on the new triple. In both cases the remainder map has the block form
$$
                      A=\begin{pmatrix} A_{32}&0\\ *&h(y)\end{pmatrix},
$$
where $A_{32}$ is the remainder map for the other five labels and $h$ is the position polynomial of the block not joined to $y$. This follows by reducing $P_5$ on the enlarged block. On a component without the last argument the complementary-minor formula therefore gives $h(y)U$, up to orientation sign. The component with that argument has already vanished. In particular both projected active coefficients vanish upon setting $u_y=0$.

Use the [distribution description](../plane-witt-mark.md#the-first-active-degree) on each nonsingleton block. On an enlarged block of size $n=4$ or $3$, the first active class is specified by its value at the constant derivative, modulo $\sum_i u_i$. Restricting that value to $u_y=0$ is exactly the component without the last argument above. For the four-label block the result uses the remaining triple, and for the odd-degree triple it uses the remaining pair. These classes have no preceding active term after taking first active cohomology on each block. Thus the value polynomial vanishes on the corresponding hyperplane. By alternation the same holds for every label in that block. The coordinate forms in the trace-zero polynomial ring are pairwise nonassociate prime elements for $n\ge3$. Consequently the polynomial is divisible by $\prod_i u_i$. The normal-order and moment equations commute with this multiplication, so the quotient has the same order and moment degree lower by $n$.

For the four-label block of degree $b$, take the active basis at $b-4$, multiply by the four weights and apply the [four-plus-two equations](../plane-thirteen-pair/) at the **original** degree $b$. The [ranks](check.log) give upper bounds
$$
  0,0,2,2,4,6,8,10,14,16,20,24,28,32,38,42,48
                   \qquad (b=7,9,\ldots,39),
$$
summing to 294. The earlier degrees already had zero multiplicity.

For two triples the original even degree is $a=40-v$ and the odd degree is $b=v+1$. Only the odd-degree block needs the extra divisibility test. Write $N(j)$ for the number of nonnegative solutions of $2r+3s=j$. The [two-center Witt ranks](../plane-thirteen-bound/check.log) allow one copy in internal degrees $(0,0),(0,1),(1,0)$ and none in $(1,1)$. Hence the upper bound is
$$
      \sum_{v=2,4,\ldots,34}
          \left[N(a-3)\big(N(b-6)+N(b-8)\big)+N(a-5)N(b-6)\right]=240 .
$$
The pure six-label collision has [already vanished](../plane-thirteen-collision/). This proves the total bound
$$
                          4259-408-399+294+240=3986.
$$

Run with Python, NumPy and python-flint.
~~~sh
python3 -IB check.py | cmp - check.log
~~~
