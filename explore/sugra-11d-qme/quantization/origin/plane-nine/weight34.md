# The two-transverse-input layer at weight 34

At $T=17$ the unmarked pair can contribute in degree nine at three and five tails. At five tails the positive Witt degree is zero and the exponents $0,1,2,3,4$ fill the whole available degree. The leading marked map then has no positive Witt input to remove. The full first transverse differential is injective on this layer, by the following [boundary ranks](weight34.log):
$$
  \dim C_9^-=933,\quad \operatorname{rank}\partial_9=625,\quad
  \operatorname{rank}\partial_{10}=306,\quad
  \operatorname{rank}(\partial_{10},J)=308 .
$$
Here $C_j^-$ denotes the reduced unmarked chains, alternating in the two transverse slots. The last rank includes images of two marked cycles. We use test prime $251$.

## Translating to one transverse slot

Use the [two-translation reduction](../plane-witt-six/#eliminating-the-two-translations). Keep $-q,p$ as the first two arguments. Write $e_i=-p^{i+1}q$ and let $A_{v^i}$ be the horizontal Hamiltonian with derivative $v^i$. The variable $v$ denotes the polynomial argument. Positive arguments are $e_i$ or $A_{v^i}$ with $i\ge1$. Use them in that order, then the unmarked slots zero and one, then the mark if present. Encode $p^a q^{c+2}/((c+1)(c+2))$ by $x^a y^c$. Take the differences $x,y$ of slot one from slot zero, and the mark position $z$ relative to slot zero. The mark represents $p^l q^2/2$ by $z^l$.

For mark indicator $h$, number of positive arguments $U$ and number of positive horizontals $n_A$, a monomial $x^a y^c z^l$ in degree $j$ satisfies
$$
 j=4+h+U,\qquad c=16+n_A-h,\qquad
 a+l+\sum_{\rm positive}i=20+h .
$$
When $h=0$ take $l=0$. These follow from the two total exponents $17+j$. All denominators required in removing the translations are units at the test prime. The [preserving boundary](weight34.py) takes positive brackets and applies the actions
$$
 \begin{aligned}
 e_i &: x^a y^c z^l\longmapsto
 (a-(i+1)(c+2))x^{a+i}y^cz^l
       +h(l-2(i+1))x^ay^cz^{l+i},\\
 A_{v^i} &:x^a y^c z^l\longmapsto c x^{a+i}y^{c-1}z^l .
 \end{aligned}
$$
Use deletion sign $(-1)^i$ for zero-based position $i$, and bracket sign $(-1)^{i+j+1}$ with the output first for $i<j$.

To restore the old reference at $(X,Y)$ replace the positive arguments by
$$
 e_i\longmapsto W_{(v-X)^{i+1}}+(i+1)Y A_{(v-X)^i},
 \qquad A_{v^i}\longmapsto A_{(v-X)^i},
 \qquad W_f=-f(p)q.
$$
Keep only positive arguments. In the [code](weight34.py) the function `shift` expands this substitution, with positive tokens for $e_i$ and negative tokens for $A_{v^i}$. Swapping the unmarked slots replaces $(x,y,z)$ by $(-x,-y,z-x)$ and uses the same substitution with $(X,Y)=(x,y)$. This involution is triangular by the number of positive Witt arguments and then the $x$ exponent, with diagonal $(-1)^{a+c}$. Subtracting the swap from each monomial with odd $a+c$ gives a basis of the alternating summand. There are $933$ such monomials in degree nine and $351$ in degree ten.

## Source cycles

In the marked chains keep at least four tails with horizontal derivatives $v(v-x)v^r$, $r\ge0$. This is a subcomplex by the [tail identity](../plane-witt.md#the-preserving-differential). In degree nine there are only four tails. For strictly increasing integers $k_i=r_i+2$ with sum at most $21$, the number of allocations of $a+l$ is $22-\sum_i k_i$. Summing over the four tail indices gives $109$. We may start in the ordered complex before alternating.

Degree ten allows five tails, or four and one of $A_v,e_1,\ldots,e_7$. The [elimination](weight34.py) uses this order, then lexicographic order of the increasing $k_i$, then increasing $a$. Each column expands the factors $v^{k_i}-xv^{k_i-1}$ before taking the boundary. This boundary has rank $109$, the full preceding dimension. Thus the cycles obtained by column reduction lift over the localization at $251$: solve the boundary equations with an invertible $109$-column minor, lifting the other coordinates freely. We take the cycles at zero-based column numbers $178,182$, and subtract their swaps. The resulting alternating cycles have $420$ and $387$ terms.

## Transverse brackets

For an alternating marked cycle take its full transverse boundary, alternate the two outputs, and project the first output slot to position zero. The projection computes the [map on homology](../plane-witt-six/#the-full-marked-map). The following details specify all coefficients in `J`. In every term put the inserted positive Witt field first, then sort with the exterior sign. Drop fields of index below one.

First keep slot zero as reference.

* A positive horizontal of exponent $r$ in position $i$ against the mark gives $(-1)^{i+U}e_{l+r-1}$, deleting the horizontal and the mark and retaining $x^a y^c$.
* Fusing slot one with the mark gives $x^{a+l-1}y^{c+1}$ with coefficient
$$
 (-1)^{U+1}\frac{c+3}{c+1}\left(a-\frac{c+2}{2}l\right).
$$
The multiplicity two for the two unmarked choices cancels the factor $1/2$ of output alternation. A fused slot has positive vertical power and cannot itself be the projected reference. A horizontal bracket with the other unmarked slot would require $c=0$, which is absent here.

For terms with the mark as the new reference put the old positions at $(X,Y)$ and $(X',Y')$. Take a term of `shift` with factor $f X^kY^b$. The transverse factor becomes
$$
                  (X'-X)^a(Y'-Y)^c(-X)^l .
$$
For the bracket with a horizontal at position $i$ of exponent $r$ after shifting, set $Y'=0$ and select $(X')^j$ from the first factor. The inserted field is $e_{r+j-1}$. Its coefficient on $x^{k+l+a-j}y^{c+b}$ is
$$
                   f(-1)^{c+l+i+U+a-j}\binom aj .
$$
Here the mark replaces the bracketed slot and the remaining unmarked position supplies $x,y$.

Finally fuse slots zero and one. For $0\le i\le c$ use the weight
$$
 w_i=(-1)^i\binom ci
     \frac{(c+b+2)(c+b+3)}{(i+b+1)(c-i+1)},\qquad
 S=\sum_{i=0}^c\frac{w_i}{i+b+2},\qquad
 S'=\sum_{i=0}^c\frac{w_i}{c-i+2}.
$$
These are the two [monomial bracket coefficients](../plane-witt-six/#the-full-marked-map) after the vertical expansion. The first slot has vertical power $i+b$ because a shifted positive field can contribute an extra $Y$. Differentiate $(X'-X)^a X^{k+l}$ before setting $X'=X$. The coefficient on $x^{k+l+a-1}y^{c+b+1}$ is
$$
 \frac{f}{2}(-1)^{l+U+1}
 \begin{cases}
 (k+l)S&a=0,\\
 -(S+S')&a=1,\\
 0&a\ge2 .
 \end{cases}
$$
The factor $1/2$ comes from normalized output alternation with only one unmarked pair.

Both images have zero full preserving boundary. Subtract the swap once more on the reduced output to take representatives in the alternating chain complex. On alternating homology this just doubles the classes. The columns increase the incoming rank by two. The lifted marked cycles, the unmarked boundaries and the outgoing minors therefore give the same lower ranks over the rationals. Since $625+308=933$, the marked images exhaust unmarked homology in degree nine. Dually the first transverse differential is injective.
