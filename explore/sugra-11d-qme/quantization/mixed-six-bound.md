# Six exterior letters above a finite order

For the restriction of **every global class** in ordinary degree $T+12$ and principal weight $5T$ with support on $F_0=0$, put $T=2k-3$. On the regular mixed frame the component with six scalar exterior letters vanishes in the following ranges.
$$
\begin{array}{c|ccc}
\text{frame degree }h&0&12&16\\\hline
\text{order }k&\ge29&\ge26&\ge25
\end{array}
$$
The [two-position calculation](mixed-six-split.md) lowers these thresholds to $23,20,19$. These are the three possible frame degrees by the [weight congruence](mixed-low.md). The proof uses no assumption on a solved prefix.

## Removing two translations

Use the [absolute scalar complex](mixed-three-square.md#an-absolute-scalar-complex-with-one-supported-coefficient) $C$ before the last translation residue, with torus letter retained, $f=Y_{0,1}$ and $L=C[f^{-1}]/C$. For $c=1+h/2$ we need
$$
 H^7(L)=0,\qquad S=5T,\quad P=0,\quad e+n=4T+2c .
$$
Here $n$ counts exterior letters in this presentation, $e$ denotes excess before the shift, and taking the last residue adds one exterior letter to the count in mixed coordinates. In [degree seven after inverting $f$](mixed-three-square.md#inverting-the-last-constant) the two absolute plane degrees are six and seven at weight $2T$. Both vanish by the [low-degree calculation](planar-six.md) and the [degree-seven calculation](origin/plane-seven.md). It suffices to prove $H^8(C)=0$.

At $n=8$ let $L_Y$ count commuting letters, $b$ count $D$ letters, $V$ be the total of all first indices and $m,W$ the sums of second indices on exterior and commuting letters respectively. The [scalar weights](quadratic/regular/pairs.md#weight-bounds-and-filtrations) give
$$
 V=8+c-b,\qquad W=T-c+b,\qquad m=L_Y+(T+c)/2 .
$$
In all three ranges $W>1$. Filter by $L_Y$ and apply the [two-translation quotient](mixed-unary.md#removing-both-translations-on-ordinary-cochains). In the representatives independent of the last commuting argument's two frequencies, $L_Y=1$ would require $W=1$. Hence
$$
      m\ge k+(1+c)/2\ge30 .
$$
The two extracted letters are $A_{0,0}$ and $D_{0,0}$. Of the six other slots, filter by the number outside the ideal $I^+$ of all $E_i,B_i$ with $i\ge1$. If $b_+$ counts $B$ letters inside, the frequency degree $d$ there obeys
$$
                   0\le d\le7+c-b_+\le16-b_+.
$$
It remains to show that $H^N(I^+)$ vanishes at $m\ge30$ throughout this range and $N\le6$. The argument below also covers $N\le5$ at $m\ge22$.

## Positive Witt calculation

First take the [ideal $I$](mixed-three-square.md#ordinary-scalar-cochains) which includes $B_0$ and write $b$ for its number of $B$ letters. Degree zero is empty at $m>0$. The [low-degree argument](mixed-three-square.md#one-and-two-ideal-arguments) applies through degree three since $d-m-4+b/2<0$. For $4\le N\le6$ take $d=16-b$. This suffices by [translation injectivity](mixed-fourth-count.md#translation-and-the-top-frequency-degree), since $m+N-b/2-d>0$ throughout the range.

Use the [moment calculation](mixed-positive-witt.md#a-moment-calculation-with-the-position-zero-included). Count $a$ by all $B$ letters and all $E$ letters with $z$ power at least two. With $r$ free roots, $s$ alternating tails, parents $p_i$ and powers $\alpha_i$, the positive Witt degree $q$ and weight parameter $D$ are
$$
\begin{aligned}
 q&=N-a-r-s,\qquad |\alpha|=16+b-N+s,\\
 D&=m+b-\binom{a+1}2-as-r-s+
     \sum_{\substack{1\le i\le a\\p_i<i}}p_i.
\end{aligned}
$$
The [replay](mixed-six-bound.py) gives every nonroot one power and distributes the rest among the roots of the nonroots, including the zero position. Only the sum at a root enters its $g'$ coefficient. This removes repeated assignments without dropping a position action.

For no positions use the two Goncharova weights. For at least four pure alternating tails in degree zero use the [Vandermonde argument](origin/plane-seven.md#alternating-tails). For the remaining cases except $q=4$ use the [polynomial minors](mixed-positive-witt.md#uniform-witt-rank-certificates). In the cases $q+$ number of positions equal to five and in the mixed four-position degree-zero case, the positions after the first are alternating tails. The code takes their alternating quotient by dropping repeated exponents and sorting the others with sign. For the recursive bound on that suffix, vanishing on ordered positions suffices by averaging. For the three alternating tails in degree zero use the sharper Vandermonde bound three. The sample for choosing minors is $D=89$ modulo $1009$. Exact determinants and their forward differences give all integer zeros before the range of constant sign. Test any such zero again at the same cutoff, then on the full complex if necessary. In the three alternating cases of degrees $3,2,1$ the cutoffs are $29,23,17$ and the respective middle dimensions split as
$$
                 33=21+12,\qquad 162=109+53,\qquad 225=147+78 .
$$

### The one-position map at positive Witt degree four

The sole action needed here is $L_j x^v=(v+j+3)x^{v+j}$ for $L_j=x^{j+1}\partial_x$ acting with the indicated density term. In degree four the two free generators have weights $22,26$. The transferred map from $22$ to $15$ has coefficient
$$
 \frac{(D-12)(D-9)(D-4)(D-2)(D+1)(D+2)(D+3)}{428400}.
$$
The code checks this polynomial of degree at most seven at eight points. This gives rank at least one throughout $D\ge22$.

To produce an incoming column use the same [bracket contraction](origin/plane-witt.md#translation-and-the-small-witt-calculation) with coefficients in the universal enveloping algebra of the positive Witt algebra, acting on itself by left multiplication. The Chevalley–Eilenberg resolution with these coefficients is exact in positive degrees. Its transfer is a complex of free right modules, since all action terms are left multiplications. It is finite at each weight. Thus any kernel vector in its degree four is a boundary, which remains a boundary after applying the operators to a vector in any left module.

In weight $35$ concatenate the two degree-four generators with ordered Poincaré–Birkhoff–Witt words of weights $13,9$. There are $101+30=131$ columns. Reduce the outgoing map by $L_iL_j=L_jL_i+(j-i)L_{i+j}$ when $i>j$. Rational elimination gives rank $130$. Apply the resulting relation to $x^{D-35}$. In the weight-$26$ component it gives a polynomial of degree at most nine with value $66163548/165383$ at $D=35$, with all successive forward differences nonnegative there. Hence an incoming boundary is nonzero for all $D\ge35$. This leaves only $26\le D\le34$.

### What remains after the position calculation

The numbers below count the position actions, their assignments with $b,D-m,a,s$ included, and the remaining pairs $(m,b)$ at $m\ge22$.
$$
\begin{array}{c|rrr}
 N&\text{actions}&\text{assignments}&\text{pairs}\\\hline
 4&105&243&0\\
 5&386&1242&7\\
 6&1364&5345&39
\end{array}
$$
In degree five only $a=1$ remains. In degree six only $a=1,2$ remain, and $a=2$ requires $b\le2$ and $m\le29-b$. These are bounds on the preserving groups in the filtration by $a$.

## Marking the one quotient argument

We show that in all pairs just listed the restriction of cohomology to chains with $a\le1$ is zero. In a complex of chains fix $d-N=16-b-N$ across adjacent degrees. At most one quotient argument forces exactly one, of species $E$ when $b=0$ or $B$ when $b=1$. Write this argument first, with a mark. Call it $X$ and write $U$ for the wedge of the other $E$ arguments. The $z$ power of $X$ is determined by
$$
 v_X=16-b-N+1+C(U),\qquad
 C(U)=\sum_{u\in U}(1-v_u),
$$
where $v_u$ is the $z$ power in an argument of $U$. The marked complex with every $v_u\le1$ is exactly the subcomplex with $a\le1$. Brackets with $X$ keep the mark on the result. The exterior product that forgets the mark is a chain map for this differential, equivalently the differential for the $E$ algebra acting on the module of marked fields.

Enlarge this marked complex by allowing
$$
           \sum_{u\in U}\max(v_u-1,0)\le M .
$$
Take $M=1$ if $m-(1-b)\ge32$, and $M=5$ otherwise. Every nonzero bracket of unmarked fields replaces powers $v,w$ by $v+w-1$, preserving this inequality. A bracket with the mark deletes one unmarked field. In particular $v_X\ge5$ throughout. In the enlarged complex the mark distinguishes one argument even when other fields have power at least two.

Remove the unmarked field $E_1(1)$ of index one and power zero. In the boundary of a word containing it, project onto words without it. Up to the common exterior sign one gets its action on $X$ and all other unmarked fields. On $X$ of index $i$ the action is $2v_X$ times the field of index $i+1$ and power $v_X-1$. Its action on the other arguments leaves the marked index unchanged. Thus this projected map is injective by the largest marked index. Quotient by the subspace containing the removed field and its boundaries, a contractible subcomplex.

The resulting basis has no such unmarked field and the marked index equals its minimum $1-b$. In fact any larger marked index can be eliminated by the relation just described with the mark one index lower and one power higher. This preimage is always allowed and every other term lowers the marked index by one while increasing $C(U)$ by one. No relation at minimal index is left by triangularity.

Filter the quotient by $C(U)$ from above, meaning the subspaces with $C(U)$ at least a given integer. A bracket of unmarked fields preserves $C(U)$ and cannot produce $E_1(1)$. A bracket of the mark with an $E_i$ of power $v$ changes $C(U)$ by $v-1$ before reduction and adds $i$ more units when the marked index is reduced back to its minimum. Since $(i,v)\ne(1,0)$ this strictly increases $C(U)$. Consequently the projection of the original subcomplex lands in $C(U)\ge0$, and the preserving differential there is the ordinary unmarked boundary on the $E$ fields excluding $E_1(1)$.

At its middle degree this boundary has $N-1$ slots, index sum $m-(1-b)$ and total $z$ power $N-1-C(U)$ between zero and $N-1$. The [finite calculation](mixed-six-bound.cpp) includes the same cap $M$ on all three chain groups. On inputs $E_i(z^v),E_j(z^w)$ the bracket coefficient is $(i+1)w-(j+1)v$. Use alternating signs and the projection away from independently mapped outgoing columns as in [the four-letter calculation](mixed-fourth-count.md#detecting-the-remaining-classes). In all $122$ tests the two ranks modulo $251$ sum to the entire middle dimension. For instance at index $40$ and power five this reads $10730=3583+7147$. The rational homology vanishes since consecutive boundaries compose to zero. The finite filtration proves vanishing in the subcomplex with $C(U)\ge0$. Hence every cycle with $a\le1$ becomes a boundary in the enlarged marked complex, and forgetting the mark makes it a boundary in the full ideal.

## Return to the supported group

When no $a\ge2$ preserving groups remain in degree $N$, restriction to $a\le1$ detects degree-$N$ cohomology by the [filtration argument](mixed-fourth-count.md#detecting-the-remaining-classes). This proves the required vanishing on $I$ for $N\le6$ at $m\ge30$, and for $N\le5$ at $m\ge22$, through $d=16-b$. The [induction deleting $B_0$](mixed-unary.md#the-remaining-four-slots) gives the same bounds on $I^+$. Indeed the extension error with $j\ge1$ slots of type $B_0$ has ideal degree at most $N$ and ideal frequency degree at most $d+1\le16-(b-j)$. The two-translation quotient now proves $H^8(C)=0$ in the stated ranges. The support sequence and the last residue give the assertion.

Run `python3 -IB mixed-six-bound.py | cmp - mixed-six-bound.log` with a C++20 compiler.
