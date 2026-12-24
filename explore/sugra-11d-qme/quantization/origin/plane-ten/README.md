# Plane degree ten at every weight at least 68

For the formal Hamiltonians $L$ on the plane, including translations and modulo constants, use polynomial degree minus two as weight. Write $E=-pq$. Then
$$
 H^{10}(L,E)_w=H^{10}(L,\mathfrak{sl}_2)_w=H^{10}(L)_w=0
 \qquad(w\ge68).
$$
The [Cartan comparison](../plane-witt.md) gives the relative implication. For the absolute assertion the other possible row uses [relative degree seven](../plane-seven.md), zero at these weights. Odd weights have no Cartan-invariant cochains by parity.

The [remaining finite calculation](../plane-ten-middle/) extends this vanishing to every weight at least 46.

## The coefficient systems

Put $w=2T$ and take $T\ge34$. Use the [position calculation](../plane-witt.md) with $m$ transverse inputs, $b$ blocks and $s$ horizontal tails. As in [degree nine](../plane-nine/), at $m\le4$ take the [alternating transverse blocks](../plane-witt-blocks.md), with $d$ the sum of their internal position degrees. At larger $m$ the ordered calculation suffices, with $d$ the number of canceled pairs. The moment degree is $T+s$. Write $q$ for positive Witt degree after translation and $D-k$ for polynomial degree at Witt weight $k$. Then
$$
 q=9-m-b-s,\qquad D=T+1-b+2m-\binom m2-ms+d .
$$
Thus $2\le m\le8$ and $1\le b<m$. For $m=2$ and for one pair with singletons or two pairs at $m=3,4$ the moment degree must be even.

Choose a center among the blocks. Let $a_i$ be the coefficient of $f'$ in the position action and $c_{il}$ the subtracted divided difference coefficient. Put $A_i=1-a_i$ and $B_i=\sum_{l\ne i} c_{il}$, including the center in the sum. The field $e_j=t^{j+1}\partial_t$ for $j\ge1$ acts on exponent $h$ of variable $y_i$ by
$$
 y_i^h\longmapsto (h+(j+1)A_i+B_i)y_i^{h+j}
$$
and each pair of noncentral variables contributes multiplication by $c_{il}\sum_{v=1}^{j-1}y_i^v y_l^{j-v}$. A tail has slope one and shift $m$. A singleton has slope $-1$. For an ordinary ordered block of size $n$, one has $a_i\ge 2n-\binom n2+n-1$ by the positive degrees on nonroots.

## Positive Witt degree five and six

Here are details of the [rational construction](pbw.py). Use the Chevalley–Eilenberg resolution of the trivial right module over the enveloping algebra of the positive Witt algebra. The action differential removes the $i$th letter with sign $(-1)^i$ in zero-based order and multiplies the right-module coefficient on the left by that letter. With the bracket sign in [the transfer](../plane-witt.md#translation-and-the-small-witt-calculation), this gives precisely the quoted bracket elimination after tensoring with a left module. Cancel the bracket pivots first. The cancellation is finite in each weight since every action term lowers bracket weight. Its result is a free resolution, minimal since entries have positive weight. By [Goncharova's theorem](../plane-seven.md#position-systems-at-large-weights), the generating weights through degree six are
$$
 0,\quad 1,2,\quad 5,7,\quad 12,15,\quad 22,26,\quad 35,40,\quad 51,57.
$$
Use the transferred columns through degree four. To obtain the degree-five generators solve the syzygy in the row landing at 15. The other row vanishes automatically. Indeed the composition with degree three is zero and the $12\to7$ entry is nonzero. The enveloping algebra is a domain by its PBW filtration.

For the two target weights $l,r$, write $u,v$ for the entries of this one row. Clear content and denominators separately to get integral polynomials $a,b$. At source weight $k$ solve $aX+bY=0$ and restore the two scalings. In increasing PBW order the pure power of $e_1$ has coefficient one in $a$. Thus $a$ times the monomials of weight $k-l$ eliminates all corresponding leading words, with unit pivots. Every commutation term strictly decreases word length and the number of leading ones cannot increase. The [replay](pbw.log) checks the full residual equation after back substitution.
$$
\begin{array}{c|r|rrr}
 k&(l,r)&\text{leading columns}&\text{residual columns}&\text{residual rank}\\ \hline
 35&(22,26)&101&30&29\\
 40&(22,26)&385&128&127\\
 51&(35,40)&231&56&55
\end{array}
$$
At weight 35 any nonzero solution generates. Its entry at 26 has nonzero coefficient on $e_1^9$. At 40 exclude words beginning with nine ones in the second component. The excluded coordinates restrict to a triangular isomorphism on the seven right multiples of the weight-35 column by weight-five monomials. Indeed the pure power gives the diagonal, and every other term has fewer initial ones. The solution is therefore a generator modulo those multiples. At 51 use the two entries landing at 26. The other row again vanishes by the nonzero $22\to15$ entry. No lower degree-six generator exists. One such column suffices.

For a single variable set $A=A_1$, $N=D+B_1$, $g=2A+N-1$. An entry $k\to l$ is a polynomial in $N$ of degree at most $k-l$, by applying the word to starting exponent $D-k$. The replay checks these factorizations by exact interpolation.
$$
\begin{array}{c|r|r|l}
 k\to l&A&\text{leading coefficient}&\text{roots}\\ \hline
35\to26&1&3476088&-1,0,1,4,6,11,14,21,25\\
35\to26&-1&3476088&1,2,3,6,8,13,16,27,41\\
51\to40&1&1&-1,0,1,4,6,11,14,21,25,34,39
\end{array}
$$
At one noncentral variable and positive $q$, a nonzero outgoing and incoming entry exhaust both middle slots. Use also the [lower entries](../plane-nine/#one-variable). At $A=1$ and $q=1,2,3,4,5$ it suffices that $D\ge 8,12,22,35,51$ respectively. At $A=-1$ the one-variable cases here are a singleton with $m=3,4,5$. At $m=3$ one has $q=4$, $D=T+2$ and $N=T+4$ even, so $N\ge38$ misses 41. At $m=4$ one has $q=3$ and $N>27$. At $m=5$ one has $q=2$ and $N>16$.

For two ordinary blocks without tails choose $a_0\ge a_1$, giving $g=a_0-a_1\ge0$. At $m=4$ with two pairs, or at $m=5$ with both blocks nonsingletons, one has $A\le-3$. For each of the degree-three and degree-four matrices the [four entries](variable.py) have no common integral zero for $g\ge0$, $A\le-2$. This follows by the elimination test below, with possible slopes only $-1,0,1$. Both source weights are available when used. The degree-two matrix has rank one for $g\ge0$, $A\le-1$, $N>0$ by [the two factors](../plane-nine/#one-variable).

## Several noncentral variables

Write $x$ for the first variable. Use the subcomplex where the exponent of $x$ is at least $D-K$. In the quotient filter by that exponent. At exponent $l<D-K$ the other variables retain their shifts and cross terms, with parameter $D-l>K$. This is the [same induction and minor test](../plane-nine/#polynomial-minors-with-more-variables) as in degree nine. Retain alternation in the remaining tails after distinguishing one of them. Exactness implies exactness in the full alternating summand. At $q=0$ with tails only use the [Vandermonde calculation](../plane-seven.md#alternating-tails), which requires $D=\binom s2$ for a nonzero class.

The [fixed tests](fixed.log) use the following $(K,D_0)$ in order of increasing $s$. They certify vanishing for $D\ge D_0$. A singleton is distinguished when present. For the last three rows take the larger indicated $D_0$ uniformly in all listed shifts.
$$
\begin{array}{c|c|c|l}
m&\text{blocks}&s&(K,D_0)\\ \hline
2&2&2,3,4,5&(44,44),(37,37),(30,30),(23,23)\\
3&3&2,3,4&(29,29),(23,23),(17,17)\\
3&2+1&1,2,3,4&(29,33),(23,26),(17,19),(11,12)\\
4&4&2,3&(17,17),(12,12)\\
4&3+1&1,2,3&(17,19),(12,13),(7,7)\\
4&2+1+1&0,1,2&(17,19),(11,13),(9,9)\\
5&5&2&(8,8)\\
5&4+1&1,2&(8,11),(4,6)\\
5&3+1+1&0,1&(9,11),(7,7)\\
5&2+1+1+1&0&(7,7)
\end{array}
$$
At $m=5$ a singleton has cross coefficient from one to the size of each other block, since the root pair cannot be canceled. The cross coefficient between two singletons or a singleton and a tail is one. The [replay](fixed.py) uses all possible singleton shifts. With multiple singletons keep the full ordered space. After removing the distinguished variable at $q=0$ with two remaining variables including a singleton, use the [quadratic recurrence](../plane-nine/#two-variable-coinvariants). Its quadratic coefficient is strictly negative here by the displayed shifts and $D-l>7$. With one singleton and two remaining tails in the $m=4$ quotient, the shift of the singleton is five. The corresponding $q=0$ row for $3+1$ already applies. Other quotients use pure tails from degree nine or one variable as above. For one singleton with one tail at $m=4$, the $q=1$ row from degree nine applies at the same shifts.

To check each minor set $u=k+|\beta|$, where $\beta$ lists exponents other than that of $x$. The exponent of $x$ is $D-u$. An entry from $u$ to $v$ has degree at most $u-v$ in $D$ and vanishes for $v>u$. The replay selects minors at $D=70$ modulo $1009$, eliminates constant pivots with $u=v$, then evaluates the reduced determinants over the integers. The degree bound is the sum of $u$ over selected columns minus the corresponding row sum. Initial forward differences through this bound at $D_0$ all have the weak sign of the nonzero first value. This gives nonvanishing by the Newton expansion. For instance, in the four-tail case at $m=2$ the two ranks are at least $565$ and $251$ on an $816$-dimensional middle space.

For $m\ge6$ only $q\le2$ occurs. With one position $D\ge T+2m-\binom m2$ is above both possible weights. With one tail alone at $m=6$ or one noncentral block alone at $m=6$, degree one is exact by the preceding one-variable tests. Every remaining case has $q=0$. Pure tails have $D>\binom s2$. One ordinary variable has a surjective degree-one boundary by the two coefficients differing by $A-1$. For two variables with at least one ordinary block use the same quadratic recurrence, now with quadratic coefficient $-a_0<0$. The largest block in these two-variable cases has size five and $D\ge T-10$.

## Variable block coefficients

At $m=4$ with two pairs use the lesser pair degree $j$ on $x$, so $A=-2-j\le-4$, $B_1=4+2s$, $g=T-2s-2j\ge-3s$. Each tail has cross coefficient two with $x$. The [symbolic test](variable.log) uses $K=18,13,8$ at $s=1,2,3$ respectively. The quotient has only tails, with shifts four. The respective outgoing ranks on the subcomplex are $16,49,0$. For $s=1$ the recurrence gives rank 19 onto degree zero, and the degree-one argument in [degree nine](../plane-nine/#two-pairs-with-tails) applies first at $K=10$, then up to 18 by the one-variable quotient. This gives $35-19=16$ from degree two. For $s=2$ use the same reference at $K=6$ for degree zero and extend to 13 by the alternating-tail quotient, giving rank 49. The incoming constant pivots have ranks $7,26,15$ and the further ranks required are $3,3,1$.

At $m=5$ with sizes $3,2$, choose $a_0\ge a_1$ and write $f=2$ or $3$ for the size at $x$. Thus $A\le-1-f$, and $g=a_0-a_1-(6-f)s\ge-(6-f)s$. Use $K=10,6$ at $s=1,2$. The cross coefficient with each tail is $f$. At sizes $2,2,1$ use the greater pair coefficient at the center, the other at $x$ and the singleton last before any tail. Let $f,y$ be the cross coefficients of the singleton with $x$ and the center respectively, each one or two. Then $A\le-3$ and $g=a_0-a_1+1-y-4s$. Use $K=12,7$ at $s=0,1$. Here the quotient at $s=1$ consists of the singleton and a tail, so the quadratic recurrence applies with strictly negative quadratic coefficient. The other quotients are pure tails or one singleton at $q=1$. In these $m=5$ tests the outgoing rank at degree one is the full degree-zero dimension by the recurrence.

For clarity, here is the [exact elimination](variable.py). Use $A,g$ as variables and replace $D$ by $g-2A-B_1+1$. The shift $B_1$ cancels. In the incoming matrix remove all constant pivots at equal $u$. If the remaining rank needed is $h$, the residual matrix has rank at most $h$ over $\mathbb Q(A,g)$. Indeed the outgoing rank used in the subtraction is also attained at one sample and the composition vanishes identically. The latter identity holds for arbitrary first slope and every integral $D\ge K$ by the same Witt action.

The matrix of $h$-row, $h$-column minors therefore has rank one over the fraction field by exterior powers. Choose one nonzero anchor minor and several minors with the same columns, and likewise with the same rows. Divide each list by its polynomial gcd. The product of the two gcds is the anchor up to a nonzero scalar, as checked in every case. Thus the minors with the crossed choices are products of the two normalized lists up to nonzero scalars, as polynomial identities valid also where the anchor vanishes.

For each normalized list a simultaneous zero forces $g$ to annul the gcd of the resultants in $A$ of the first polynomial with the others. The replay takes the integral roots above the indicated lower bound, then the integral roots of the common gcd in $A$ at each such $g$. The two last columns of the transcript contain all slopes left by this test. They miss the allowed range in every case. Selection by specialization does not enter the nonvanishing proof.

## Remaining positions

At one block with no tails only $D=q(3q\pm1)/2$ can contribute. At $m=2$ this leaves $T=48,54$. At $m=3$ only $D=40$ remains, at $T=36,37$. At $m\ge4$ the lower bound exceeds the last weight. For a single tail at $m=2$ only odd $T$ occur. From $D=35$ through $39$ the sole degree-five slot has nonzero outgoing entry. From $D=51$ on, both adjacent ranks are positive. The remaining $D$ are the even integers from 40 to 50. At $m=3$ with one tail only $T=34,D=34$ is left.

Thus the following table lists every term still requiring detection, including all shortfalls in the fixed tests. They all have one block.
$$
\begin{array}{cc|l|r}
m&s&T&q\\ \hline
2&0&48,54&6\\
2&1&39,41,43,45,47,49&5\\
2&2&34,36,38,40,42,44&4\\
2&3&35,37,39&3\\
2&4&34&2\\
3&0&36,37&5\\
3&1&34&4
\end{array}
$$
For $T=34$ all three terms are already detected by the [degree-ten incoming calculation](../plane-witt-64-68/#incoming-classes). The $m=2$ term at $T=36$ is detected in [the next calculation](../plane-witt-72-76/#marked-detection-and-incoming-sources). The [Euler contraction](cap.md) below proves detection in the other seventeen cases. This kills the entire degree-ten row by the first transverse differential.

Run the four checks with Python, SymPy and a C++20 compiler.
```sh
python3 -IB pbw.py | cmp - pbw.log
python3 -IB fixed.py | cmp - fixed.log
python3 -IB variable.py | cmp - variable.log
python3 -IB cap.py | cmp - cap.log
```
