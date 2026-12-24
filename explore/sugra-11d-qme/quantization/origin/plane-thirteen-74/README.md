# Plane degree thirteen at weight seventy-four

For formal Hamiltonians $L$ on $p,q$ modulo constants, with translations included, give degree $i$ weight $i-2$ and put $E=-pq$. In [the transverse filtration](../plane-witt.md) write $C_m$ for the layer with $m$ arguments of $q$-degree at least two. Then
$$
 H^{13}(C_m)_{74}=0\quad(m\notin\{4,5,6\}),
 \qquad \dim H^{13}(C_4)_{74}\le166 .
$$
The bound at $m=4$ splits as $53,49,57,7$ at $s=3,4,5,6$ horizontal tails. At $m=6$ the ordered position terms with four or five blocks vanish as well. The conclusion concerns possible contributions, including cancellations still to be taken. The quadratics-relative group injects into the Cartan-relative group. The only other possible row for absolute degree thirteen uses [degree ten](../plane-ten/), zero at weight seventy-four.

## Position calculation

Write $b$ for the number of independent positions. The [moment quotient](../plane-witt-blocks.md) has $u$ degree $e=37+s$. The positive Witt degree and coefficient parameter are
$$
 q_0=12-m-b-s,\qquad D=38-b+2m-\binom m2-ms+d.
$$
Here $d$ counts canceled pairs in ordered positions or internal centered degree in the moment calculation. Only $2\le m\le11$ and $1\le b<m$ occur. At Witt weight $k$ the dual polynomial degree is $D-k$. The minimum is $\binom s2$ by tail alternation. With no positive Witt letters and only tails one needs $D=\binom s2$ by [the alternating calculation](../plane-seven.md#alternating-tails).

[The layer replay](layers.py) uses the [rational resolution](../plane-ten/) through degree five since $D<51$. It computes ranks modulo 251 using the [degree-eleven rank driver](../plane-eleven/ranks.cpp), with the same integer bounds. At $m\le4$ take the alternating blocks and their multiplicities. Of 57 systems with a middle slot, only those in the [first table](layers.log) have residual bounds.

For $m\ge7$ a single position has $0\le d\le\binom{m-1}{2}$. The only one-position exceptions to the ranks have bound one per copy.
$$
\begin{array}{cc|cc|c}
m&s&q_0&e&d\\\hline
7&2&2&39&0\\
7&3&1&40&0,1,2\\
7&4&0&41&4\\
8&3&0&40&2\\
9&2&0&39&0
\end{array}
$$
We treat these five rows by [restriction to the actual collision](#the-collision-submodule). In the other rows the ordered [position filtration](../plane-witt.md#separating-the-positions) suffices. For $m=7,s=2,3$ one must also check the quotient by the collision submodule, as done [below](#away-from-the-collision). This avoids mixing multiplicities from different filtrations.

### Ordered positions

Keep the notation of [degree eleven](../plane-eleven/). At a noncentral variable $i$ let $a_i$ be its derivative coefficient, $A_i=1-a_i$ its dual slope and $B_i=\sum_{j\ne i}c_{ij}$ its shift from the divided differences, including those to the center. For $m=7,8$ the following cutoffs $K$ suffice, listed in order of $s$ starting at zero. A dash uses the entire system. The last two rows give the additional $m=6$ checks.
$$
\begin{array}{c|c|l}
m&b&K\\\hline
7&2&-,19\\
7&3&23,14\\
7&4&14,9\\
7&5&9\\
8&2&-,11,7\\
8&3&12,7\\
8&4&7\\
6&4&26,17,11\\
6&5&17,11
\end{array}
$$
In each test keep the subcomplex in which the first noncentral exponent is at least $D-K$. This adds $D-K$ to its shift to the center and replaces $D$ by $K$. At smaller exponent $l$ take the associated quotient with this variable deleted and $D'=D-l>K$. The other shifts stay unchanged. The [transcript](layers.log) gives each recursive cutoff, number of systems before clipping and number after identifying equal clipped systems. The terminal quotients are checked directly or by the following elementary tests.

With one variable of slope $A\le-1$ or $A=1$ at $q_0=1$ and $D\ge8$, put $N=D+B>8$ and $g=2A+N-1$. The outgoing map has rank one. To lose the incoming rank requires [two zeros](../plane-nine/#one-variable)
$$
 U=g^2-3g+6A-4=0,\quad(g-1)V=0,\quad V-U=(A-2)g+4A-2.
$$
At $A=1,-1$ the first polynomial is $N(N-1),(N-1)(N-8)$ respectively. For $A\le-2$ the value $g=1$ fails. Otherwise $g=-4-6/(A-2)$ leaves only the integral possibility $A=-4,g=-3$, with $U=-10$. At $q_0=0$ one ordinary variable is exhausted by the first two fields since their coefficients differ by $A-1$.

For two variables at $q_0=0$, $D\ge7$, use the [degree-nine recurrence](../plane-nine/#two-variable-coinvariants). Take an ordinary variable first, with slope $A\ne1$, second slope $C$ and mutual shift $F$. If the quadratic coefficient vanishes then
$$
 X+Y=A+C+F-1=2F-D-1-B_1-B_2\le-D-1 .
$$
Hence $P(X)=(A-1)(X+Y)(X+Y+1)\ne0$, and the consecutive-zero proof still applies. When both variables are tails use alternation. For $m=9$ the ordered multiblock cases are precisely $(b,s)=(2,0),(2,1),(3,0)$, with $D\ge18,9,17$. For $m=10$ only $(2,0)$ occurs with $D\ge11$. Take a largest block at the center. Each remaining size $n\le5$ has $a_i\ge3n-1-\binom n2\ge2$. Thus the elementary tests finish these cases.

## The collision submodule

At fixed $m,s$ write $M$ for the $u$-degree $e$ part of
$$
 R_m=\mathbb C[x_i,u_i:1\le i\le m]/
 \left(\sum_i u_i x_i^j:0\le j<m\right).
$$
Let $T\subset M$ be the elements killed by a power of the ideal of all position differences. The center is a free variable. At centered degree $d$ the invariants of $M$ have the [cycle-index dimension](../plane-witt-blocks.md#the-symmetric-moment-quotient), and $T$ vanishes above $\binom{m-1}2$ by the ordered filtration. Permuting transverse labels acts by invariants after the Čech orientation sign.

For a module of positions write $G^k$ for its cohomology with the $s$ alternating tails and the Witt differential relative to $E$, measured from the single-position Čech and translation degrees. Thus $k=11-m-s$ here and a free system with $b$ centers uses $q_0=k+1-b$. The functors have long exact sequences by the Čech complexes and the Euler grading. Taking the center Čech variable first, then translation as in [the position calculation](../plane-witt.md#translation-and-the-small-witt-calculation), leaves the centered Čech complex and the positive Witt differential. Both have nonnegative degree. In particular $G^0$ only sees the submodule killed by powers of all centered coordinates. The same argument applies to all homogeneous translation-stable ideals used below. They are polynomial extensions from centered coordinates, by taking successive translation derivatives in characteristic zero.

For a collision submodule filter by increasing minimum centered degree. On each associated piece the only positive Witt action is that on the tails, with parameter $D=37+2m-\binom m2-ms+d$. Changing the translation center by an internal difference does not change the leading coefficient in this filtration. We can therefore test leading coefficients in the centered invariant ring. At $k=0$ no positive-Witt primitive occurs.

Every section in $T$ restricts to zero in the product moment quotient for **every** proper split into two nonempty parts. Indeed each block separately satisfies the moment equations. The difference between the two independent centers acts injectively in their tensor product. Equivalently one can localize at distinct block centers, where the moment equations separate. Both arguments retain the nilpotents.

At $d=0$ this forces divisibility, on $\sum_i u_i=0$, by every subset sum $u_A=\sum_{i\in A}u_i$ for nonempty proper $A$. Up to complements these are $2^{m-1}-1$ distinct linear factors. Their product has degree exceeding $e$ in both degree-zero tests.

### Eight labels

At $m=8,d=2,e=40$ let $F$ be the quadratic section, $Q=\sum_i u_i x_i^2$ and $\delta_{ij}$ the position vector with entries $u_j,-u_i$ at $i,j$ and zero elsewhere. Set
$$
 E_{ij}=\frac{F(\delta_{ij})}{u_i u_j(u_i+u_j)}.
$$
The denominator is $Q(\delta_{ij})$. For distinct $i,j,k$, reduce modulo $u_A$ for any nonempty $A$ disjoint from these three labels. In the split quotient the quadratic relation on the block containing $i,j,k$ is the only quadratic moment contributing on these two test vectors. Both linear moments vanish there. Thus $E_{ij}-E_{ik}$ has zero numerator modulo $u_A$ after clearing denominators.

For a fourth label $l$, clear the cyclic differences among $E_{ij},E_{ik},E_{il}$ with the common denominator
$$
 u_i u_j u_k u_l(u_i+u_j)(u_i+u_k)(u_i+u_l).
$$
The three terms have degree 46 and sum to zero. Divide out the common 15 factors from nonempty subsets of the four remaining labels $W$. The terms of degree 31 are divisible respectively by
$$
 \prod_{S\subseteq W}(u_a+u_S),\qquad a=l,j,k.
$$
Eliminate $u_i$ by the total moment. These three monic degree-16 polynomials in separate variables form a regular sequence. Its first syzygies have degree at least 32 by the Koszul complex. All three differences vanish. The vectors $\delta_{ij}$ at fixed $i$ span the linear-moment hyperplane over the rational function field in the $u$'s. The other pairs determine the cross terms by polarization. Hence $F$ is a multiple of $Q$ modulo the linear moment there. This kills its generic full-collision restriction. The other components already vanish, and the moment complete intersection has no embedded primes.

### Seven labels

The [exact restrictions](moments.py) use products of centered power sums
$$
 \sum_i (x_i-\bar x)^a u_i^j,\qquad \bar x=\tfrac17\sum_i x_i .
$$
For $a=0$ take $2\le j\le7$. For $a>0$ use $j=0,2,\ldots,6$, omitting $(1,0)$. These are actual invariant columns, so attaining the cycle-index dimension suffices without any generating-set assumption. In each split choose weights modulo 251 with zero sum in each part. Remove the last position by translation and impose the two linear moments. With a singleton also set its position to the last one before centering. The four remaining variables are reduced by all multiples of the higher moments of their respective blocks. For split sizes $1+6,2+5,3+4$ the retained dimensions are $(4,4,4)$ in degree one, $(9,9,8)$ in degree two and $(20,20,12)$ in degree four.

The [rank transcript](moments.log) gives
$$
\begin{array}{cc|r|r|r|r}
 d&e&\text{invariant dimension}&\text{split rows}&\text{compatibility rows}&\text{rank}\\\hline
1&40&2364&3012&0&2364\\
2&40&5802&6344&0&5802\\
4&41&20054&21840&450&20054
\end{array}
$$
We describe the extra test on the last line next.

## Four tails and the order-five condition

Here $m=7,s=4,k=0$, and $D=2+d$. The first possible term has $d=4$, tail exponents $(0,1,2,3)$. Use the last position as translation center, so $x_7=0$. Denote the coefficient on an increasing tail tuple $t$ by $F_t$ and extend by alternation, setting repeated entries to zero. A tuple of sum $6+h$ has $x$ degree $4+h$. Put $P_j=\sum_i x_i^j$ and
$$
 D_j=\sum_i\left(x_i^{j+1}\partial_{x_i}
                  +(j+1)x_i^j u_i\partial_{u_i}\right),
 \qquad R_1=-6P_1,\qquad R_2=-\tfrac12(7P_2+P_1^2).
$$
The coefficient of the positive field $e_j$ on a tuple of sum $6+h-j$, for $j=1,2$, requires
$$
 \sum_{\nu=1}^{4}(t_\nu+j+8)F_{t+j\epsilon_\nu}
  =(D_j+R_j)F_t
   -\mathbf1_{j=2}P_1\sum_{\nu=1}^4 F_{t+\epsilon_\nu},
$$
where $\epsilon_\nu$ increments that tail. Indeed the [moment and tail actions](../plane-witt.md#the-preserving-differential) contribute
$$
 R_j=(2j+2-4)P_j-\sum_{i<l}\sum_{r=0}^j x_i^r x_l^{j-r}.
$$
On a tail of incoming Laurent exponent $-t_\nu-j-1$, differentiation and the seven divided differences give $-(t_\nu+j+8)$. The middle term of the degree-two divided difference gives the term with $P_1$. These derivations preserve the moment ideal since their actions on moments are multiples of higher moments.

At $h=1,2,3,4$ the [linear systems](obstruction.py) are invertible of sizes $1,2,3,5$. At $h=5$ there are eight equations of rank six. Substitute the four preceding solutions and use the first left null vector in reduced echelon order. This gives a necessary equation in centered degree nine on $F_{(0,1,2,3)}$. The test only uses necessity. If the leading coefficient vanishes, a later first term would have $D>6$ and is excluded by the pure-tail calculation.

For each of five choices of total trace-zero $u$, eliminate the first position by the linear moment and use the remaining five variables. Evaluation of degree-nine forms at $(1,\alpha_1,\ldots,\alpha_4)$ for $|\alpha|\le9$ is invertible by the falling-factorial basis. Divide out all multiples of moments of degrees two through six, leaving 90 coordinates. Derivation words on $\sum_i x_i^a u_i^j$ use the multiplier $a+(l+1)j$ under $D_l$ and increase $a$ by $l$. The calculation distributes the letters among factors by Leibniz before evaluating. These 450 extra rows complete the rank.

All projections lift in characteristic zero. Indeed the sampled weights lift to integers with the same block sums and nonzero linear pivots. For generic weights each centered block has no nonzero common zero of its moments by interpolation. After the linear equation its higher equations are a regular sequence. This gives the specified quotient dimensions, including the coefficient of degree nine in $\prod_{j=2}^6(1+\cdots+X^{j-1})$ for seven labels. The elimination at 251 requires these same dimensions. A lifted rank cannot be lower than the modular rank or higher than the generic one, so the same pivot reductions lift. This also applies to the singleton restriction, which leaves the six-label equations relative to a fixed center.

The [ranker](rank.cpp) takes a deterministic sparse linear combination of columns before elimination. It can only lower rank. Each Schur update accumulates at most $128\cdot250^2$ before reduction. The integer projections accumulate at most $715\cdot250^2$. The optional ARM dot-product path and the scalar path both work over the same prime field.

## Away from the collision

It remains to justify the use of the true collision submodule for $m=7$ with two or three tails. We show $G^k(M/T)=0$ even before taking invariants, at $(s,k)=(2,2),(3,1)$.

### Polynomial images on proper partitions

Restrict to the generic local rings of all proper partitions of the seven labels. The joint kernel is $T$, since the moment ring is a complete intersection with no embedded primes. At each partition the equations split by polynomial remainders at the distinct centers. In a block of size $n$ take a root position as center and expand in the other positions relative to it. With generic trace-zero weights the centered moment quotient is finite, with top degree $\binom{n-1}2$. One can reduce normal monomials using the weights alone, without dividing by any center difference. Thus coefficients in the independent centers are polynomials. At fixed total moment degree there are only finitely many independent weight coefficients, by the finite normal degree bound. A singleton has weight degree zero.

Filter these restrictions by the internal degrees in increasing order, taking kernels of the successive projections. The Witt action preserves the filtration. On a normal coefficient of internal degree $d_i$ and weight degree $v_i$ in a block of size $n_i$ the first derivative has coefficient
$$
 a_i=2n_i-\binom{n_i}2+v_i+d_i .
$$
Between blocks the coefficients are $n_i n_j$, and from a block to a tail they are $n_i$. This follows by expanding the action to first order in the normal differences. Further project the finite multiplicity spaces one scalar coordinate at a time. Each image is a homogeneous ideal $I$ in a free polynomial position system $F$, since multiplication by root positions is unrestricted on the filtered source. Before the tails are attached, the action differs from ordinary simultaneous vector fields by multiplication. Therefore $I$ is stable under those vector fields. To prove $G^k(I)=0$ it suffices to show $G^k(F)=G^{k-1}(F/I)=0$.

### Free systems

With two positions put a smaller block of size $f\le3$ at the noncentral position. Then $A=1-a_i\le-1$, $B=f(7-f+s)$, $g=D+B-1+2A$. Take the following cutoffs.
$$
\begin{array}{cc|c|c|r}
 q_0&s&K&D\ \text{at least}&\text{largest exceptional }g-2A\\\hline
0&2&7&10&-3\\
1&2&13&15&16\\
0&3&8&8&-2
\end{array}
$$
The [variable-minor calculation](../plane-eleven/variable.py) uses all integral $g$ and all $A\le-1$. After the constant pivots, it factors the tests on maximal minors into fixed-row and fixed-column lists using the rank-one identity on maximal minors. The gcd of the resultants and specialization at its integral roots give the last column in the [transcript](layers.log). Each entry is below the required $D+B-1$. The quotient after clipping keeps only pure tails. In degree one with two tails, at $D'\ge14$ distinguish one tail and clip at eight. The [fixed-minor test](../plane-eleven/fixed.py) gives ranks $9+6=15$ by integer forward differences. Its quotient has one tail at $D''>8$, covered above.

At $b=3$ only $s=2,q_0=0$ occurs. The four partitions have sizes $(5,1,1),(4,2,1),(3,3,1),(3,2,2)$. The replay checks every weight distribution on nonsingletons and every internal degree through the block bounds, clipping the first noncentral position at nine. This gives $7,160,121,1640$ systems. The remaining quotient has two positions, $D'\ge10$ and the last block of size at most two, covered by the first row above. Larger $b$ give negative $q_0$.

### Quotients of polynomial systems

At $s=3$, $G^0(F/I)=0$ because the collision part has $D=9+d>3$, $d\ge0$. At $s=2$ the same argument gives $G^0=0$ for every such quotient since $D=16+d>1$. Its collision part also has $G^1=0$ by the two-tail test at $D\ge14$. We give the remaining argument for $G^1(F/I)$, keeping track of possible nilpotents and of the degrees of the coefficients.

All associated primes of a vector-field-stable ideal of positions are partition ideals. Indeed, localize at an associated prime. The nonzero submodule killed by powers of the maximal ideal is preserved by every derivation, since differentiation increases the required exponent by at most one. Its annihilator is stable and has radical the maximal ideal. Radicals of differential ideals in characteristic zero are differential, as follows by differentiating a power repeatedly. Thus the prime is stable. After identifying equal positions, interpolation at the distinct generic centers makes their tangent derivatives independent. No further polynomial relation can hold.

On each associated prime other than total collision, take a sufficiently thick normal neighborhood at the generic point. These restrictions jointly detect the quotient modulo its collision submodule. To see this, at each prime choose the power so large that the corresponding power of the maximal ideal times the localized module meets the socle trivially. Such a power exists by Krull intersection and finite socle dimension. Any nonzero remaining kernel away from total collision would have an associated prime there and a nonzero socle after localization, a contradiction.

In these finite jets write the positions as root centers and normal differences. Over the field of center functions, Hermite interpolation supplies vector fields whose jets are independently constant or linear at each center, to the whole required order. The localized ideal is therefore stable under each center derivative and each block's normal Euler operator. It splits by the separate normal degrees. In each degree its reduced row basis has constant entries, since differentiating a row gives a row in the ideal with zero pivot coordinates. Consequently polynomial representatives in these jets project to polynomial center coefficients of **nonnegative** normal degrees.

As before filter the resulting restrictions one coordinate at a time. The new free systems have the same block formulas, with merged sizes and weight degrees and the additional nonnegative normal degrees. For $G^1$ only two positions require testing, at $q_0=0$, $D\ge15$. The first row of the free-system table applies. The projected images are ideals in these free systems and their quotients have $G^0=0$ as already shown. This proves $G^1(F/I)=0$ and completes the argument.

Run in this directory with Python, SymPy, NumPy, python-flint and a C++20 compiler. The recorded checks used Python 3.13, SymPy 1.14, NumPy 2.3.2 and python-flint 0.9.0.
~~~sh
python3 -B layers.py | cmp - layers.log
python3 -B moments.py | cmp - moments.log
~~~
