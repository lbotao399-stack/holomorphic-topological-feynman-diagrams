# Five transverse arguments without horizontal tails

For formal Hamiltonians on the plane modulo constants, work relative to $E=-pq$, at weight 74. In the [fixed-tail transverse complex](../plane-thirteen-six/),
$$
 \ker\big(H^{13}(C_{5,0})\xrightarrow{d_\perp}H^{14}(C_{6,0})\big)
 =
 \operatorname{im}\big(H^{12}(C_{4,0})\xrightarrow{d_\perp}H^{13}(C_{5,0})\big).
$$
Here $C_{m,s}$ has $m$ arguments of $q$-degree at least two and $s$ horizontal tails. The same middle term vanishes at $m=5,s=6$ already before the transverse differential. Its only possible position count is one, with positive Witt degree zero and parameter $D=7+d\le13$ for internal degree $0\le d\le6$. Six alternating tails require $D\ge15$.

## Five-label support at zero tails

Use the [moment ring and collision submodules](../plane-thirteen-six/#positions-and-restrictions) in moment degree 37. Write $M$ for the five-label system and $T_n$ for the submodule on $n$ labels killed by powers of the ideal of the position differences. Write $F_\pi$ for the tensor product of the $T_n$ over a partition $\pi$ of the labels, retaining the prescribed total moment degree. All comparisons take invariants, with Čech orientations on the cohomology of independent centers. The only partitions with more than one position are
$$
                 3+1+1,\qquad 4+1,\qquad 3+2 .
$$
A pair with three singletons would require even moment degree. The first image is all of $F_{3+1+1}$ by the [triple lift](../plane-witt-blocks.md#images-with-at-least-two-positions). More precisely take the sum over labelings and then invariants, here and below.

Let $B_2$ be the kernel of this first projection, $N$ its image in $F=F_{4+1}\oplus F_{3+2}$, and $Q=F/N$. Use the exact sequence
$$
                     0\to T_5\to B_2\to N\to0 .
$$
The quotient $Q$ is supported on the collision by the [resultant argument](../plane-thirteen-six/#quotients-on-two-and-three-centers). Write $G^k$ for position Čech and relative Witt cohomology with the first center and translation degrees removed. At degree thirteen $k=6$, with positive Witt degree $k+1-b$ on $b$ free centers. On one center the parameter is $D=37+d$. Thus $G^6(T_5)=0$ since $d\le6$ and the first weight at positive Witt degree six is 51. For $G^5(Q)$ the only possibility is $D=40$, or $d=3$.

We show $Q$ has zero invariant part in centered degree three. At this degree the dimensions of the first image and of the two summands of $F$ are
$$
 \begin{aligned}
 3+1+1 &: 2\big(N(34)+N(32)\big)=24,\\
 4+1 &: \sum_{i=0}^3 \dim (T_4)_{i,37}^{S_4}=153,\\
 3+2 &: \sum_{k=1}^{17}\big(N(34-2k)+N(32-2k)\big)=108 .
 \end{aligned}
$$
Here $N(j)$ counts nonnegative solutions of $2a+3b=j$ as in the [block multiplicities](../plane-witt-blocks.md#images-with-at-least-two-positions), and the two subscripts on $T_4$ specify centered and moment degrees. For the first line the two singleton differences are symmetric before taking Čech cohomology. At centered degrees three and two they each have two symmetric monomials in the elementary symmetric functions.

The [joint restriction](split.py) to the two labeled split types $4+1,3+2$ has rank at least $285=24+153+108$ in this degree. Its kernel is $T_5$ on invariant sections. Thus the first image and both two-block summands reach their full dimensions. The [calculation](split.log) uses products of $\sum_i(x_i-\bar x)^r u_i^j$, with $\bar x$ the average position. At $r=0$ take $2\le j\le5$. At $r>0$ take $0\le j\le5-r$, omitting $j=1$ and $(r,j)=(1,0)$. In each split impose the two trace equations and the linear moments, fix the last position by translation and reduce cubics modulo the higher moments of both blocks. At a singleton keep its independent position. The $4+1$ split has three free variables before reducing by the quadratic and cubic moments, leaving six coefficients. The $3+2$ split has two free variables with one quadratic relation, leaving two. All selected pivots lift, since these are the full ranks of the corresponding relations. With 170 weight choices per split the matrix has $1360$ rows and $1564$ columns. Only a lower rank is needed.

Consequently $G^5(Q)=0$ and $G^6(B_2)$ injects into $G^6(F)$. On $F_{3+2}$ the positive Witt degree is five at $D=36,37$. All 33 assignments of pair degree and internal triple degree are exact by [the ranks](singletons.log).

## Adding a singleton

Place a block of size $n$ at the translation center and let $k$ be the number of singleton positions. At total degree $j$ and internal degree $d$ the positive Witt degree and parameter are
$$
 q_0=j-2-n-2k,\qquad
 D=37+2(n+k)-\binom{n+k}2-k+d.
$$
On the dual polynomial chains the $k$ singleton variables alternate, by the [Čech orientation](../plane-thirteen-four/#two-singletons). Write $x_i$ for these variables. The coefficient action of $e_j=w^{j+1}\partial_w$, $j\ge1$, raises exponent $a_i$ by $j$ with coefficient $a_i+n+k-2-j$, and for each pair $i<l$ adds multiplication by $\sum_{r=1}^{j-1}x_i^r x_l^{j-r}$.

The unmarked transverse map to one more singleton is the [active determinant calculation](../plane-thirteen-six/#insertion-and-marking) with the other singleton factors retained. On its dual chain map choose a singleton with exponent $a$ and remove it, alternating over the choice. With the remaining variables renamed in order, insert the following field first among the Witt arguments:
$$
                     w^{n+a}\prod_{i=1}^k(w-x_i)\,\partial_w .
$$
The sign from removing the singleton is required by alternation, and the common nonzero normalization is immaterial. Choosing a member of a nonsingleton makes the determinant factor zero by the moment equation at that block, including nilpotents. On each internal degree the other block coefficients are unchanged.

For a split with $b$ blocks the target split ring has active cohomology starting in degree $b$. A class represented through active degree $b-1$ in the source therefore projects after $d_\perp$ to the indicated map on active cohomology. The two-transverse bracket preserves active degree and disappears there. As in the [two-center comparison](../plane-thirteen-six/#detecting-a-class-on-at-most-two-centers), use active truncation and restriction to the chosen split. For $3+1+1+1$ there is no finer invariant piece at odd moment degree. For $4+1+1$ the only further piece in its split ring is $3+1+1+1$. All its ordered degree-thirteen groups vanish, as checked in the preceding rows of the transcript. Hence in degree fourteen both projections inject from the indicated block system into its split ring.

## Ranks and exactness

The [map calculation](singletons.py) uses the original positive Witt bracket at 251 through weight 39 in degrees zero through six. Each gain is the rank added modulo incoming boundaries by explicit cycles on the system with one more singleton. It checks the full Chevalley–Eilenberg boundary of each lifted cycle and of its image. At $j=n+k+8$ the ranks after contracting the bracket are
$$
\begin{array}{ccc|cc|rrrr}
 n&k&d&q_0&D&\dim&\text{in}&\text{out}&\text{gain}\\\hline
 3&1&0&5&38&1&0&0&1\\
 3&1&1&5&39&1&0&1&0\\
 3&2&0&4&35&12&0&9&2\\
 3&2&1&4&36&12&1&9&2\\
 4&1&0&5&36&1&0&1&0\\
 4&1&1&5&37&1&0&0&1\\
 4&1&2&5&38&1&0&1&0\\
 4&1&3&5&39&1&0&1&0
\end{array}
$$

For the triple use the total complex of the three systems with one, two and three singletons and the indicated degree-one maps. Successive insertions compose to zero by the transverse identity on top active terms. Equivalently, the factor between the two inserted positions changes sign upon exchange, as do the deletion sign and the Witt wedge sign. In degree thirteen the first system has no bracket slot at degree six. The third is exact there by the preceding ranks. In the middle, the bound $12-9-2=1$ at $d=0$ is exhausted by the incoming gain. At $d=1$ the bound is $12-1-9-2=0$. Hence the total complex has zero degree-thirteen cohomology over the test field. The unreduced matrices are integral, so this also holds over the rationals and then through the finite internal filtration. In particular a closed middle cochain with exact outgoing image represents an incoming class, by the [three-complex argument](../plane-thirteen-six/#three-complexes).

At four transverse arguments and zero tails the only pieces are $T_4$ and $F_{3+1}$. The former has zero degree-thirteen cohomology since its positive Witt degree is seven and $D\le42$. Thus the incoming classes just used lift from $F_{3+1}$ to the actual four-transverse layer. After subtracting their images, the five-transverse class comes from $B_2$. Its sole possible projection is now the quadruple with one singleton. By the last four rows, insertion is injective there, using zero preceding cohomology on the quadruple with two singletons and the same integral comparison for the two-column complex. The injection from $G^6(B_2)$ then finishes the proof.

Run with Python, a C++20 compiler, NumPy and python-flint.
~~~sh
python3 -IB singletons.py | cmp - singletons.log
python3 -IB split.py | cmp - split.log
~~~
