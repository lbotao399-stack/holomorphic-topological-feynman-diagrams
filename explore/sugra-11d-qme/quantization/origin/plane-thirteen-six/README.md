# The six-transverse contribution at weight 74

For Hamiltonians on the plane modulo constants, including translations, take cochains relative to $E=-pq$. In the [transverse filtration](../plane-witt.md) let $C_{m,s}$ have exactly $m$ inputs of $q$-degree at least two and exactly $s$ [horizontal tails](../plane-witt-mark.md). Use the differential preserving these counts within each complex. The other part at fixed $s$, denoted $d_\perp$, increases $m$ by one. At weight 74,
$$
 \dim\frac{\ker\big(H^{13}(C_{6,s})\xrightarrow{d_\perp}H^{14}(C_{7,s})\big)}
 {\operatorname{im}\big(H^{12}(C_{5,s})\xrightarrow{d_\perp}H^{13}(C_{6,s})\big)}
 \ \le\
 \begin{cases}0&s=0,1,2,\\47&s=3.\end{cases}
$$
Both parts of the original differential preserve an upper bound on $s$ by the [tail argument](../plane-witt-incoming.md). Thus one may take the associated complex in $s$ first and then filter by $m$. The calculation leaves $s=4,5$ at six transverse arguments and does not decide the [full plane group](../plane-thirteen-74/).

## Positions and restrictions

For $m$ transverse arguments let $M$ be the part of degree $e=37+s$ in the $u_i$ of
$$
 R_m=\mathbb C[x_i,u_i:1\le i\le m]/
             \left(\sum_i u_i x_i^j:0\le j<m\right).
$$
Write $T_m$ for the part of this ring killed by powers of the ideal of all position differences. Keep the homogeneous degree indicated by context. It is free over a common center variable. Its centered degree is at most $\binom{m-1}2$ by the [ordered filtration](../plane-witt-blocks.md). Denote by $R_\pi$ the tensor product of the moment rings on the blocks of a partition $\pi$. Restriction $R_m\to R_\pi$ is surjective. The equations split at distinct block centers by interpolation, including in the generic local rings. Each ring is a complete intersection with no embedded primes. In particular the kernel of restriction to all proper splits is precisely $T_m$.

At six labels use both the ordinary system and the one with an independent mark. Put $h=0,1$ respectively, and use $t=s+h$ tails so the moment degree stays fixed. As in the [position comparison](../plane-thirteen-74/#the-collision-submodule), write $G^k$ for cohomology using the position Čech complex and the relative Witt differential, with the single center and translation degrees removed. At total degree $j$,
$$
 k=j-6-t-h-2,\qquad q_0=k+1-b,\qquad
 D=35-b-6t+h+d .
$$
Here $b$ is the number of independent unmarked centers, $q_0$ the positive Witt degree for their free polynomial system and $d$ the sum of internal centered degrees. A block of size $n_i$, moment degree $v_i$ and internal degree $d_i$ has derivative coefficient $a_i=2n_i-\binom{n_i}2+v_i+d_i$. The subtracted divided differences have coefficients $n_i n_l$ between blocks and $n_i$ from a block to a tail. The mark has coefficient three with no divided differences. A singleton has $v_i=d_i=0$. These formulas follow by taking increasing minimum internal degree in the [moment action](../plane-witt.md#the-preserving-differential). We take invariants under the label permutations, including the natural action on Čech orientations. In a split system it suffices to use permutations within each parent block.

Filter $M$ by the joint kernels of restrictions to partitions with more than $b$ blocks. Write $B_2$ for the step $b=2$. At step $b$ the image $N$ on the $b$-block partitions is a submodule of
$$
 F=\bigoplus_{\pi}\left(\bigotimes_{B\in\pi}T_{|B|}\right)_e .
$$
Indeed the restriction vanishes on all proper refinements of each block, and kernels in separate tensor factors intersect in the tensor product of the kernels. The kernel of this projection is the preceding step. For an initial split $R_\sigma$ the same construction uses only the refinements of $\sigma$. In particular for a two-block $\sigma$ the first step there is the entire corresponding summand $F_\sigma$.

### Quotients on two and three centers

For any partition $\pi$ multiply a lift of an arbitrary section on its summand by
$$
 \prod_{B<C}\prod_{i\in B,\ l\in C}(x_i-x_l),
$$
where $B<C$ uses any order of the blocks of $\pi$. This kills every other generic partition with at least as many blocks. On a proper refinement this follows from the chosen section. Otherwise a block at the other partition contains two nonempty groups $A,A'$ separated by $\pi$, with $A$ the intersection with one chosen block. The resultant of the monic position polynomials on $A,A'$ is their cross product up to sign. The resultant Bézout identity gives a polynomial equal to the resultant at the positions of $A$ and zero at the positions of $A'$. Pair with the moments of this block. The product of the resultant with $\sum_{i\in A}u_i$ vanishes. The latter sum is a unit at the generic collision. This argument kills the nonreduced ring there as well.

Before averaging, take leading internal coefficients and then project successive scalar coordinates. Each image in a free center system is a homogeneous ideal $I$ containing
$$
                 P=\prod_{i<l}(y_i-y_l)^{n_i n_l}
$$
in the independent block centers $y_i$. Indeed the multiplier above has leading term $P$, and any polynomial in the centers lifts. Taking kernels of earlier projections preserves the module property since one can multiply by a root position in each block. The Witt action differs from simultaneous vector fields by multiplication on each scalar piece. The ideals are therefore translation stable. This filters $Q=F/N$ by scalar quotients $F_{\rm scalar}/I$.

For $b=2$ these quotients are supported on the collision. For $b=3$ filter each quotient by the successive products of the factors of $P$, using block pairs in lexicographic order. Each piece is a quotient of a two-center polynomial system. Every preceding factor cancels one divided difference. The current factor identifies its centers, subtracting the remaining mutual coefficient from the sum of the two derivative coefficients and adding their coefficients to the third center. A homogeneous translation-stable ideal in two centers is zero, the unit ideal or generated by a power of the difference, by successive center derivatives. The terms to check are thus the free two-center system and single-center pieces with additional nonnegative internal degree.

### Higher positions

At $b=4,5$ the shapes are a pair with four singletons, a triple with three singletons and two pairs with two singletons. The invariant images are free position systems up to internal filtration and taking summands by permutation averaging. Use the [pair, triple and two-pair lifts](../plane-witt-blocks.md#images-with-at-least-two-positions) with arbitrary polynomials in the extra singleton positions. Treat the triple before the two pairs. The factor consisting of the product of the nonsingleton $u_i$ selects their set and kills the preceding restrictions. If the two pairs have distinct parent blocks use the pair lifts separately. If they belong to one parent block use the two-pair lift there. The all-singleton system is zero since $e>0$.

The [support replay](support.py) checks the following three rows at $0\le s\le3$.
$$
\begin{array}{cc|c|l}
 j & h & k &\text{use}\\\hline
 13 &0&5-s& G^k(M/B_2)=0\\
 12 &0&4-s& G^k(R_\sigma/F_\sigma)=0\\
 13 &1&3-s& G^k(R_\sigma/F_\sigma)=0
\end{array}
$$
All split rings here and below are taken in degree $e$, with $\sigma$ a two-block partition. At $b\ge3$ check $G^k(F)=0$ on the ordered position systems. In the first row only even moment degrees occur on pairs by internal exchange. The other rows allow all assignments. For $b=3$ also check $G^{k-1}(Q)=0$ on all assignments before averaging. These two vanishings give $G^k(N)=0$. The [transcript](support.log) lists the cutoffs in the [clipping calculation](../plane-eleven/) and the number of systems before and after identifying equal tests. When a variable is deleted, keep its contribution to the shifts of all remaining variables.

For the collision parts of $Q$ at both $b=2,3$ the needed positive Witt degree is $k-1$ and $D\ge34-6t+h$. With no variables the possible weights $q_0(3q_0\pm1)/2$ are too small. With one tail use the [one-variable bounds](../plane-ten/#positive-witt-degree-five-and-six). In degree zero with only tails, $D>\binom t2$ suffices. The other cases use the following [integer forward differences](../plane-nine/#polynomial-minors-with-more-variables), with $K$ the cutoff on the mark or, in its absence, on a distinguished tail. The ranks are on the clipped subcomplex.
$$
\begin{array}{ccc|cc|rrr}
 q_0&h&t&K&D\ \text{at least}&\dim&\text{out}&\text{in}\\\hline
 1&0&2&8&14&15&9&6\\
 1&0&3&13&15&78&49&29\\
 2&0&2&20&22&30&18&12\\
 2&1&1&20&29&30&18&12\\
 1&1&2&14&23&91&56&35\\
 0&1&3&8&17&16&0&16
\end{array}
$$
The quotient has one fewer variable at parameter greater than $K$. The first row covers the two-tail quotients in degree one. The same argument proves $G^{k-1}(Q)=0$ at $b=2$ in the first and third rows of the support comparison.

## Detecting a class on at most two centers

Write $H_A$ for cohomology of the active Koszul differential, equivalently the [position Čech cohomology](../plane-witt.md#the-preserving-differential). Free systems on $b$ centers have active cohomology only in degree $b$. Modules supported on the collision are polynomial in one center with nilpotent centered coordinates and have active cohomology only in degree one. At $b=2$ use the exact sequences
$$
 0\to T_6\to B_2\to N\to0,\qquad
 0\to N\to F\to Q\to0 .
$$
Thus $B_2$ has active cohomology only in degrees one and two, with $H_A^2(B_2)\twoheadrightarrow H_A^2(F)$. For any $m$ here $H_A^1(M)=H_A^1(T_m)$. Indeed $M/T_m$ embeds into the direct sum of the two-block split rings, each with independent parent centers. Their first active cohomology vanishes and the cokernel has zero degree-zero active cohomology, being free over the simultaneous translation center. This last assertion follows by translation derivatives as for the homogeneous ideals above.

The support comparison gives three consequences.

* Every ordinary degree-thirteen class lifts from $B_2$. Its projections to $G^k(F_\sigma)$ are independent of the lift, since they agree after restriction to the split systems and the second comparison row gives injectivity there.
* If these projections vanish, the class comes from $T_6$. Indeed $G^{k-1}(Q)=0$ gives injectivity from $G^k(N)$ into $G^k(F)$.
* Marked degree-fourteen classes from $F_\sigma$ inject into the corresponding split systems by the third comparison row. Classes from $T_6$ inject into the full marked system as well. For this last assertion use the same higher-position calculation on $M/B_2$, and $G^k(N)=0$ at marked degree thirteen by $G^{k-1}(Q)=0$ and the preceding marked ranks on $F$ below.

These comparisons can be made on active truncations. Truncation through degree $r$ keeps active cycles at $r$ and all smaller degrees. It is functorial for the Witt action and preserves active quasi-isomorphisms. In particular the image from $B_2$ is represented in truncation through degree two. A map to a split system with active cohomology starting in degree two only sees the projection to active cohomology in degree two on this truncation. This follows by quotienting the truncation by all smaller degrees and the active boundaries at degree two. The resulting complex here is the Witt complex with coefficients $H_A^2(F_\sigma)$ for the projection from $B_2$.

## Insertion and marking

Restrict one new transverse argument to $g(p)q^2/2$ after $d_\perp$ and pass to $s+1$ marked tails. Denote the composite by $J$. The restriction adds at most one tail, since the unmarked position polynomial acquires only the one new linear factor. Thus the composite factors through the fixed-$s$ transverse differential. It has $Jd_\perp=0$ on the incoming layer. The [marked formula](../plane-witt-pair.md) gives a degree-one map preserving the upper bound on active degree. Its component on active cohomology comes from the horizontal-transverse bracket, since the two-transverse bracket lowers active degree by one.

In a two-block projection the direct marked term is unchanged. The exchange term for position $i$ contains the factor $\prod_{l\ne i}(x_i-x_l)$. Its product with $u_i$ is zero by the moments. It therefore vanishes generically on every nonsingleton containing $i$, including the nilpotents. For a singleton, exchange just interchanges its position with the independent Laurent position in the formula. Thus restrictions of the leading map on $B_2$ project through $F_\sigma$ on each chosen split, with the [singleton exchange sign](../plane-witt-pair.md#the-two-independent-positions). All finer restrictions stay zero. The maps on these projected active cohomology modules intertwine the Witt differential up to the graded sign, by surjectivity from $H_A^2(B_2)$ and the cochain identity.

For the incoming unmarked map start at $m=5$ on the active truncation through degree one. Its image lies in truncation through degree two. The two-transverse bracket preserves active degree and drops out on projecting to degree two. To compute the other bracket choose the new transverse position $y$ and put
$$
 P(v)=\prod_{i=1}^5(v-x_i).
$$
The new tails are $P(v)(v-y)\psi(v)$. On the active determinant take the basis $1,v,\ldots,v^4,P(v)$. The active input paired with the new position must be the last one, since otherwise $P(v)$ would be an additional old tail. Thus the converted Witt input gets the factor $P(y)$, while each old tail receives $v-y$. On lower active degrees the same operation is exterior multiplication by evaluation at $y$, after extending the old remainder forms. The difference of the moment covectors is the new $u_y$ times this evaluation, so the operation intertwines active differentials up to sign. On determinants it descends by $u_y P(y)=0$. The independent Witt Laurent position becomes the new position, with the Čech shift canceled by the determinant shift as in the marked comparison.

On restricting to two blocks only the new singleton can remain, by the same moment factor. Starting with $T_5$ this gives the split $5+1$ and zero on every finer restriction. Place the five-label center at zero after translation. On positive Witt chains the leading map deletes the singleton monomial of exponent $a$, multiplying the tail inputs by the factors displayed in
$$
               w^{5+a}\prod_{i=1}^s(v_i-w)\,\partial_w .
$$
Here $w$ is the variable of the new Witt input, placed first, and $v_i$ is the variable of the $i$th tail. Expand the product before inserting the field. Its index is at least four, so the translation representatives with a simple center pole apply. Internal degree is preserved to leading order, with the identity on its multiplicity space.

## Three complexes

Let $U$ be the Witt complex on $H_A^1(T_5)$, $V$ that on $H_A^2(F_{5+1})$ and $Y$ the corresponding marked complex on the same split, including all total-degree shifts. The preceding operations give degree-one maps
$$
             U\xrightarrow{\alpha}V\xrightarrow{\beta}Y,
             \qquad \beta\alpha=0 .
$$
The identity follows on the highest active terms from $Jd_\perp=0$. On the other two splits, $4+2$ and $3+3$, put $U=0$. Filter the total complex $U\oplus V\oplus Y$ by increasing minimum internal degree. On each associated system the moment multiplicity factors out. At a singleton with internal degree $d$, in total degree $j$ the parameters are
$$
\begin{array}{c|cc}
 &q_0&D\\\hline
 U&j-7-s&37-5s+d\\
 V&j-9-s&33-6s+d\\
 Y&j-11-s&28-6s+d .
\end{array}
$$

The [map replay](maps.py) computes the following claims over the field of 251 elements. On every split the preceding marked $H^{13}(Y)$ is zero, and on both nonsingleton splits the outgoing map is injective on $H^{13}(V)$. At $5+1$ the only nonzero upper bounds for $\ker H^{13}(\beta)$ and the matching lower ranks from $H^{12}(U)$ are one each at the following internal degrees. The last column lists the nonzero dimensions of $H^{13}(U)$, each exhausted by the outgoing rank into $H^{14}(V)$.
$$
\begin{array}{c|l|l}
 s& d\ \text{for the matching ranks}& (d,\dim H^{13}(U))\\\hline
 0&3&\varnothing\\
 1&0,1,2&\varnothing\\
 2&0,1&(4,1),(5,1),(6,2)\\
 3&0&(2,1),(3,1),(4,2),(5,3),(6,3)
\end{array}
$$
At two positions test all centered orders through the block bounds. For a pair take positive even moment degree, and for a triple use degrees $v\ge3+2d$ except $4+2d$ by the [internal multiplicities](../plane-witt-blocks.md#images-with-at-least-two-positions). At equal block sizes a possible exchange summand splits by averaging.

For each associated system the column filtration of the total complex now has zero in total degree thirteen after the first horizontal maps. The original positive Witt complexes and the two displayed operations have integer matrices, up to irrelevant common signs or nonzero scalar choices on arrows. Thus vanishing of the total complex in that degree holds over the rationals. The [rank transcript](maps.log) checks the bracket contraction through weight 44 in degrees zero through six. The compiled transfer uses degrees one through four and degree five is supplied by direct bracket contraction. Every candidate used for a rank gain is lifted from the reduced complex and its full boundary checked on both sides. Only additional ranks modulo incoming boundaries are counted.

Passing through the finite internal filtration gives $H^{13}(U\oplus V\oplus Y)=0$. In particular, if $v$ is closed in $V^{13}$ and $\beta v$ is exact, choose $y$ with $\beta v+dy=0$. A primitive of $(0,v,y)$ has closed $U$ component, so $[v]$ comes from $H^{12}(U)$. The latter classes map to actual five-transverse cohomology by active truncation through degree one. Thus from a six-transverse class killed by $d_\perp$ we can subtract an actual incoming boundary to make all its two-block projections zero. The split injections above ensure that marked exactness in the full complex indeed gives exactness in each $Y$.

## The remaining collision

The residual class comes from $T_6$. Its marked image is exact on the collision by the marked injection. On each internal degree use the [single-position map](../plane-witt-mark.md#the-leading-marked-map), now with $q_0=5-s$ and $D=34-6s+d$ in degree thirteen. The preceding marked group vanishes on all these pieces. The same total-complex argument with only two columns bounds the kernel by zero at $s=0,1,2$. At $s=3$ the only bounds per copy are
$$
\begin{array}{cc|rrrr|r}
 d&D&\dim&\text{in}&\text{out}&\text{marked gain}&\text{upper}\\\hline
 0&16&17&1&14&0&2\\
 1&17&20&2&16&1&1 .
\end{array}
$$
To bound the multiplicities at moment degree 40, the [split calculation](low.py) uses products of $\sum_i u_i^j$, $2\le j\le6$, and in degree one one additional factor $\sum_i(x_i-\bar x)u_i^l$, $2\le l\le5$, with $\bar x$ the average position. For each of the splits $1+5,2+4,3+3$ impose both trace and linear moment equations. After translation there are four, three and three position coordinates respectively. Higher moments do not affect these degrees. The sampled rows lift to characteristic zero since the trace equations and the nonzero linear pivots lift. The [ranks](low.log) of these actual columns give lower bounds for the restriction ranks without requiring a spanning assertion. Subtract from the [cycle-index dimensions](../plane-witt-blocks.md#the-symmetric-moment-quotient) to obtain
$$
                 2(361-355)+(1064-1029)=47 .
$$

Run here with Python, a C++20 compiler, SymPy, NumPy and python-flint.
~~~sh
python3 -IB support.py | cmp - support.log
python3 -IB maps.py | cmp - maps.log
python3 -IB low.py | cmp - low.log
~~~
