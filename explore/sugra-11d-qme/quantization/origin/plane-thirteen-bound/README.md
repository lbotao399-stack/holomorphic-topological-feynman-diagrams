# The five-tail complex at plane weight 74

For the Lie algebra $L$ of formal Hamiltonians on the plane modulo constants, including translations, put $E=-pq$. Write $F_s$ for cochains relative to $E$ with at most $s$ [horizontal tails](../plane-witt-mark.md#marking-one-transverse-argument) and take weight 74 throughout. Then
$$
 \dim H^j(F_5/F_4)=
 \begin{cases}2874&j=13,\\0&j\ne13,\end{cases}
 \qquad
 \dim H^{13}(F_4/F_3)\le4464,\qquad
 \dim H^{13}(L,E)\le7338 .
$$
In particular the fixed-tail calculation cannot prove vanishing by itself. Since all other [degree-thirteen tail groups](../plane-thirteen-tail/) are zero, vanishing would require the connecting map
$$
                  H^{13}(F_5/F_4)\longrightarrow H^{14}(F_4)
$$
to be injective, hence of rank 2874. This rank remains open. The number 2874 gives no lower bound on the unfiltered plane group.

## Collision multiplicities

Use the [moment ring](../plane-thirteen-six/#positions-and-restrictions) in degree $e=37+s$. Let $T_m$ denote its full collision submodule at $m$ transverse arguments, and $F_\pi$ the tensor product of the collision modules for a partition $\pi$. In subscripts on position modules we use strings of block sizes, so $F_{41}$ denotes the shape $4+1$. Take invariants with the Čech orientation included. For a system with $b$ independent positions and internal degree $d$, the positive Witt degree and coefficient parameter in total degree $j$ are
$$
            q_0=j-1-m-b-s,\qquad
            D=38-b+2m-\binom m2-ms+d.
$$
The sum of the positive Witt indices and the remaining polynomial exponents is $D$. The tails alternate, and the singletons alternate separately.

For the [split ranks](split.log), subtract the rank of combined two-block restrictions from the [cycle-index dimension](../plane-witt-blocks.md#the-symmetric-moment-quotient). The resulting upper bounds on invariant multiplicities are
$$
\begin{array}{rr|rrrrrrr}
 m&e\backslash d&0&1&2&3&4&5&6\\\hline
 5&41&50&152&324&411&348&208&53\\
 5&42&53&164&354&455&384&228&60\\
 6&41&9&50&294&818&1482&1851&1833\\
 6&42&&&&&&&2085 .
\end{array}
$$
The [replay](split.py) uses the [invariant columns](../plane-thirteen-five/#five-label-support-at-zero-tails), allowing centered position degrees through six and retaining the independent singleton position. In a split of sizes $a,m-a$ keep the coefficient of $z^d$ in
$$
             \frac1{1-z}\prod_{n\in(a,m-a)}
                         \prod_{j=2}^{n-1}(1+z+\cdots+z^{j-1}),
$$
where a repeated size contributes twice. This is the generic dimension after imposing trace, translation and the moments in both blocks. After the linear equations the remaining equations in each block are a regular sequence, by interpolation. The sampled weights lift with all traces zero. The replay requires the generic dimension at the test prime 251, so the pivots that remove the moment relations lift as well. Taking a subset of the columns and the sparse column combinations in the [ranker](../plane-thirteen-74/rank.cpp) can only decrease the sampled rank.

For five labels at $e=42$ these bounds are equalities. The [free systems on at least three centers](../plane-thirteen-tail/#support-and-active-degrees) are the pair with three singletons, the triple with two singletons and the two pairs with a singleton. At two centers the image lies in $F_{41}\oplus F_{32}$. At $d=0,\ldots,6$ the sums of the dimensions of all five systems are
$$
                    111,\ 241,\ 326,\ 370,\ 388,\ 405,\ 424 .
$$
The [component counts](five.log) use symmetric singleton polynomials before the Čech calculation. The restriction ranks attain these sums, so the invariant two-center cokernel vanishes. It is supported on the collision, with degrees at most six by the [resultant argument](../plane-thirteen-tail/#support-and-active-degrees). Thus taking the center Čech cohomology introduces no further invariant piece.

## Six transverse arguments and five tails

Use [both translations](../plane-witt-six/#eliminating-the-two-translations) on chains, encoding $p^a q^{c+2}/((c+1)(c+2))$ by $x^a y^c$. Write $k$ for the number of active horizontal derivatives after the two translations and $q_0$ for the number of positive Witt fields. Use the five tails $P(v)v^{t_\nu}$, with $P(v)=\prod_i(v-x_i)$ and $t_1<\cdots<t_5$. At $m$ transverse arguments the counts are
$$
 \begin{aligned}
 j&=m+7+k+q_0,& \deg_y&=43-m+k,\\
 \deg_x+\sum_{\rm active} i+\sum_{\rm Witt} i+\sum_\nu t_\nu-10
       &=28-4m .
 \end{aligned}
$$
Here $i$ is the power in an active derivative or the index in $e_i=v^{i+1}\partial_v$. In particular $m\ge8$ gives no terms. With seven arguments only the minimum tuple $(0,1,2,3,4)$ occurs and $k=q_0=0$. The alternating translation-invariant polynomials of degree 36 in the seven $y$ variables have dimension $131-105=26$. Translation differentiation is surjective by using the mean as primitive variable.

At six arguments put $\ell=\deg_x+\sum_{\rm active}i$. For the dual of the active complex let $V_{\ell,a}$ consist of alternating polynomials of degrees $\ell,a$ in $X_i,u_i$ respectively, modulo $\sum_i u_i$, annihilated by $\sum_i\partial_{X_i}$. We use $X_i,u_i$ as derivatives on the chain variables $x_i,y_i$ and evaluate at zero. The two conditions impose centering of $x$ and translation invariance in $y$ on chains. In particular $x_i$ below means the centered variable, with $\sum_i x_i=0$. The active deletion $\sum_i x_i^r\partial_{y_i}$ dualizes to
$$
                         D_r=\sum_i u_i\partial_{X_i}^r .
$$
At $\ell\le4$ the only terms of the cochain Koszul complex for $1\le r\le5$ are
$$
 V_{\ell,37}\longrightarrow
 \bigoplus_r V_{\ell-r,38}\longrightarrow
 \bigoplus_{r<t}V_{\ell-r-t,39}.
$$
Negative degrees mean zero. The last map is surjective. Only $(r,t)=(1,2),(1,3)$ occur, and on components 2 and 3 use $D_1$ with component 1 set to zero. The derivation $D_1$ is the raising operator of the ordinary $\mathfrak{sl}_2$ on the two copies of the centered permutation representation. Its target weights $39-(\ell-1-t)$ are positive, so it is onto even in the alternating summand.

The [character count](five.py) takes the coefficient of $z^6 x^l y^a$ in
$$
           (1-x)(1-y)\prod_{i,j\ge0}(1+z x^i y^j)
$$
for $\dim V_{l,a}$. We obtain
$$
\begin{array}{c|rrr|r}
 \ell&\text{first}&\text{second}&\text{third}&
                    \text{Euler characteristic}\\\hline
 0&60&0&0&60\\
 1&420&63&0&357\\
 2&1449&540&0&909\\
 3&3627&2136&78&1569\\
 4&7686&6204&603&2085
\end{array}
$$
Each Euler characteristic is a lower bound on the kernel of the first map. The [active calculation](active.py) attains all five bounds. Use an exterior monomial with lexicographically increasing pairs of $u,X$ powers. Multiplication by the trace $\sum_i u_i$ has leading term increasing the last $u$ exponent by one, comparing pairs from the last backwards. These leading terms are distinct. Remove them by triangular reduction, and impose the centering derivative as one more row block. In orders one through four the resulting numbers of columns are $480,1929,5556,13242$. The respective ranks are $123,1020,3987,11157$, using the [joint test](#the-two-transverse-bracket) for the last one. Thus there is no active cohomology above degree zero after the translations.

On the remaining row filter by the normal order $\ell$. The order-preserving positive Witt action shifts tail power $t$ by $i$ with coefficient $t+i+7$. At each excess $r=4-\ell=1,2,3,4$ over the minimum tuple, the rows for $e_1,e_2$ from excess $r-1,r-2$ give invertible matrices of sizes $1,2,3,5$. There are no further positive Witt homology slots, since bracket degree two starts at weight five. Consequently only degree thirteen remains, of dimension 2085. In homology the minimum tail tuple with $\ell=4$ maps isomorphically from the active quotient onto this group. The filtration on chains is by increasing minimum $\ell$, so this is the actual inclusion of the last step.

## The two-transverse bracket

We compute the boundary from the 26 seven-argument classes to the 2085 six-argument classes. Lift a translation-invariant alternating polynomial of degree 36 in seven $y$ variables with the minimum tuple. A tail against a transverse quadratic vanishes by its own position factor. Terms losing a translation drop out of the [projection at a reference slot](../plane-witt-six/#eliminating-the-two-translations). It remains to fuse two transverse slots.

For vertical exponents $c,d$ the fused exponent is $c+d+1$. The horizontal derivative in the [Poisson bracket](../plane-witt-six/#the-full-marked-map) can hit only a tail polynomial here. It differentiates one of the two coinciding factors. Up to a common sign and a nonzero common factor, the coefficient is
$$
 \frac{(c+d+2)(c+d+3)}{(c+1)(d+1)}
                 \left(\frac1{c+2}-\frac1{d+2}\right).
$$
At the fused position $x$ every undifferentiated tail has the extra factor $v-x$. Thus in excess $r=0,\ldots,4$ raise the last $r$ entries of the minimum tuple by one and multiply by $(5-r)(-x)^{4-r}$. These are the only choices without a repeated power, and $5-r$ counts the choices of the differentiated tail. Equivalently this expansion multiplies the Vandermonde by $\sum_\nu\prod_{\mu\ne\nu}(v_\mu-x)$, so it holds in centered horizontal variables as well.

Alternate the output, including the deletion sign for the two input exponents. To restore the vertical translation after the projection, sum over choices of reference slot. On an output polynomial $B$ this gives
$$
           \sum_{i=1}^6 B(y-y_i)
           =\sum_{j=0}^{37}\frac{(-1)^j}{j!}
                   \left(\sum_i y_i^j\right)
                   \left(\sum_i\partial_{y_i}\right)^j B .
$$
A fused reference gives zero by its positive exponent. This is the permutation average of the reference projection, up to the common factor six.

Remove the excesses in descending order by the invertible tail matrices above. For precision, here is the full single-field boundary used in this elimination. Put $P_j=\sum_i x_i^j$ and $\bar y=\sum_i y_i/6$. On an alternating coefficient $B$ invariant under vertical translation, the term keeping the tail tuple for field $e_j$ is
$$
 \left[
 \sum_i\left(x_i^{j+1}-\frac{P_{j+1}}6\right)\partial_{x_i}
 -(j+1)\sum_i x_i^j\big((y_i-\bar y)\partial_{y_i}+2\big)
 +5P_j\right]B .
$$
For each tail of power $t$ include the following shifts with the exterior sign, discarding repeated or negative powers:
$$
\begin{array}{c|c}
 \text{new power}&\text{coefficient}\\\hline
 t+j&t+j+7\\
 t+j-h,\quad 1\le h<j&P_h\\
 t-1&-tP_{j+1}/6 .
\end{array}
$$
Indeed use the translation lift with the mean in place of the reference in the field and tail arguments. Differentiating the centered $x_i$ and centered tail variables subtracts $P_{j+1}/6$ in each derivative. The horizontal term in the lifted field is $(j+1)\bar y A_{(v-\bar x)^j}$. Its derivative on $\bar y$ adds $(j+1)P_j/6$, canceled by differentiating the center in the lifted Witt coefficient. For $j=1$ the omitted Euler term would give $P_1=0$. The remaining horizontal action supplies the $\bar y$ correction on $B$. The terms $5P_j$ and $P_h$ come from the five divided differences. Thus the displayed boundary acts on simultaneous invariants; choosing the mean here does not replace the reference projection used on the transverse bracket.

At the minimum tuple pair the result with the active columns above. A matching monomial contributes the product of the factorials of its exponents. The [joint replay](bracket.log) appends the resulting 26 rows to the active system. Its rank modulo 251 is at least 11183. The active rank is at most $13242-2085=11157$ by the character lower bound. Hence the 26 images are independent and the active rank attains its upper bound. The seven-label columns lift by translation differentiation, and all tail inverses and active reductions use pivots prime to 251. This proves the same rank over the rationals.

## Singleton maps at four and five tails

Use the [singleton insertion](../plane-thirteen-tail/#insertion-ranks) on the top active degrees of successive systems, with the [support comparison](../plane-thirteen-tail/#support-and-active-degrees). The [replay](check.log) gives triples of vertical bound, outgoing gain and incoming gain per copy, listed by increasing internal degree in the first nonsingleton block:
$$
\begin{array}{c|c|l}
 s&\text{middle shape}&\text{triples}\\\hline
 4&31&(2,1,0),(5,4,0)\\
 4&41&(5,1,3),(5,2,2),(5,2,3),(4,2,2)\\
 4&32&(5,3,0),(5,4,0)\\
 5&211&(3,0,3)\\
 5&31&(2,0,1),(3,1,1)\\
 5&22&(2,1,0)\\
 5&41&(1,0,1),(1,0,1),(1,0,1),(1,0,1)\\
 5&32&(1,0,0),(1,0,0)
\end{array}
$$
All admissible pair assignments are checked. A missing outside column may be set to zero when its gain is unused. In these comparisons every outside column has zero degree-thirteen cohomology. For $31$ at four tails the next column $311$ has zero by the direct calculation; at five tails all three-center targets have negative preceding degree. At six labels with three centers and four tails this degree is also negative. All finer systems in each target split have negative preceding degree as well. The degree-twelve sources at three labels lift since the lower collision has zero degree-thirteen cohomology. A source on a full collision maps by inclusion. Thus the three-column comparison bounds the middle kernel modulo incoming classes by the first entry less the two gains, including through the internal filtration. First remove $211$ at five tails, then bound the projections with two centers.

At five labels no additional degree-thirteen term occurs on three or more centers. For the two-center cokernel at four tails the potential kernel of projection comes from the preceding degree on one center, $q_0=1$, $D=17+d$ for $0\le d\le6$. All these tests vanish. At five tails the cokernel already vanished above.

At six labels with four tails the degree measured from the single center and translation is one. For any image in the split filtration the free systems with three or more centers have negative positive Witt degree. The possible preceding term on a quotient of a free system uses only its submodule supported on the collision, by the [degree-zero comparison](../plane-thirteen-74/#the-collision-submodule). Its single-center parameter is $10+d$ with $d\ge0$, greater than the minimum tail degree six, so the term vanishes. This applies at two centers as well. The free two-center projections therefore suffice, followed by the collision. On the collision the [marked test](../plane-thirteen-six/#insertion-and-marking) has no preceding term, since the marked target in degree fourteen is already at degree zero measured from the single center. It removes orders five and six, leaving orders one through four.

At four tails count $T_5$ and $F_{51}$ jointly. For the insertion $\alpha$ between them take the total two-column complex. The first column in degree twelve vanishes, so the degree-thirteen dimension of this complex equals the kernel dimension from $T_5$ plus the dimension on $F_{51}$ in degree thirteen. Exactness after restricting to the split indeed detects $\alpha$ because the refinements have zero preceding term. The total-complex upper bound through the internal filtration uses one copy in each of orders zero and one on $F_{51}$, and one in order two on $T_5$. This gives $50+152+324=526$. Taking the two columns together allows lower-order primitives on the target.

These comparisons use ranks of integral complexes before Witt contraction. Each insertion gain uses lifted cycles with full boundaries checked on both sides. The bound on a total complex modulo 251 bounds its rational cohomology by the two differential ranks. Including the multiplicities yields
$$
\begin{array}{c|rr}
 \text{systems}&s=4&s=5\\\hline
 \text{four labels}&14&23\\
 F_{41},F_{32}&96+203&0+120\\
 T_5,\ F_{51}\ \text{when present}&526&672\\
 F_{42},F_{33}&582+399&0\\
 T_6&2644&2085-26\\\hline
 \text{total}&4464&2874
\end{array}
$$

## Exactness of the five-tail count

The [Euler calculation](five.log) gives the following associated dimensions before transverse maps, with all other entries zero:
$$
\begin{array}{c|rrrr}
 m\backslash j&11&12&13&14\\\hline
 2&3&0&0&0\\
 3&0&19&0&0\\
 4&0&181&55&0\\
 5&0&0&973&16\\
 6&0&0&2085&0\\
 7&0&0&0&26
\end{array}
$$
Through five labels take the position and internal filtrations. Each associated system has at most one surviving degree by direct rank, and hence its dimension there is exact by Euler characteristic. The maximum bracket weight is 20, below the first weight 22 in degree four. The higher labels were evaluated above. Degree eleven vanishes in the total complex: the three pair classes have insertion gain three onto their image in the pair with a singleton. This is detected on that split, with zero preceding term. The negative Euler characteristic is therefore a lower bound on degree thirteen:
$$
                3-19-181+55+973-16+2085-26=2874 .
$$
It agrees with the upper bound, so degrees twelve and fourteen vanish too. This proves the asserted fixed-tail result. The other tail counts at degree thirteen vanish except possibly four, giving the global bound.

Run with Python, NumPy, python-flint and a C++20 compiler.
~~~sh
python3 -IB split.py | cmp - split.log
python3 -IB five.py | cmp - five.log
python3 -IB bracket.py | cmp - bracket.log
python3 -IB check.py | cmp - check.log
~~~
