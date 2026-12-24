# Only four or five tails at plane weight 74

Let $L$ be the Lie algebra of Hamiltonians on the formal symplectic plane, with translations included and constants divided out. Work relative to $E=-pq$, with polynomial degree minus two as weight. Let $F_s$ be the cochains with at most $s$ [horizontal tails](../plane-witt-mark.md#marking-one-transverse-argument) using the remainder polynomial of each transverse layer. Both parts of the differential preserve $F_s$ by the [tail argument](../plane-witt-incoming.md). At weight 74,
$$
 H^{13}(\operatorname{gr}_s C^\bullet(L,E))=0
                       \quad(s\notin\{4,5\}).
$$
Inside the two remaining associated complexes, only $m=4,5,6$ transverse arguments can contribute. This localizes the [degree-thirteen plane problem](../plane-thirteen-74/). The [five-tail calculation](../plane-thirteen-bound/) determines that group and bounds the four-tail group. The differential between them remains open.

Fix $s$ first. On $C_{m,s}$ denote the preserving differential by $d$ and the part raising $m$ by one by $d_\perp$. We need only the following necessary conditions on a leading term $u$ of a cocycle, with $v,w$ the next two terms:
$$
                 du=0,\qquad d_\perp u+dv=0,\qquad
                 d_\perp v+dw=0 .                                \tag{1}
$$
One can subtract an incoming $d_\perp$ of a closed cochain in the previous layer and a $d$-boundary in the present layer. All comparisons below are at the indicated tail count. The [layer ranks](../plane-thirteen-74/) work separately at each $s$ and leave only $m=4,5,6$. At $m=6$, [insertion and marking](../plane-thirteen-six/) and the [order-three equation](../plane-thirteen-jet/) give zero for $s\le3$, and $s>5$ has no slots. At $m=5$ use the [zero-tail and six-tail calculations](../plane-thirteen-five/). At $m=4$ the layer ranks leave only $s=3,4,5,6$.

## Support and active degrees

Use the [moment ring](../plane-thirteen-six/#positions-and-restrictions) in moment degree $e=37+s$. Write $M_m$ for that homogeneous system, $T_m$ for its full collision submodule and $B_b$ for the kernel of all restrictions to partitions with more than $b$ blocks. On a partition $\pi$ write $F_\pi$ for the tensor product of the collision modules on its blocks in the specified total moment degree. It is a submodule of the split moment ring $R_\pi$ in the same degree. The Čech cohomology in the ordinary positions computes active cohomology $H_A$. Use invariants for transverse permutations throughout, including the Čech orientation. A family of summands indexed by relabelings is denoted by one of its shapes.

For $m\le5$ all the following successive images are the indicated free systems, including finite internal filtrations and permutation summands:
$$
 \begin{array}{c|c|l}
 m& b&\text{shapes}\\\hline
 3&2&2+1\\
 4&3&2+1+1\\
 4&2&3+1,\ 2+2\\
 5&4&2+1+1+1\\
 5&3&3+1+1,\ 2+2+1 .
 \end{array}
$$
Use the [pair, triple and two-pair lifts](../plane-witt-blocks.md#images-with-at-least-two-positions) with the extra singleton positions free. Lift the triples first, then prescribe the two-pair restrictions independently by lifts vanishing on the triples. On two centers for $m=5$ put
$$
 F=F_{4+1}\oplus F_{3+2},\qquad
 N=B_2/T_5\subset F,\qquad Q=F/N .
$$
Here $Q$ is supported on the collision by the [resultant argument](../plane-thirteen-six/#quotients-on-two-and-three-centers). Its centered degrees are at most six. Indeed on a scalar component of internal degree $d$ the image contains the power $n_1 n_2$ of the difference, so the largest degree of a quotient piece is $d+n_1n_2-1\le6$ for either shape.

The modules $T_m,N,F_\pi$ have active cohomology in degrees $1,2,|\pi|$ respectively. For $N$ use the sequence with $F,Q$, where $Q$ has active cohomology only in degree one. Consequently, through each of these support steps for $m\le5$, the top active degree is $b$, with cohomology the active cohomology of the new image. The quotient by the step starts in active degree $b+1$. In particular one may represent classes from a step by truncation through degree $b$, retaining active cycles in degree $b$. The top projection is then a Witt cochain on its active cohomology. This follows by the functorial truncation of the [Koszul and Čech comparison](../plane-witt.md#the-preserving-differential).

At six arguments the targets used below with at least three blocks inject in degree fourteen into their split systems. Their proper refinements have at least four blocks and degree-thirteen cohomology zero by the [support tests](../plane-thirteen-six/#higher-positions). In using a projection to the split with one free singleton and a parent of size five, the quotient by $T_5$ on the parent starts in active degree two there. We treat this projection separately below.

## Insertion ranks

Let $n$ be the size of the central block. There may also be a pair at relative position $x$ with moment degree $v>0$. Set $v=0$ if absent. Let $k$ be the number of singletons at positions $x_i$ and let $z_i$ denote the $s$ tail variables. The positive Witt chains alternate separately in the singleton and the tail variables. In the map dual to adding a singleton, remove one singleton of exponent $a$, alternating over its choice. With the remaining positions renamed, insert first the field
$$
 w^{n+a}(w-x)^{2\mathbf1_{v>0}}\prod_{i=1}^k(w-x_i)
                 \prod_{i=1}^s(z_i-w)\,\partial_w.                 \tag{2}
$$
Omit the pair factor when absent. This is the [active determinant](../plane-thirteen-six/#insertion-and-marking) with all position and tail factors retained. On the source and target tops the two-transverse bracket disappears. It preserves active degree while (2) raises it by one on cochains. Choosing a nonsingleton in the new position gives zero by the moment factor. Two insertions compose to zero by alternation, the Witt wedge sign and the change of sign of the factor between the inserted positions.

For each fixed collection of nonsingleton blocks use the three successive Witt complexes with enough singletons to have $m=4,5,6$, denoted $U,V,Y$ respectively. Use zero for a missing complex. The total complex includes the two degree-one insertion maps. In the table each entry is
$$
 (\text{dimension upper bound in }H^{13}(V),\
   \text{gain into }H^{14}(Y),\ \text{gain from }H^{12}(U)).
$$
These are per multiplicity and per admissible pair assignment. Lists run in increasing internal degree of the central block. The one-pair row uses only the incoming upper-bound argument.
$$
\begin{array}{c|c|l}
 s&\text{nonsingleton sizes}&\text{entries}\\\hline
 1&2&(1,0,1)\\
 1&3&(10,5,5),(9,4,5)\\
 1&2+2&(19,14,5)\\
 1&4&(2,2,0),(3,3,0),(4,4,0),(5,5,0)\\
 1&3+2&(2,2,0),(3,3,0)\\\hline
 2&3&(11,3,8),(6,0,6)\\
 2&4&(8,7,1),(9,8,1),(10,8,2),(10,8,2)\\
 2&3+2&(8,8,0),(9,9,0)\\\hline
 3&3&(3,0,3),(1,0,1)\\
 3&2+2&(6,0,6)\\
 3&4&(9,6,3),(10,7,3),(10,7,3),(9,5,4)\\
 3&3+2&(9,9,0),(10,10,0)
\end{array}
$$
The [one-tail ranks](one.log) and [two- and three-tail ranks](later.log) use all positive even pair degrees compatible with the [multiplicities](../plane-witt-blocks.md#images-with-at-least-two-positions). For equal pairs use the ordered system and then take the exchange summand. At $s=3$ the single pair with three singletons already vanishes in degree thirteen. At $s=2$ a pair as the only nonsingleton or two pairs cannot have odd total moment degree.

The [preceding ranks](comparison.log) give $H^{13}(Y)=0$ and $H^{13}(U)=0$ on all these systems except the triple at $s=3$, internal degree one. Its one-dimensional bound in $H^{13}(U)$ has insertion gain one into $H^{14}(V)$. Thus in every row the degree-thirteen cohomology of the total complex vanishes over the test field by taking the vertical cohomology first. The complexes with their insertion maps have integral matrices before contraction. Vanishing therefore holds in characteristic zero and then through the finite internal filtration. For the single pair at $s=1$ one may end the complex at $V$. In particular a closed degree-thirteen cochain in $V$ whose insertion is exact comes from a class in $H^{12}(U)$ by the [three-complex argument](../plane-thirteen-six/#three-complexes).

## Removing the five-argument projections

Apply the previous table in descending order of the number of centers, beginning with the single pair. The four-argument classes needed in degree twelve lift from the indicated system: when lifting the single pair at $s=1$ all smaller support steps vanish in degree thirteen, and when lifting either two-center type only $T_4$ is below it, with zero degree-thirteen cohomology. The $T_4$ sources themselves map by inclusion. Projection after applying $d_\perp$ gives (2), since an active degree below the top cannot reach the target top. At two centers the target projection is to $F$ via $N$.

For an outgoing insertion from five arguments, restrict to the corresponding split at six. Its minimum active degree is the number of target blocks. Exactness in (1) therefore forces exactness after the top projection, by the split injections above. This permits subtraction of incoming classes to clear each row. When the projection to a free system vanishes, the long exact sequence gives a class from the preceding support step. At two centers it remains to deal with the kernel of the projection from $N$ to $F$.

### The two-center cokernel

At centered degrees $d=0,1,2,3$ the [joint restriction ranks](comparison.log) bound the invariant dimensions of $Q$ as follows:
$$
\begin{array}{c|rrrr}
 e&0&1&2&3\\\hline
 38&0&0&0&0\\
 39&9&18&9&0\\
 40&0&0&0&0 .
\end{array}
$$
Use [the degree-three method](../plane-thirteen-five/#five-label-support-at-zero-tails) also at the lower degrees. For the extra positions in the even cases count symmetric polynomials in three singleton differences for a pair, and unrestricted polynomials in two differences for two distinct pairs with a singleton. Equal pairs require symmetry in those two differences. The transcript gives each summand separately.

The possible kernel classes come from degree twelve on $Q$ by the connecting homomorphism. In its single-center pieces the positive Witt degree is $5-s$ and $D=37-5s+d$. At $s=1$ all remaining $D\ge36$ are covered by the [one-variable bound](../plane-ten/#positive-witt-degree-five-and-six). At $s=3$ the remaining $4\le d\le6$ are exact by the preceding ranks. At $s=2$ the only possible degrees are zero and one by the [five-label single-position ranks](../plane-thirteen-six/maps.log).

For $s=2$ restrict the outgoing map to the split $5+1$, retaining the five old labels in the first block, and divide by $T_5$ in that block. The resulting system starts in active degree three. A degree-thirteen class from $N$ projecting to zero in $F$ has a representative on $H_A^2(N)$ coming from $H_A^1(Q)$ by the connecting map. Choose this representative on the top active degree, lifting any Witt boundary used in the choice by active cycles. This is possible since $H_A^2(B_2)\to H_A^2(N)$ is an isomorphism.

Only selection of the sixth label contributes to the new top. Indeed selecting an old label first restricts the former five-label coefficient to a split $4+1$: in the old arguments the sixth weight is now zero. The old moments there reduce to the four-label moments, with the remaining position independent. This top restriction is zero because the coefficient is in the kernel of $H_A^2(N)\to H_A^2(F)$. The direct term selecting the sixth label acts by the old position polynomial and the tail factors. It acts on the sequence $N\to F\to Q$ by the same polynomial operations, so it commutes up to sign with the connecting map after adjoining the singleton.

The connecting map on the target is injective here since $F$ with the extra singleton has zero degree-thirteen cohomology by the six-argument preceding ranks. Its image in $N$ with the extra singleton injects in degree fourteen into the split quotient: the other systems have four or more positions and vanish in degree thirteen. On each centered piece of $Q$ the direct map is exactly insertion from one five-label collision to that collision with a singleton. The [map ranks](../plane-thirteen-six/maps.log) give gain one on both possible degrees. The preceding target degree twelve vanishes at every $0\le d\le6$ by [direct ranks](comparison.log), so the two-column complex proves injectivity through the filtration. This clears the projection to $N$.

### The last collision and the third equation

The five-argument term now comes from $T_5$. At $s=1$ it is already zero in degree thirteen. At $s=2,3$ use all three equations (1). We explain why a primitive at six arguments can be chosen in a way that retains the two-center marked test.

In this paragraph $B_2$ is the **six-label** support step. Its active cohomology is concentrated in degrees one and two. The quotient $M_6/B_2$ has zero first active cohomology: it embeds into the sum of the split rings with at least three blocks, and the cokernel has no degree-zero active cohomology because of the free simultaneous translation center. Thus $H_A^1(B_2)\to H_A^1(M_6)$ is an isomorphism and $H_A^2(B_2)\to H_A^2(M_6)$ is injective. Inside the actual active truncation through two, keep in degree two only cycles whose active class belongs to this image. This subcomplex computes the cohomology of $B_2$: in the moment Čech model the inclusion induces exactly these active cohomology groups, and the same restriction to the preimage of the specified active classes preserves the quasi-isomorphisms in the Koszul comparison. The [higher-position vanishing](../plane-thirteen-six/#higher-positions) at degree thirteen therefore makes the subcomplex surjective on degree-thirteen cohomology and injective on degree-fourteen cohomology in the full layer.

Represent $u$ from $T_5$ through active degree one. Then $d_\perp u$ belongs to this six-label subcomplex. Its top map selects a singleton on the collision and vanishes on every finer split, by the moment factor in (2). Hence if it is exact it has a primitive there, and any other primitive differs from such a choice by a boundary after adding a closed term there. Choose $v$ in this subcomplex, adjusting $w$ in (1) by the corresponding boundary correction.

Project the second equation to the normalized $5+1$ split. Project the third after restricting one transverse argument to a quadratic, increasing the marked tail count by one. This gives a closed degree-thirteen triple in the [three complexes on the five-label collision](../plane-thirteen-six/#three-complexes): the $T_5$ coefficient, the projected top of $v$ and a primitive of its marked image. Indeed the marked top is calculated on this projection by the direct and exchange terms, and the marked split injection in degree fourteen gives the required primitive. The cited total complex has zero cohomology in that degree. Its first component is therefore exact. This proves the required vanishing at five transverse arguments, allowing the third equation in (1).

## Four transverse arguments

At $s=3$ the one-pair systems with one, two and three singletons have the following [additional ranks](comparison.log) in total degrees twelve and thirteen on the first two systems:
$$
 \begin{array}{c|rrrrr}
 m&\dim&\text{in}&\text{out}&\text{insertion gain}&\text{kernel bound}\\\hline
 3&276&18&249&9&0\\
 4&996&148&826&13&9 .
 \end{array}
$$
The two outside systems have zero degree-thirteen cohomology. The classes from three arguments lift since $T_3$ in degree thirteen has $q_0=5$ and $D\le32$. The middle projection is therefore exhausted by incoming classes. The other possible degree-thirteen contribution is the triple with one singleton. Represent it through active degree two. In (1) choose $v$ through active degree three, since the only higher step at five labels is the pair with three singletons, zero in degree thirteen. Projecting the second equation to the triple with two singletons and the third to the triple with three singletons gives the closed triple for $s=3$ in the table. For the last projection use the split injection at six arguments. Vanishing of the total complex forces its first component to be exact. The two-pair and one-position systems give zero in degree thirteen, finishing $s=3$.

At $s=6$ the only four-label contribution is the triple with a singleton in internal degree one. The [rank calculation](comparison.log) gives $25-4-20=1$ per copy from the three-label collision in degree twelve at that order, with gain one onto the singleton system. There is no preceding degree-thirteen contribution on the three-label collision. The two-column comparison exhausts the four-label group. This proves the asserted restriction on $s$.

## Replay of the maps

The [transfer](transfer.py) uses the [positive Witt contraction](../plane-witt.md#translation-and-the-small-witt-calculation) over the field of 251 elements. To keep the computation small, write $L_j$ for the coefficient map in (2) inserting $e_j$. If $\rho_i$ is the action on the output coefficients of this dual map and $\rho'_i$ that on its input, then
$$
 L_j\rho'_i=\rho_i L_j+(j-2i)L_{j-i},\qquad L_l=0\quad(l\le0).
$$
This follows by applying the chain identity to one Witt entry and using $[e_{j-i},e_i]=(2i-j)e_j$. The term acting on the inserted field alone vanishes by the same identity with no entries. In the lifted bracket representative move each action to the left of $L_j$ by this rule. Project after insertion using the same negative bracket primitives and action boundaries as for the ordinary transfer. From bracket weight $r$ to weight $k$ a remaining operator word of weight $a$ multiplies $L_{k-r+a}$. The code groups equal prefixes of these words. Each selected input cycle is lifted and checked in the original complex. The projected images have zero reduced boundary. The replays additionally compare with full insertion and projection on selected cycles before reordering.

Use Python, a C++20 compiler, NumPy and python-flint.
~~~sh
python3 -IB one.py | cmp - one.log
python3 -IB later.py | cmp - later.log
python3 -IB comparison.py | cmp - comparison.log
~~~
