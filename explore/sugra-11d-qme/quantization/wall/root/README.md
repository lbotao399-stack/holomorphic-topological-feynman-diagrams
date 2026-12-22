# A bracket-square resolution for a single root factor

Use the [positive gauge complex](../current.md) at a point. On a single root $\mathfrak{sl}_2$ let $G$ consist of the nonconstant invariants. Its gauge cohomology at counts two and three is one closed two-form current with all its jets and zero, respectively. The next three statements are
$$
\begin{aligned}
 H^4(G)&=\operatorname{Sym}^2 H^2(G)/
  \{\text{jets of the pointwise }(2,2)\text{ product}\},\\
 H^5(G)&=0,\\
 H^6(G)&\longrightarrow \{\text{Cartan cochains of length six}\}
             \quad\text{is injective}.
\end{aligned}
$$
These hold in every derivative degree. In the quotient the jets act by total derivatives of the product. In particular they leave its exterior four-form. The last map uses restriction, on which the gauge differential is zero.

## Resolving the colour relation

First use ordinary letters $V$, their free Lie algebra $L$ and $C_2=(\operatorname{Sym}^2L)_L$. Denote the class of two Lie words by $\langle u,v\rangle$. Use the [invariant metric](../current.md) to evaluate this class. In an orthonormal basis the bracket is $\kappa$ times cross product. The bracket-square identity gives a relation with two components in $C_2\oplus\operatorname{Sym}^2 C_2$,
$$
 \langle [u,v],[w,z]\rangle
 -\kappa^2\big(\langle u,w\rangle\langle v,z\rangle
             -\langle u,z\rangle\langle v,w\rangle\big).
$$
Each component is alternating in each of the two pairs, symmetric between them and zero on the exterior fourth power. The last property is Jacobi and metric invariance for the first component. Thus the source is $S_{(2,2)}L$. Acting on all inputs by one Lie element gives zero by diagonal invariance, so the source descends to $M=(S_{(2,2)}L)_L$. All maps commute with substitution of Lie words, hence with the gauge differential after graded substitution. Write $G'$ for the image of metric evaluation.

At lengths through eight there is an exact sequence
$$
 0\longrightarrow M\xrightarrow{f} C_2\oplus\operatorname{Sym}^2 C_2
 \longrightarrow G'\longrightarrow0 .
$$
The only missing colours of $G$ at these lengths are the fully symmetric invariant at each of six and eight. To see the image, use the orthogonal invariant theorem in three dimensions. At odd lengths a spanning set consists of one alternating three-tensor times pairwise metrics, by contracting pairs of alternating tensors. A trivalent vertex times a metric is a sum of connected metric trees by the [five-letter minor](../small.py), which exhausts the six-dimensional invariant space. Apply this to a vertex of the tree and an unused metric repeatedly. Thus $C_2$ covers every odd length. At even lengths metric pairings span and pairwise switches connect all pairings. Each difference of two pairings related by one switch is a bracket square times the other metrics up to a nonzero scalar. The same trivalent calculation puts it in $C_2$. At four the symmetric part occurs in the double metric. At even lengths above four every term in the indicated source uses a bracket and vanishes on coincident arguments. This proves the image assertion.

Here are the multilinear dimensions. The first column after the length is before diagonal coinvariants.

| Length | $S_{(2,2)}L$ | $M$ | $C_2$ | $\operatorname{Sym}^2 C_2$ | $G$ |
|---:|---:|---:|---:|---:|---:|
| 4 | 2 | 2 | 2 | 3 | 3 |
| 5 | 20 | 10 | 6 | 10 | 6 |
| 6 | 170 | 50 | 24 | 40 | 15 |
| 7 | 1470 | 280 | 120 | 196 | 36 |
| 8 | 13538 | 1778 | 720 | 1148 | 91 |

The diagonal action by one letter
$$
                V\otimes S_{(2,2)}L\longrightarrow S_{(2,2)}L
$$
is injective through **nine** letters. The [character check](verify.py) computes the multiplicities of its domain by [Jacobi–Trudi](../kernel/characters.py) and checks the [list of columns](action.txt). Each record gives length, the two row lengths of $(2,2)$, highest shape, source multiplicity, number of columns and one prescription for each column. The [action test](action.cpp) alternates each column of the highest shape on consecutive labels $1,\ldots,h$ for column height $h$. Following the zero-based permutation after the slash, reserve the first letter for the action and cut the remainder into four right-nested Lie words of lengths given before the slash. On the two skew pairs evaluate a product of two determinants using the same two linear forms on associative words. This vanishes on the exterior fourth power. Sum over bracketing the reserved letter onto each word. The test has 1145 independent columns across all 68 highest shapes counted by length, modulo 1009. Thus the action on each source multiplicity space has full rank in characteristic zero.

For the relation test the dimension before coinvariants is twice the unsigned Stirling number of the first kind with four cycles. Indeed partition the labels into four sets and take a right-nested Lie basis ending on the greatest label in each set, followed by a basis of two pairings of the four words in the Schur summand. The action just proved subtracts the previous such dimension times the current length. The [relation test](relation.py) evaluates $f$ on those two pairings. It expands brackets in associative words, traces each cyclic word and keeps coefficients whose cyclic order has the greatest letter immediately before the least. It separates unordered products of traces by the two disjoint letter sets. Replacing $\kappa^2$ by one **in this rank test** rescales the entire second summand by a nonzero number. The ranks modulo 1009 are $2,10,50,280,1778$, exhausting $M$. The metric dimensions are $(q-2)!$ at length $q$ and their symmetric convolution. The dimensions of $G$ follow from spin-one tensor products. Subtracting the rank gives exactly the stated image in every length, proving exactness. No injectivity of $f$ at nine is used.

## Gauge cohomology of the relation

Resolve the diagonal coinvariants of $M$ by Lie chains as in the [two-row calculation](../../../../type-i/exceptional/fifth.md#the-two-row-piece-after-integration), first at a point. In total degree use gauge count minus chain degree. Write $A_i$ for the first jets and $T_i$ for translation. The corrected operators $T_i-\iota_{A_i}$, where $\iota$ inserts the suspended first jet, commute with the sum of the chain and gauge differentials as in that calculation.

Take gauge cohomology first. The free differential Lie algebra has cohomology the abelian odd space of first jets by the tensor cobar and Poincaré–Birkhoff–Witt calculation. The Schur summand on first jets still has type $(2,2)$ because transposition fixes it. The suspended first jets are even, so all chain degrees give symmetric powers on five directions. Every term has total degree four. This page exhausts the resolved cohomology. Moreover applying a monomial in the five corrected translations to the initial Schur summand gives precisely the corresponding monomial in the suspended first jets up to sign in highest chain degree. These classes thus give a free module over the total translations. Augmentation takes them to the ordinary derivatives of the initial Schur summand.

For the opposite filtration take gauge count first. At fixed count, the free Lie algebra has homological dimension one, and degree-one Lie homology is the kernel of the single-letter action. By the action proof this kernel starts no earlier than count ten, hence total degree nine. The kernel of augmentation therefore has no cohomology below degree nine. Both filtrations are finite at fixed derivative weight. In particular $M$ has the stated free module in degree four and zero cohomology in degrees five through seven.

In $C_2\oplus\operatorname{Sym}^2 C_2$ only gauge degrees two and four have cohomology, by the [cyclic hook calculation](../current.md#relative-colour-calculation). The first component of $f$ gives zero on cohomology in degree four. Its second gives the pointwise $(2,2)$ product by the two metric pairings. This product map is nonzero on the irreducible summand and injective even with total derivatives. Indeed at fixed total momentum $K$, substitute the two closed forms $p\wedge u$ and $(K-p)\wedge v$ with independent covectors $p,u,v$. The term quadratic in $p$ tests both skew pairs on the same $p$. If zero identically it imposes skewness also between the first positions of the pairs by polarization. Together with the original skewness this requires a four-form, which has zero intersection with $(2,2)$. Since $K$ is arbitrary this proves independence for every total derivative.

For a cocycle of degree $q=4,5$ lift to the metric source. For $q=6$ do the same when its Cartan value is zero, since this excludes the missing symmetric colour. The differential of the lift has the form $f(u)$ with $u$ of degree $q+1$. Injectivity of $f$ at $q+2\le8$ makes $u$ closed. The vanishing just proved removes $u$ by a correction through $f$. Hence the metric source surjects on these classes, and its only nonzero contribution in this range is the two-current product in degree four. A boundary there lifts through the metric source in degree three. The difference then comes from a closed element of $M$ by injectivity at five. This proves the cohomology assertions, including the stated kernel.

## Seven and eight active factors

At determinant order eight, after restriction to the commuting root algebras and projection onto any seven or all eight active factors, **every gauge-closed seventeen-letter term is a gauge boundary**, including in the integrated complex with the three vector spectators.

At a point tensor the positive complexes over the ground field. There is no degree-seventeen term in cohomology. On seven factors the excess over fourteen is three, and on eight the excess over sixteen is one. Both require a factor in degree three or five. To pass to integration resolve the five translations. Positive translation homology before gauge cohomology vanishes by the [weight bound](../current.md#integration-and-gradient-shifts). Taking gauge cohomology first, on the total degree-seventeen diagonal only point cohomology of gauge counts $17$ through $22$ can occur. Each product there has at least three degree-two factors, since all other factors have degree at least four. These three closed two-form modules alone are free over their total momentum. Indeed their total syzygy order is six, giving zero positive Koszul homology in five directions, which implies graded freeness by lifting a homogeneous basis modulo the momentum ideal. Tensoring with any remaining factors preserves freeness over the new total momentum by a linear translation of variables. Hence no positive translation homology contributes on that diagonal. Taking invariant projections is exact.

This vanishing requires gauge closedness itself. It does not give a primitive with prescribed Weyl-compatible Cartan values, nor does it remove a nonzero vector variation of an eighteen-letter term.

Run [replay.sh](replay.sh) with Python 3 and C++17 for the [integer checks](replay.log).
