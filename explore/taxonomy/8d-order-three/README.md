# The eight-dimensional supercharge at order three

In the holomorphic twist on $\mathbb C^4$, the twelve rooted-tree weights are uniquely determined over $\mathbb Q$. In the [original graph order](../qn-holomorphic/rgraphs.py) they are
$$
\left(-\tfrac12,-1,-\tfrac12,-1,-1,-\tfrac12,-\tfrac12,-1,
      -\tfrac12,-\tfrac12,-\tfrac18,-1\right).
$$
For every finite-dimensional complex Lie algebra with a nondegenerate invariant symmetric bilinear form, the coefficient of $\hbar^3$ in $Q^2$ vanishes on every polynomial in $c,\gamma$ and their holomorphic derivatives. Each input letter can carry its own derivative multi-index. The calculation uses the odd cotangent theory, its ordered Wick rule and $I_\Gamma=(-1)^{n(n+1)/2}K_\Gamma$ for a graph with $n$ loops. [Theory](../qn-holomorphic/theories.py) · [Wick rule](../qn-holomorphic/wick.py)

## The twelve rational equations

Use the thirteen matrix units $E_{12},E_{23},\ldots,E_{12,13},E_{13,1}$ in $\mathfrak{sl}_{13}$ with the trace form. Read the word **ddssdssdsssss** in cycle order. Each d supplies the color of one linear trace of the even field $\gamma$. Each s supplies an output plane wave. The first eight waves are odd ghosts, the ninth is $\gamma$. The nine digits in each row of [the certificate](rank.json) select their momenta from the four coordinate basis covectors in order $0,1,2,3$.

For each of the twelve third-order graphs $\Gamma$, the column is the sum of the two matrix elements of $\widehat Q_0\widehat Q_\Gamma$ and $\widehat Q_\Gamma\widehat Q_0$. The right side is the negative of the six one-loop/two-loop compositions with their established weights. Each row includes all thirty separate rational values and its scale factor. The twelve integer rows obtained by clearing their denominators and dividing by their individual greatest common divisors give
$$
\det=4346636964906063768108537426950861611823923200,\qquad
\operatorname{rank}=12,\qquad
\operatorname{rank}_{\mathrm{augmented}}=12 .
$$
Solving gives $\kappa_\Gamma=-1/|\mathrm{Aut}\,\Gamma|$. Every row has zero residual. For one additional functional with four consecutive input colors the only surviving terms, in increasing outer loop order and before multiplication by the two graph weights, are
$$
\frac{143333}{41472000},\qquad
\frac{91}{69120},\qquad
-\frac{10211}{207360},\qquad
\frac{283489}{13824000}.
$$
Their respective weights are $-1/2,-1/4,-1/4,-1/2$. [Rational system and additional functionals](rank.py)

## Integration of the original graphs

In every third-order graph the eight bivalent vertices carry the eight outgoing momenta. Their maximal chains have five resistances $R_1,\ldots,R_5$. Chains 1 and 2 run from the first trivalent vertex to the root, chains 3 and 4 from the second to the root, and chain 5 from the first vertex to the second. The [series column operation](../../circuit-general/series-fibres/DERIVATION.md) replaces the columns of each chain by its mean current column and each successive column difference. At vertex $v$ on chain $j$ the difference is the cycle column of that chain tensored with the source $\lambda_v$. At fixed resistances its contribution to the two terminal sources is $\sigma\lambda_v$ and $(1-\sigma)\lambda_v$, where $\sigma$ is the fraction of chain resistance after $v$ in traversal order.

Write $\lambda^s_1,\lambda^s_2$ for the resulting two non-root terminal sources. With $R_{12}=R_1R_2/(R_1+R_2)$ and $R_{34}=R_3R_4/(R_3+R_4)$ choose the projective section $R_{12}+R_{34}+R_5=1$. The averaged currents toward the root through the two parallel pairs are
$$
Y_{12}=(1-R_{12})\lambda^s_1+R_{34}\lambda^s_2,\qquad
Y_{34}=R_{12}\lambda^s_1+(1-R_{34})\lambda^s_2 .
$$
Consequently
$$
Y_{12}\wedge Y_{34}=R_5\,\lambda^s_1\wedge\lambda^s_2,\qquad
U=(R_1+R_2)(R_3+R_4)(R_{12}+R_{34}+R_5),
$$
where $U$ is the determinant of the cycle resistance matrix. In the cycle basis consisting of the two parallel-pair cycles and the cycle through chain 5, the five chain columns are
$$
(1,0,-1),\quad(-1,0,0),\quad(0,1,1),\quad(0,-1,0),\quad(0,0,1).
$$
Omit the averaged fifth column. Extract the conductance fractions $w,1-w$ from the first pair, with $w=R_2/(R_1+R_2)$, and the corresponding fractions from the second pair. Adding columns within each pair leaves $Y_{12}$ in the first cycle row, $Y_{34}$ in the second, and $Y_{12}\wedge Y_{34}$ in the third. The last expression cancels the cofactor divisor $R_5$. For the first pair, whose chain lengths are $\ell_1,\ell_2$, the resistance Jacobian is $R_{12}/[w(1-w)]^2$. Its product with $U^{-4}$, the series Jacobians and the extracted fractions contributes
$$
R_{12}^{\ell_1+\ell_2-5} w^{4-\ell_1}(1-w)^{4-\ell_2}.
$$
The second pair gives the same formula with indices 3 and 4. Chain 5 contributes $R_5^{\ell_5-1}$. Every exponent is nonnegative on all twelve graphs. The remaining source columns are polynomials in the original chain fractions and in the triangle coordinates. Integrating a barycentric monomial of powers $k_0,\ldots,k_m$ on the ordinary $m$-simplex gives $\prod_{j=0}^m k_j!/(m+k_0+\cdots+k_m)!$. All orientations include the original edge permutation, the omitted-column sign and the permutation moving the fixed columns to the front. A unimodular cycle-basis change contributes its determinant to the fourth power.

For the two-loop three-chain graph take $w_j=(1/R_j)/(1/R_1+1/R_2+1/R_3)$. Its measure after the cofactor and series reduction has factor $\prod_{j=1}^3w_j^{4-\ell_j}$. The retained averaged columns contain the same effective terminal source in the two cycle rows. For the one-loop pentagon the four fixed columns give the source determinant and the measure is the ordinary four-simplex measure. [Kernel and moment implementation](kernels.py)

The three-loop answers have 7,252 determinant products in total. The separate counts are $225,225,225,585,585,1521,420,585,420,1092,784,585$. For two positive-loop operators the inner polynomial is evaluated at the **outer spoke current before integration**. Its degree in this attached source is at most the inner loop number, since each source occurs at most once in a four-by-four determinant. Two-loop outer graphs therefore require first moments, one-loop outer graphs require moments through degree two. The [independent controls](controls.py) compare 48 integrals and 48 signed densities with the native integrator and the original grounded Laplacian. They also obtain the inner polynomial by finite differences and integrate it in the native chart for twelve distinct marked compositions. [Exact control values](controls.json)

## Polynomial identity on undifferentiated inputs

If the outer graph consumes one inner output, cutting that edge leaves two rooted commutators. Contracting them by the trace pairs two associative words. A product of the thirteen distinct matrix units has trace one precisely in cyclic order. An original spectator would pair with an output by the trace of two distinct units from this cycle, which vanishes. Expanding each bracket as $[X,Y]=XY-YX$ and testing complementary intervals of the cycle enumerates exactly the connected color assignments. The vertex and left-derivative signs follow the native Wick order. With the trace form identifying the two color copies, a cubic vertex equals the ordinary alternating color tensor times $(-1)^j$ when its even field occupies position $j=0,1,2$. The classical vertex retains its factor $1/2$. [Color assignments](cycle.py) · [Integrated compositions](compositions.py)

Every cyclic ordering of four input and nine output colors is represented by one of $\binom{13}{4}/13=55$ binary words, up to relabelling the external slots and graded permutation. Every coefficient is a sum of products of three determinants of four external momenta. Each determinant uses the four holomorphic coordinates in their original order. With the first output chosen even, the 55 sums contain 970,940 nonzero terms after collecting identical determinant products. To reduce them, put the four labels in each determinant in increasing order and its three columns of labels in lexicographic order. If a row decreases between adjacent columns, alternate the tail of the first column and the head of the next through their first decreasing row. This alternates five covectors in four dimensions, hence gives zero. Solving for the original pair expresses it in lexicographically smaller pairs. All 1,043,666 reductions terminate with zero coefficients. This proves the identities for all nine momenta, including dependent choices. [Exact reductions](ward.py) · [All 55 polynomial certificates](ward.json)

The odd cotangent cubic vertex has one even field. On a connected color tree, after internal contractions precisely one external bulk leg carries that field. It can occur at any of the nine output positions, or at any input spoke whose original letter is then a ghost. The [marked-leaf replay](markings.py) checks every placement on every cyclic ordering. Relative to the first output, moving the even field to output $j$ multiplies each collected coefficient by $(-1)^j$, with output positions counted from zero. All four input placements have relative sign $+1$. Rooting at the distinguished external leg turns each cyclic trace into the coefficient of an ordinary associative word in the other twelve labels. Every such coefficient vanishes by the preceding reduction. The embedding of the free Lie algebra into its tensor algebra then gives the same identity after substitution in any metric Lie algebra. [Marked coefficients](markings.json)

If the outer graph consumes two inner outputs, the combined color graph has one cycle. Each internal edge pairs one even with one odd field. Each vertex must put its even leg toward the cycle, with two choices of orientation on the cycle itself. Both orientations have identical ordinary color contraction and momentum kernel. To compare Wick signs, label each removed odd letter by its edge and each surviving odd letter by its output slot. Their deletion order is fixed. Reversal of a cycle of length $m$ cyclically permutes the $m$ odd cycle labels in the initial vertex word, with sign $(-1)^{m-1}$. At each vertex switching two adjacent candidate legs changes the sign of the cubic vertex. Switching the two outside legs moves the odd cycle label across the third odd leg. Either switch contributes a further minus, so the total relative sign is $(-1)^{m-1}(-1)^m=-1$. The 2,052 ordered double contractions at order three also cancel in the explicit parity calculation. The argument applies to an individual unicyclic rooted graph as well.

With three or more consumed inner outputs the number of internal edges exceeds the number of available even bulk fields. With no inner output consumed the two odd operators act on disjoint letters, giving equal terms with opposite Koszul signs on reversing their order. Unused original letters factor out with their graded permutation sign. These cases exhaust the coefficient of $\hbar^3$ on undifferentiated inputs.

## Independent derivatives on the input fields

The invariant form identifies the adjoint dual with the adjoint. Under this identification the odd cotangent Lie algebra is $\mathfrak g\otimes\Lambda[\theta]$, where $\theta$ is one odd coordinate. The pairing on its second factor is Berezin integration of the product. Its diagonal kernel reproduces each polynomial $F$ in one odd variable:
$$
\int d\theta'\,(\theta'-\theta)F(\theta')=F(\theta).
$$
The heat operator acts on the four ordinary complex coordinates. The propagator is obtained by applying the antiholomorphic gauge-fixing operator and integrating heat time, so it retains the same odd diagonal kernel. At cubic vertices the bracket multiplies the odd-coordinate polynomials. On an internal cycle of length $m$, the differences $\theta_j-\theta_{j+1}$, with $\theta_{m+1}=\theta_1$, sum to zero. Their exterior product therefore vanishes, including for a tadpole and for a marked heat edge. This holds at positive heat times, before taking a collision limit. The surviving pure-interaction tree collision is the single edge. On three colors $X,Y,Z$ it gives
$$
[X,[Y,Z]]+[Y,[Z,X]]+[Z,[X,Y]]=0 .
$$
Thus all pure-interaction terms in the quadratic heat-kernel identity vanish. The faces containing the local insertion $\mathcal O$ give the nested operators. At order three both nested operators together use eleven cubic vertices, and their four possible loop splittings give
$$
(Q_0Q_3+Q_1Q_2+Q_2Q_1+Q_3Q_0)\mathcal O=0.
$$
The quadratic identity is the one for holomorphic graph integrals on $\mathbb C^d$, specialized here to $d=4$. [Wang, quadratic relations](https://arxiv.org/abs/2401.08113) · [Insertion identity](../../../sources/LLC_main.tex#L2732-L2766)

To identify the operators in this equation, remove the insertion from an admissible graph. If its bulk had several components, apply the sparsity bound to each component together with the insertion. For a component with $V$ bulk vertices this bounds three times its edge count, including its spokes, by $4V-1$. Summing and using the full graph equality $3|I|=4(3n+1)-1$ forces a single component. Any cycle in it vanishes by the odd diagonal calculation. The remaining graphs have $3n+1$ cubic vertices and $n+1$ spokes. The rooted-tree enumeration gives one, three and twelve classes at orders one, two and three. The ordered Wick expansion attaches one scalar weight to each class before any external fields are chosen. In the project's one-loop convention the pentagon weight is $1/2$. The independent order-two system has determinant $423428702054177/32400$ and fixes the three weights to $(-1/2,-1,-1/6)$. With these lower orders, the twelve-column minor above fixes every third-order weight. [Rooted enumeration](../qn-holomorphic/rgraphs.py) · [Order-two matrix](jets.json) · [Order-three matrix](rank.json)

For an original spoke $e$ let $z_e$ be its holomorphic displacement and $y_e$ its current. In the four ordered holomorphic coordinates, displacing just this spoke multiplies the integrand by $\exp(-y_{e,a}z_e^a)$, where $a$ contracts the covector with the displacement vector. Thus $-\partial/\partial z_e^\mu$ inserts the current component $y_{e,\mu}$ for coordinate $\mu$. A finite word of such derivatives inserts their product on the chosen spokes. The one-, two- and three-loop charts above express all these currents as bounded polynomials on products of closed simplices, so each coefficient integrates term by term. In a composition, the cut source of the inner kernel is the outer spoke current at its integration point. A derivative on a classical input acts by the ordinary product rule on its two outputs. These operations preserve the odd diagonal factors and the graph weights. Applying the insertion identity to each such local polynomial proves the displayed equation for independent input jets. [Kernel convention](../../../code/htk/CONVENTIONS.md#2-reduced-kernel) · [Original spoke currents](kernels.py)

The jet replay checks a marked integral directly in each of the twelve graphs and evaluates three full rational Ward rows. For the order-three row with coordinate derivatives on input slots 0 and 2, the four nonzero terms, with their weights and in increasing outer loop order, give
$$
-\frac{1431795544733}{304819200000}
-\frac{105870889}{45158400}
+\frac{824169551}{1016064000}
+\frac{1899173180183}{304819200000}=0 .
$$
The second third-order row differentiates one input twice and a second input once. [Ordered compositions and exact values](jets.json) · [Replay](jets.py)

## Replay

Run from this directory with Python, NumPy, NetworkX, SymPy and python-flint.

~~~sh
python rank.py
python controls.py
python ward.py
python markings.py
python jets.py
~~~

## Weights at every order

The [all-order sign calculation](all-orders-sign/REPORT.md) now derives

$$
\epsilon_n=(-1)^{n(n-1)/2},\qquad
\kappa_\Gamma=\frac{(-1)^{n(n-1)/2}}{|\operatorname{Aut}(\Gamma,r)|}.
$$

The proof computes the original marked exterior determinant, graded edge order, Gaussian normalization and classical slot factor. Its independent exact replay covers every rooted class through order four: 1,259 nonzero marked identities, 18,210 physical parity comparisons and all 63 fourth-order weights. At order four those weights sum to $35+25/2+1/4+2/8=48$. The analytic all-order quadratic consequence retains its [drv] status; direct evaluation of every higher-order kernel is not claimed. [Proof](all-orders-sign/PROOF.md) · [Complete certificate](all-orders-sign/checks.json) · [Independent review](../../../notes/reviews/2026-12-08-eight-dimensional-sign-review.md)
