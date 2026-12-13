# Separation of crossings for a translated bend and for three straight lines

This is an independent heat-integral check of the large-translation limits. It uses the [same full exterior propagator](../../explore/line-defects/4d-cs-crossing/individual-bulk/remaining_topologies.md) as the straight crossing. The [replay](2026-12-13-bend-limits.py) and [rank checks](2026-12-13-bend-limits.json) include the extra graphs allowed by curvature. The proof below works at each fixed order. Its constants need not be uniform as the order increases.

## Geometries and statement

Use distinct fixed spectral values for the lines. At a given order allow arbitrary finite holomorphic derivatives of the individual endpoint kernels, with bounded coefficients along each line which agree with the prescribed constant coefficients on each straight end. This includes a bounded formal spectral shift constant on each end, expanded at its fixed spectral value. Use arclength on each oriented line.

* One line is horizontal. The second is a smooth embedded rounded V, made of two nonparallel upward rays outside a bounded transition, with the bend translated by vertical distance $L$. The two rays have nonzero vertical components. For example they can point along $(-1,1)$ and $(1,1)$. Write the signed displacement of the bend as $+L$ or $-L$, with $L>0$.
* Alternatively take three straight lines with pairwise nonparallel fixed directions. Translate them so that their three pair intersections recede from one another, with minimum separation $d\to\infty$. For example a transverse shift of one line by $L$ while the other two are fixed gives $d$ bounded below by a positive multiple of $|L|$.

For the upper bend the limit is the identity. For the lower bend the limit is the ordered contraction of the two isolated straight crossings at the actual oriented tangents, with the corresponding jets on their ends. For the three lines the limit is the ordered contraction of their three pair crossings. Order the blocks separately along each Wilson line. Where a single order respects each of these orders, this contraction is ordinary multiplication in that order. This statement keeps the individual tensor factors even if an orientation is reversed.

In each case, for any fixed $0<\delta<1$, the error in each coefficient is bounded by a constant times $L^{-\delta}$ or $d^{-\delta}$ respectively. The estimate uses the heat prescription with the spectral Gaussians integrated before spatial absolute values. No interchange of conditionally convergent real-space integrals is needed. This establishes the separation limits. A comparison between different finite positions also needs a deformation identity.

## 1. Spectral integration

Take compact positive Schwinger intervals at first. Each ordinary edge has heat variable $t_e=\lambda_e^2$, radial measure $t_e\,dt_e$ and the usual two-form numerator. Write $\Delta X_e$ for the difference of the **horizontal** positions, in $\mathbb R^2$. A same-line direct edge has zero pullback, including all its holomorphic derivatives. Vacuum components are omitted. A connected component meeting just one line has zero integrated contribution. To see this keep all Wilson positions fixed, including any ordering conditions. With $v$ bulk vertices and $l$ line slots there are $h=(3v+l)/2$ propagators. Exactly $v$ terms have to supply a barred differential. Each of the other $h-v=(v+l)/2>0$ numerators contains a barred spectral difference. The centered spectral Gaussian about that one line value has zero moment on any such product. Holomorphic derivatives only insert additional barred factors. This argument works even with a finite Wilson box and even on the curved line. We can therefore treat graphs in which every component joins at least two lines.

For fixed positive heat variables the remaining barred products evaluate at the harmonic means of the spectral variables, as in the [two-line estimate](2026-12-13-angular-regularization.md). Here is the extension to three lines. Identify endpoints with the same imposed spectral value for this electrical calculation. Elimination of a bulk vertex of incident conductances $c_i$ adds $c_i c_j/\sum c_i$ between each pair of its neighbors. The minimized energy of the network is consequently
$$
 \mathcal E=\sum_{i<j} c_{ij}|z_i-z_j|^2,\qquad c_{ij}\ge0
$$
in the prescribed spectral values $z_i$. There is an exponential $e^{-\mathcal E}$. Write $\Delta_e$ for an edge difference of the harmonic means and let $\epsilon=\min_{i\ne j}|z_i-z_j|>0$. Then
$$
 |\Delta_e|\le \max_{i,j}|z_i-z_j|,\qquad
 t_e|\Delta_e|\le \sum_{i<j}c_{ij}|z_i-z_j|\le\mathcal E/\epsilon .
$$
The first bound follows from convexity. For the second rotate the complex plane so the chosen difference is real positive. Cut the network at a real potential strictly between the two endpoint values and distinct from every vertex value. Every descending current contributes positively. The total crossing current is the sum of boundary currents on the high side, bounded as displayed by eliminating the bulk vertices. The zero difference is immediate.

A holomorphic derivative inserts a signed factor $t_e\overline{\Delta_e}$. Absorb all such factors by reserving part of the spectral exponential. On edges of scale at least one a barred numerator gains $\lambda_e^{-2}$ by the same estimate. On any component of an edge subset with $h$ edges and $v$ bulk vertices, the minimum number of barred numerators is $h-v$ if the component meets a line, $h-v+1$ otherwise. These bounds follow from the maximum number of independent barred differentials. They apply to all nonzero terms of the exterior product, including its ghost contractions.

## 2. Horizontal volumes, without assuming linear coordinates at the bend

Order edges by decreasing $\lambda_e$. In a shell numbered $j=1,2,\ldots$ all horizontal differences satisfy
$$
 |\Delta X_e|\le j/\lambda_e ,
$$
and at least one exceeds $(j-1)/\lambda_e$ for $j>1$. The horizontal Gaussian supplies $e^{-(j-1)^2}$. Horizontal numerator factors cost at most $C j/\lambda_e$ each, including tangent coefficients in arclength coordinates.

For a prefix of the edge order, include isolated points as components. A component can be treated as having two free horizontal coordinates if it has no line point, one if all its line points are on the same line, and zero if they are on different lines. Call the sum of these numbers its horizontal freedom, summed over components. In a merger at radius $r=j/\lambda_e$ use a volume factor $C r^b$ where $b$ is the loss of freedom. This gives an upper bound, with the following qualification. When two distinct lines first meet in a merger, the bound $C r^2$ is allowed to become $C r(1+r)$ for the rounded line. This only loses a power on a **mixed** strong prefix, where the spectral exponential is available.

Here is a direct verification of the bound. Represent a free component by the position of one of its bulk vertices or by one arclength on its unique line. Bound its remaining volume uniformly at each such position. For a component with no freedom bound its total volume. On merging, the representative distances are at most the number of points times $r$, since earlier edges have no larger allowed radius.

* A free bulk position next to any chosen representative has available area at most $C r^2$. A free line position next to a chosen representative has available length at most $C r$. The latter also holds for the bend since arclength distance is at most a constant times chord distance. This follows near the diagonal from the unit tangent, on compact separated sets from embeddedness, and at infinity from the two fixed rays.
* Two distinct straight-line parameters with positions at distance at most $C r$ have joint area at most $C' r^2$ by transversality. For the horizontal line and the bend, the length of bend in the strip of height $2Cr$ is at most $C'(1+r)$, by the bounded transition and the nonzero end slopes. For each such position the horizontal parameter has length at most $2Cr$.
* Two already constrained components can be integrated separately, dropping the new constraint. An edge within one component needs no merger. In particular no inverse power is charged for joining two already rigid components.

This proves the bounds inductively. There is no constant depending on the displacement, or on tangent transversality inside the compact transition. For the spectral Gaussian volume use independent incidence rows in the same greedy order. Each bulk-only component has one free complex translation, each component meeting a line has none. The resulting **combined** rank contribution of a prefix component with $v$ bulk vertices and $l$ line positions is
$$
 R=4v+l-
 \begin{cases}
 4&\text{bulk alone},\\
 1&\text{one line},\\
 0&\text{two or more lines}.
 \end{cases}
$$
In particular, each horizontal loss of freedom and each selected spectral real row supplies one inverse scale, apart from harmless powers of $j$ and the mixed qualification above.

## 3. The borderline case introduced by curvature

Use logarithms of the scales with the number one inserted into the decreasing order. A gap above one scales its whole prefix together. A gap below one shrinks its entire suffix. For a strong prefix component of $h$ edges with $b$ barred numerators the excess over growth is
$$
 R-3h+b
$$
because $t\,dt$ contributes four scale powers. A mixed component joining two distinct line values at a minimum scale $\lambda$ has $\mathcal E\ge\epsilon^2\lambda^2/h$ from a path between them and the sum of squared drops along that path. This handles every gap with mixed prefix, including the loss allowed in Section 2. The number of scales is finite.

A bulk-only component with at least one edge has excess at least $3v-3-2h\ge1$ by the full exterior dilation bound. A one-line component has excess at least
$$
 3v+l-1-2h .
$$
For a straight line this is at least one. On the rounded line, each nontrivial one-line component has at least one free flag since every full component crosses. Thus $3v+l-2h\ge1$, and the excess can be zero. This is a real difference from the straight-line count.

When $2h=3v+l-1$, the internal product for the **tangent** line vanishes identically. Indeed the relative partial dimension after the common tangential translation is $3v+l-1$, and the simultaneous dilation of weights $(1,1,2)$ in the horizontal and barred directions annihilates each factor. The actual curved product gains one small-distance power as follows. A component in this prefix has diameter at most $D=Cj/\lambda$, with $\lambda$ the smallest prefix scale. For sufficiently small $D$, work in the orthonormal frame tangent at one of its line points. In this frame the curve in the component has graph $y=f(x)$ with $|f'|\le C'D$, since the curvature is bounded and all relevant arclengths are within $C''D$. Freeze this frame in the pointwise comparison. Straighten the line by $(x,y)\mapsto(x,y-f(x))$ on **all** vertices of the component, extending the graph over the horizontal range of these points. The change on every difference is bounded by $C'D|\Delta X_e|$, even on much shorter edges. The differential coefficients differ from the identity by at most $C'D$. Equivalently, in the new coordinates subtract the internal product with the line straight and the old spectral variables unchanged. The latter is zero.

Only the two-form numerators are subtracted. The same actual heat factors and the same barred moment substitutions are used on the two sides. For the straight product the dilation identity still holds after mean substitution, since the edge means are differences of vertex values. Expansion preserves the barred differential count on every subset. Each surviving product has an extra factor bounded by $C'D$ in the shell estimate. If $D$ is too large for this chart, the unmodified estimate also has this bound after increasing the constant. One such subtraction suffices. Choose the first nonempty unmixed strong prefix with zero lower excess, if there is one. Its factor $j/\lambda$ gives a power of decay in that gap and in every subsequent gap above one, since $\lambda$ is the product of those scale ratios. Earlier gaps already have strictly positive excess. All polynomial costs in $j$ are summable against the shell Gaussian.

For a weak suffix of $h'$ edges, let the complement have $b'$ bulk-only components and $l'$ one-line components, counting isolated points. Each bulk-only component needs at least three flags outside its selected edges by trivalence and the bulk exterior bound. Each one-line component needs at least one. Counting both ends of each weak edge gives
$$
 2h'\ge3b'+l',\qquad
 3h'-4b'-l'\ge (b'+l')/2 .
$$
If no rank is lost the excess is $3h'>0$. Thus every nonempty weak suffix has integer excess at least one. The bound remains integrable if multiplied by
$$
 (1+\max_e|\Delta X_e|)^\delta,\qquad 0<\delta<1.
$$
Indeed the extra cost is at most $(1+j)^\delta\max(1,\lambda_{\min}^{-\delta})$, decreasing the weak exponents by at most $\delta$. Consequently after spectral integration the absolute horizontal and scale integral on $\max_e|\Delta X_e|>R$ is bounded by $C_\delta R^{-\delta}$ uniformly in displacement and the original heat cutoffs. This is the large-edge estimate used below.

## 4. Localization and ordering

For the upward translate, every crossing component contains a path from one line to the other. When $L$ is large its projected endpoints are separated by at least $L-C$. Thus a projected edge length is at least $(L-C)$ divided by the number of edges. The previous tail estimate leaves only the empty diagram.

For the downward translate, take $R=cL$ with $c>0$ sufficiently small at the fixed order. On the part where every projected edge is at most $R$, each component has diameter at most the number of its edges times $R$. It is therefore attached only to one straight end of the V. Indeed all its slots on the V lie within this diameter of the horizontal line, hence outside the transition and within a constant times that diameter of one of the two crossings. The crossings are separated by a positive multiple of $L$ for large $L$. Taking $c$ smaller if needed, the corresponding neighborhoods are disjoint and ordered on each line, and every bulk point of the component is in the same neighborhood up to one more diameter. Translation now matches exactly the integral at that isolated straight crossing, with the length restriction. Conversely a bounded-edge component of the isolated crossing lies within this same range of its center by the two nonparallel directions. Deleting the length restriction at either crossing uses the same tail bound.

For three straight lines take $R=cd$. A component touching two lines lies within a constant times its diameter of their intersection, by fixed transversality. A component touching all three would then be within this range of different pair intersections at distance at least $d$, which is impossible for small enough $c$. Thus each remaining component belongs to exactly one pair. The same translation and tail argument applies to each pair separately.

In these identifications, sort the slots on each oriented line. For each center the slots at that center are consecutive on every participating line. At fixed endpoint order a conflicting assignment contributes zero to the bounded-edge part. After summation over orders the remaining chambers are exactly products of local chambers. The Wick weight has no extra factorial. For fully labelled data, allocation to centers gives the multinomial choices canceling the factorials of common labels. Equivalently, after the center assignment any automorphism preserves the ordered local slots and the symmetry weight is the product of the local weights. The matrix indices are spliced in increasing order on the original lines. Interchanging local form blocks introduces no additional scalar sign, since reordering the Wilson slots affects their volume and the incident flag permutation by the same parity and each complete bulk volume has even degree. This proves the asserted factorization with the stated orientation convention.

## 5. Checks

The replay starts with simple bulk incidences and assigns endpoints, including repeated attachments on the rounded line. It discards components confined to a single line and uses the exterior dimension test on straight and bulk subgraphs. It makes no claim that every retained color or every retained scalar is nonzero. For every edge subset it verifies the rank count against direct integer incidence matrices of a straight affine model. The curved bounds themselves follow from the interval and disk argument in Section 2. These are the numbers of edge subsets tested, before repetition by Wilson order.

| Perturbative order | Rounded line | Three straight lines |
|---|---:|---:|
| 1 | 2 | 6 |
| 2 | 12 | 32 |
| 3 | 88 | 320 |
| 4 | 1648 | 7024 |

There are 72 rounded-line prefixes with an unmixed component requiring the extra curvature power and no mixed component in the tested range. The least weak suffix excess is one in both geometries.

~~~sh
python3 -B notes/reviews/2026-12-13-bend-limits.py | cmp - notes/reviews/2026-12-13-bend-limits.json
~~~
