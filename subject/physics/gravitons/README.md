# A sharp loop bound for multi-gravitons

Use the twisted $\mathcal N=4$ action and the product of [LLC](../../../sources/LLC_main.tex), (A.13)–(A.17) and the marked graph formula at lines 3023–3040. Let $m\ge2$ count single-graviton factors, each a component of $\operatorname{Tr}(dC)^p$, allowing arbitrary total holomorphic derivatives. For **any fixed binary bracketing** of their marked product $\mathcal O$,
$$
\mathbf Q\mathcal O=0,\qquad
[\hbar^0]\mathcal O=G_1\cdots G_m,\qquad
[\hbar^n]\mathcal O=0\quad(n>2m-3).
$$
In particular **every pair is one-loop exact**, independently of the two trace lengths and jet orders. At every fixed compact simple gauge algebra the upper bound is [attained on cochains](fixed.md) for every $m$. The least input derivative cost at fixed rank has growth exponent $3/2$. For undifferentiated components [a separate family](sharp.md) attains the bound at increasing rank. This does not determine the shortest completion modulo boundaries.

## Single traces and the physical edges

For each factor $i$, use one independent odd triple $\theta^{(i)}$ and one commuting polarization $u^{(i)}_I=d\theta_I^{(i)}$ for its entire trace. The two $dx^{+\dot\alpha}$ are odd. The polarized derivative in $dC$ is
$$
dx^{+\dot\alpha}\frac{\partial C}{\partial x^{+\dot\alpha}}
+u^{(i)}_I\frac{\partial_L C}{\partial\theta_I^{(i)}} .
$$
Extract all components after the contractions. The tree variation of $dC$ is $[C,dC]$ in the convention of LLC (9.3). The trace is closed by cyclicity. For $n\ge1$ the [unary fan](../chiral/selection.md) has $n+1$ spokes after the $n$ internal odd delta functions identify the interaction triples. Each spoke retains at least two of the three odd directions of the same difference. The product of $2(n+1)>3$ such factors vanishes. Jets do not change these directions. This gives $Q_n G_i=0$ for every $n$ (MAP B84). The [marked Leibniz identity](../../foundations/bv/marked/product.md) and the zeroth-order kernel give the first two assertions by induction.

Expand a complete order-$n$ Wick term before integrating any odd coordinates. At a binary node of order $r>0$ there are $r$ new cubic vertices and $2r$ physical edges in addition to the marked edge. There is no second edge between its two operands by the [local current rank test](../chiral/selection.md). Every old output letter comes from an original $dC$ or a previous cubic vertex. Even if that letter carries jets, contracting it just adds a physical edge to its vertex of origin. Thus there are $n$ cubics and $2n$ edges over the whole product. Write $s$ for the number of edges between cubics, including edges across different multiplication steps.

By (A.16), on an internal edge the three odd factors are the three coordinates of the difference of its endpoints. A cycle gives a dependency. Collapse the internal forest by its delta functions. There remain $n-s$ interaction triples. On a spoke from an interaction triple $\eta$ to input $i$ the contraction contains either the full odd delta or its directional derivative along $u^{(i)}$. In a basis with this direction last, both contain
$$
(\eta_1-\theta_1^{(i)})(\eta_2-\theta_2^{(i)}).
$$
These two covectors span the annihilator of $u^{(i)}$ on the difference. It suffices to test generic polarizations because each component is a polynomial coefficient.

Keep just these two factors on each spoke. They use two directions per input, three per interaction triple, and annihilate the common three-dimensional translation. Translation acts freely on the interaction coordinate whenever $n>0$. Counting independent linear forms in the exterior algebra gives
$$
2(2n-s)\le 2m+3(n-s)-3,\qquad
\boxed{\,n+s\le 2m-3\,}.
$$
In fact each spatial derivative slot on a spoke adds a third direction there. Only the first such slot at an input can increase the available dimension.

## Which collections of contractions survive the odd test?

Each component containing $t$ cubics has $t+1$ spokes. To see this, within each binary multiplication a connected tree of $t$ vertices has $t-1$ internal edges, $t+1$ spokes and one remaining letter by the [two-insertion count](../chiral/selection.md). When that letter is contracted later, a spoke is replaced by this entire tree. This increases the total number of spokes to original inputs by $t$. Repeating proves the claim. Two spokes in one component cannot end at the same input, as their two retained factors coincide.

On $q=t+1$ distinct inputs the component has $2q$ retained factors with a common $\eta$. With only $d\theta$ spokes, integrate this triple with the constant part of the remaining interaction superfield. The result is a decomposable form of degree $2q-3$. Indeed the coefficients of $\eta$ span three dimensions for two nonparallel directions. Use three rows as pivots and eliminate $\eta$ from every other row. The residual rows are independent since the original rows were independent on the $q$ separate input variables. Their common kernel is
$$
\theta^{(i)}=\eta+\rho_i u^{(i)}
\qquad(i\text{ in the component}),
$$
where $\rho_i$ are the odd coefficients along the individual directions. This test concerns the odd delta functions alone. If the retained rows already fail independence, extra $dx$ factors or nonconstant interaction fields cannot restore the term.

For two inputs $i,j$ the integrated row is, up to the edge order sign,
$$
\varepsilon^{IJK}u^{(i)}_I u^{(j)}_J
(\theta_K^{(i)}-\theta_K^{(j)}).
$$
For larger $q$ all these pair rows annihilate the displayed kernel. Choose the chart $u^{(i)}=(x_i,y_i,1)$, suppressing the nonzero scalar on each direction. Modulo $u^{(i)}$, take the first two coordinates of $\theta^{(i)}-\theta_3^{(i)}u^{(i)}$. In these coordinates the two entries at $i$ in the pair row are
$$
(y_i-y_j,\ x_j-x_i)
$$
and the entries at $j$ have opposite sign. Rotating the two columns at each input gives the ordinary planar rigidity matrix. Two common translations and one rotation lie in its kernel.

A graph is **sparse** here if each subset of $v\ge2$ vertices supports at most $2v-3$ edges. Equality on the entire vertex set makes it a Laman graph. As proved below, for generic polarizations any Laman graph on the $q$ inputs gives a basis of the $2q-3$ residual rows. Thus the following test is exact for the retained factors.

1. Replace each collapsed component by **any** Laman graph on its incident inputs. Keep edge multiplicities across components.
2. The wedge is nonzero for generic polarizations if and only if the union is sparse.

There are $n+s$ edges after replacement, since a component contributes $2t-1$ edges. At order $2m-3$, necessarily $s=0$. All components are single cubics joining two distinct original traces, and the graph of these pairs is Laman. Colour and the spatial kernel may still annihilate the result.

## Rank proof

The three rigid motions give necessity on every subset. For sufficiency first enlarge a sparse graph to a tight one on the same vertices. Call a subset tight if it attains the bound. Two tight subsets meeting in at least two vertices have tight union by adding edge counts and subtracting the bound on their intersection. If each pair of a triple lies in a tight subset, either this rule applies or the three subsets meet only at the three specified vertices, one per pair. In that case adding the three counts again gives a tight union. Thus a maximal sparse graph is tight. Otherwise choose a largest tight subset and a vertex outside. Each of its pairs with two distinct vertices inside must be blocked by some tight subset, forcing a larger one by the triple argument. An edgeless graph on at least two vertices admits an edge.

A tight graph on more than two vertices has minimum degree at least two and average degree below four. At degree two delete the vertex. Its two rows are independent in its own columns on reinsertion away from the line through its neighbours. At degree three delete it and add an edge between two of its neighbours. Some pair is available, since blocking all three would give a tight set containing the three neighbours, violating sparsity with the deleted vertex restored.

Induct from a single edge. In the degree-three step specialize the restored point to a strict interior point of the added edge. Take the third neighbour off that line. A dependency must have zero coefficient on the third new edge by looking at the restored point. Cancelling the other two entries there gives a multiple of the replaced edge at the two neighbours. Independence before restoration forces both coefficients to vanish. A nonzero minor at this specialization stays nonzero generically. This proves sufficiency, also for every sparse subgraph. The proof gives simultaneous genericity for the finitely many replacements at a given order.

## Checks

[Integer minors](rigidity.py) on the [atlas](../../atlas/graphs.json) give 7,918 full-rank contact graphs on three through nine inputs. Here atlas vertices label original traces. The corresponding extreme products have three through fifteen loops. All labelled saturated edge sets through six inputs, including 1,670 deficient ones, give the predicted result. A separate calculation integrates a common interaction triple and compares its coefficient with the pair basis through fifteen inputs. See [log](rigidity.log).

[Two-graviton anomaly and component coefficients](components.md) · [filtered rank bound](pages.md) · [all-arity colour calculation](sharp.md).

Run with Python 3.10 or later and SymPy in this directory.

~~~sh
set -eo pipefail
for name in rigidity colour jets components pages
do
  python3 -B "$name.py" | cmp - "$name.log"
done
~~~
