# The number of kernels of each period dimension

Fix even loop order $L=2H+2$ with $H\ge1$. Consider the [chain with two nested arms](arms.md) including [either or both splits](split.md) when defined. For $1\le s\le H$ squares there are exactly
$$
 2+4(H-s)
$$
nonisomorphic graphs **in this family**, each tight. Every one realizes a rational span of dimension $s+1$ on original current words of each sufficiently large fixed length and prescribed coordinate list at a single generic rational source assignment, by the [sharpness theorem](sharp.md). This gives $2H^2$ graphs in all. Removing the previously studied [opposite tetrahedron pairs](../../k4/towers/opposite.md) leaves $2(H-1)^2$ with two or more squares.

In particular, already on **one** unsplit graph at each even $L\ge6$, take $s=H$ and depths $1,0$. At every length at least $L/2+1$ the span is exactly
$$
 \operatorname{span}_{\mathbb Q}
 \{\pi^{L/2},\pi^{L/2+2},\ldots,\pi^{3L/2-2}\}.
$$
Thus no bound independent of loop order on the number of periods per individual graph can hold for these inserted kernels.

## Cuts

List the vertices as $L+1$ successive pairs from the left input pair to the right input pair. Each step is a matching of size two or a complete bipartite graph on the two pairs. Every square gives a complete step, as does each split. These steps have disjoint endpoints. A pair has its own internal edge exactly when it meets no complete step. All vertices except the four inputs have degree three. The input vertices have degree two.

Add fictitious matching edges from both end pairs to empty pairs outside. For a subset $S$ of original vertices, its boundary in this enlargement has size $3|S|-2|E(S)|$. Write $x_i$ for the occupancy of each pair, including zero at both fictitious ends. A matching contributes at least $|x_i-x_{i+1}|$. A complete step with occupancies $x,y$ contributes $2x+2y-2xy$, again at least $|x-y|$. If a pair is full, the total variation is at least four. Otherwise $x,y\in\{0,1\}$ and a complete step contributes $|x-y|+x+y$. Each selected vertex therefore contributes one extra unit either in a complete step or via its own pair edge. For $|S|\ge2$, the total is at least $2+|S|\ge4$. The full set has boundary exactly four. This proves all tightness inequalities.

## Recovering the parameters

Within the four degree-two vertices each input pair has distance one or two and the other pair lies at distance at least $L$. Thus the two pairs are intrinsic up to reversal. Distances from either pair recover every successive pair because each step covers both pairs and no edge skips a pair. Number the steps $0,\ldots,L-1$ from the chosen left end. The two extreme steps are complete precisely at the split ends. The interior complete steps are
$$
 m+1,\ m+3,\ldots,\ L-2-l ,
$$
where $m,l$ are the two depths. Reading the first and last interior complete step recovers the depths. Since their sum is $2(H-s)+1$ we can uniquely choose the odd one on the left. Each of the $H-s+1$ choices of odd depth determines the even depth. When the latter is zero there are two markings. The other $H-s$ choices have four each.

No graph automorphism reverses the order, since the depths have different parities. The swaps within pairs are tied across each matching and independent across complete steps. Thus with $b$ split ends the automorphism order is $2^{1+s+b}$.

## Checks

[The enumeration](count.py) checks the incidence conditions and minimizes the boundary over every subset with at least two vertices by recording the last occupied pair and the number of selected vertices capped at two. It tests distinctness by the two intrinsic distance partitions through 22 loops and enumerates automorphisms directly through eight loops. In the original six-loop census these are exactly graphs 6, 10, 55–58, 418 and 422. These eight graph identities are a check on overlap with earlier integrations. The [receipt](count.json) also gives the counts by dimension and automorphism order.

~~~sh
python3 -B count.py | diff -u count.json -
~~~
