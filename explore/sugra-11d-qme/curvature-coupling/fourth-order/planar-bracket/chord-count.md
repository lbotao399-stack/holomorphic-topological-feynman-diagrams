# Summing the joint chord volumes over graphs

Use the [soft waves and split coordinates](flow-volume.md#a-joint-volume-estimate) with $0<\tau<1/2$. At $L=2r$ loops each graph has $n=2L+2$ vertices and $3L+1$ internal edges. Write $V_1(\Gamma),V_2(\Gamma)$ for the volumes of the two scalar attainable chord images and $V_{12}(\Gamma)$ for the joint volume, all at the same $\tau$. Here each scalar image is the projection of the joint image onto one block of fundamental chord coordinates. Neither exceptional zero-current sets nor coincident maxima require a regularity assumption on the boundary of the image. The sets used below are semialgebraic by the rational voltage equations and projection. Fundamental chord changes preserve volume since both integral cycle bases are unimodular. Bridges and self-loops have zero bare kernel and can be discarded.

## The cost of a long chord

In either scalar component discard zero edge currents, a finite union of null hyperplanes. Orient each edge by its positive flow. The orientation is acyclic by the voltage equations. In the first component the unique positive source is slot $1$ and in the second it is slot $2$, in both cases of strength one. Every vertex is reachable from that source. Indeed every vertex with no incoming edge must be a positive source and the graph is finite and acyclic.

Start a directed depth-first search at the source, following outgoing edges. It reaches all vertices. Its ordered rooted tree determines the reverse finishing order: list the root first, then process its child subtrees recursively in reverse child order. This is a topological order. For any arc the head is finished before the tail, since an unfinished ancestor as head would give a directed cycle.

For an arc $e$, let $d_e$ be the positive difference of the endpoint positions in this order and $x_e>0$ the scalar flow. Each of the $n-1$ prefix cuts carries at most one unit of flow by conservation, and all edges crossing it point out. Summing cuts gives
$$
 \sum_{\mathrm{arcs}\ e} d_e x_e\le n-1 .
$$
Keep only the $L$ chords of the search tree. They provide fundamental scalar coordinates. For this tree and these arcs the image has volume at most
$$
 \frac{(n-1)^L}{L!}\prod_{\mathrm{chords}\ e}\frac1{d_e}.
                                                               \tag{1}
$$

The sum needs no factorial for vertex orders. There are at most $4^{n-1}$ plane rooted trees by the contour encoding. At each vertex assign the three slots among a parent edge, at most two ordered children, chord starts, chord ends and four external labels. This gives at most $9^{3n}$ descriptions before connecting chord ends. Every oriented graph with its chosen search has such a description. Overcounting is harmless and the inverse automorphism weights are at most one.

For each of the $L$ chord starts, at a given positive span there is only one possible target vertex and at most three slots on it. Drop the restriction that the target slots be distinct. Summation of the corresponding factor in (1) costs at most $3(1+\log n)$. Thus for an absolute constant $K$ independent of $L,\tau$,
$$
 \sum_{\mathrm{graphs}\ \Gamma}\frac{V_i(\Gamma)}{|\operatorname{Aut}\Gamma|}
 \le 4^{n-1}9^{3n}\frac{(n-1)^L}{L!}\big(3(1+\log n)\big)^L
 \le K^L(1+\log L)^L,\qquad i=1,2 .
$$
Here $n\le3L$ and $L!\ge(L/e)^L$. Different searches cover the scalar image of each graph, so the bound sums their contributions without requiring disjointness.

## A summable bare kernel

The joint volume is bounded both by $V_1 V_2$ and by $2\cdot24^L/L!$ from the split coordinates. Use their geometric mean and Cauchy–Schwarz in the graph sum. For a second absolute constant $K'$,
$$
 \sum_{\mathrm{graphs}\ \Gamma}
 \frac{V_{12}(\Gamma)}{|\operatorname{Aut}\Gamma|}
 \le \frac{(K')^L(1+\log L)^L}{\sqrt{L!}}.                     \tag{2}
$$
The [Gaussian section bound](../../../../five-d-cs-costello/order-six/logarithmic/count.md#a-signed-determinant-as-a-zero-count) multiplies (2) by $\pi^r$ to bound the summed absolute integral of the bare densities $D_\Gamma(\tau)$. For $i=1,2$ apply [Markov's estimate](convergence.md#number-of-graphs-and-size-of-the-heat-kernel) to the single polynomial
$$
 \sum_{\mathrm{graphs}\ \Gamma}\frac1{|\operatorname{Aut}\Gamma|}
 \int\operatorname{sgn}([\tau^i]D_\Gamma)\,D_\Gamma(\tau).
$$
Its degree is at most $2r$ and its supremum is bounded by the same estimate. This takes the absolute value of the coefficient inside every length integral. In particular
$$
 D_r=\left(\frac{384}{6^3\pi}\right)^r
 \max_{i=1,2}\sum_{\mathrm{graphs}\ \Gamma}
 \frac1{|\operatorname{Aut}\Gamma|}\int |[\tau^i]D_\Gamma|
 \le \frac{(K'')^r(1+\log(2r))^{2r}}{\sqrt{(2r)!}}             \tag{3}
$$
for another absolute constant $K''$. The series with coefficients $D_r$ is entire by the root test.
