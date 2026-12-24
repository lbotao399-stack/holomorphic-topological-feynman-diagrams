# Exact generic angular test in every form dimension

Let a connected bare graph have two distinct fixed terminals, \(m\) integrated vertices, \(E\) edges, and form dimension \(D\ge2\), with \((D-1)E=Dm\). This is the scalar all-time projection of the [compact convergence theorem](SCALAR_ALL_DIMENSIONS.md). Its angular determinant is generically nonzero **if and only if**, for every induced vertex set of size \(n\ge2\) with \(e'\) edges,
\[
 (D-1)e'\le Dn-D-1\quad\text{when at most one terminal is present},\qquad
 (D-1)e'\le Dn-2D\quad\text{when both are present}.
\]
An integrated amplitude may still vanish, as [the purely topological case](DEGREE_TWO_COLLAPSE.md) shows. In dimension two this reduces to [the pinned planar criterion](PINNED_RIGIDITY.md).

## Proof from the parallel drawing theorem

In convention-rescaled coordinates each angular edge block consists of \(D-1\) covectors spanning the annihilator of the rescaled displacement. Thus the kernel condition on an interior velocity assignment is that differences along each edge be parallel to its displacement, with both terminal velocities zero. An overfull induced set leads to dependent forms as in the necessity proof in the convergence note.

For sufficiency add the fictitious terminal edge. The displayed bounds become \((D-1)e'\le Dn-D-1\) on every induced vertex set of the augmented graph, with equality on the whole vertex set. The two-terminal pair bound forbids a preexisting terminal edge. A repeated edge at any other pair would violate the two-vertex bound, and bare self-edges have zero angular factors, so neither case can evade the test.

Apply [Whiteley, *Rigidity and scene analysis*, Theorem 60.2.3, p. 1348](https://personal.utdallas.edu/~besp/rigid/Whiteley_Chapter.pdf) to the incidence structure with \(D-1\) distinct faces per graph edge, each incident to its two endpoints. For any subset \(I'\) of incidences, \(|I'|-|F(I')|\) counts the faces for which **both** incidences are chosen. It is at most the number of corresponding face copies of graph edges induced on the chosen vertices, bounded by \(D|V(I')|-D-1\) when at least two vertices occur. Equality holds for the full incidence set. Choose generic face directions; the \(D-1\) normals for each edge are linearly independent, and the theorem supplies a configuration of distinct points whose parallel drawings are only translations and dilatations. Face offsets introduce no extra point-motion freedom because their differences along the two endpoints give precisely the parallel constraints. An assignment with both terminal velocities zero already satisfies the fictitious edge. The only translation plus dilatation vanishing at two distinct terminals is zero. The original pinned angular determinant is therefore nonzero at this configuration.

Finally an invertible affine transformation over \(\mathbb C\) sends that realized terminal pair to any prescribed distinct convention-rescaled pair without altering the kernel dimension of the parallel constraints. For that fixed pair the angular determinant is a polynomial in the internal coordinates, and the construction shows the polynomial is not identically zero over \(\mathbb C\). The physically allowed internal set \(\mathbb C^H\times\mathbb R^T\) is Zariski dense in these complexified coordinates (after the fixed convention rescaling), so the polynomial is nonzero generically there too. This argument invokes direction/parallel rigidity, not higher-dimensional distance rigidity.

The absolute-convergence proof is unchanged. The new equivalence says which angular wedges are generically nonzero before the position Gaussian, not which integrated scalars survive.
