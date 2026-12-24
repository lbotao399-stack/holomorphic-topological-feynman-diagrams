# Fixed-cut signed parity and maximality of independent path decorations

For a connected edge graph set d(P)=2 r(P)−|P|. Let G be a strictly primitive H=T=1 deficit-one anchor with d(E)=1 and d(P)>0 for all nonempty proper edge sets. Fix the rank-one cut source obtained from a potential constant on each side and nonconstant across the cut. Suppose the crossing edges form a spanning tree, so the single exterior selection uses exactly those edges. The physical current means on all internal edges are zero, independently of the positive times.

## Parity invariant for every cut-saturated decoration

If a decoration still satisfies the same strict deficit-one conditions and its enlarged crossing set is a tree, its signed scalar Wick layer involves one centered real Gaussian current per internal edge. Their number is
```
|E|−(V−1) = cycle rank.
```
Under simultaneous reversal of the centered integration variables the product is multiplied by (−1)^(cycle rank); the Gaussian integration measure and every source-independent heat-kernel prefactor are unchanged. Hence graph amplitudes with odd cycle rank in this fixed cut-saturated channel are identically zero at all positive times, before time integration or analytic continuation. Their resulting analytic germs are zero. This is not a cancellation found in selected charts; it is an exact pointwise parity sign. It does not claim that odd-loop graph tensors vanish for arbitrary external source packets, extra genuine centered insertions, or different H,T sectors.

For any larger connected decoration with v new vertices, preserving deficit one requires exactly 2v new edges (rank grows by v). Preserving the crossing tree requires exactly v of them to be new crossing edges, and after collapsing the old crossing tree to a root these crossing edges form a tree on root plus the new vertices. Thus exactly v new internal edges remain, and the cycle rank changes by v. This gives a direct necessary fixed-source count for arbitrary such decorations: if the anchor has even cycle rank, every valid odd-v decoration vanishes in the same signed channel. More generally strictness forces |F|≤2r_{G/E}(F) for every new-edge subset F in the active-vertex contraction: apply the strict cut test to E∪F, observe d(E∪F)=1+2r_{G/E}(F)−|F|, and for the full edge set use equality. These relative cut conditions do not automatically imply all original mixed proper cuts; they are used here only as necessary restrictions.

## Exact classification for independent simple ears

An ear means a simple path of length ℓ between two distinct old vertices, with all its interior vertices private, and the ears are edge-disjoint with pairwise disjoint interior vertices. Multiple ears may use the same old pair. A family of such ears preserves strict deficit-one and the fixed cut-tree source iff:
* every ear is a two-edge path;
* the old endpoints of every ear lie on opposite sides of the fixed cut (its new midpoint may be in either side).

Proof of necessity: each ear contributes ℓ−1 new vertices and ℓ edges, so d changes by ℓ−2. A length-one ear is impossible: E together with this edge has rank r(E), deficit zero, and is then either a forbidden proper edge subset or the wrong total deficit. Hence every ℓ≥2 and retaining d=1 forces every ℓ=2. For a two-edge path the cut contributions must be exactly one crossing edge: zero leaves its private midpoint isolated in the crossing graph, while two closes a cycle with the existing path through the old spanning crossing tree. This is equivalent to endpoints on opposite sides.

Proof of sufficiency: adding one of the two new edges to any previously present subset increases rank one, so its deficit increases one. Adding both raises rank one or two as the two old endpoints were already connected or not, hence the deficit is unchanged or increases two. Subsets containing just new edges have positive deficit directly. The full graph's deficit is unchanged, whereas every proper nonempty subset keeps positive deficit by these incremental cases (an old full subset already has deficit one). Induct over ears. Each crossing edge appends one leaf to the previous crossing tree, and the internal edge appends none. This proves strictness and source saturation, regardless of held times or directed edge signs. Each ear adds one cycle. Thus no fixed-source strict one-, three-, or generally odd-ear lift of an even anchor survives in this signed channel. Even-ear graphs are not automatically nonzero for arbitrary sources and shapes, but the checked parallel cross-cut family attains nonzero movable elliptic obstruction for every even number of ears at some finite positive held parameters. In this independent-ear class the parity restriction is therefore sharp as an existence statement.

This is a combinatorial obstruction/maximality theorem, not a construction of an odd-loop witness or an assertion of parity in unexamined physical sectors.
